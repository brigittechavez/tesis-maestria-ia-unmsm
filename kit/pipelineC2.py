"""Mejoras al 'DNI' de la GNN: (a) mas datos (Yaws, ~7500 compuestos) y (b) hibrido GNN + Joback (la red aprende la correccion).
Evaluacion final igual que antes: curva liquido-vapor de ~85 fluidos NUNCA vistos (modelo universal)."""
import numpy as np, torch, torch.nn as nn, warnings, json, pickle, os, sys; warnings.filterwarnings('ignore')
from rdkit import Chem, RDLogger; RDLogger.DisableLog('rdApp.*')
import chemicals.critical as c, CoolProp.CoolProp as CP
from chemicals.identifiers import search_chemical
from chemicals.acentric import omega as omega_lookup
from thermo.group_contribution.joback import Joback
torch.set_num_threads(2); R = 8.314462618
ELEM = ['C', 'N', 'O', 'F', 'Cl', 'Br', 'I', 'S', 'Si', 'P']
def graph(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None or m.GetNumAtoms() == 0: return None
    X = [[a.GetSymbol() == s for s in ELEM] + [a.GetSymbol() not in ELEM, a.GetDegree() / 4, a.GetTotalNumHs() / 4, a.GetIsAromatic(), a.IsInRing()] for a in m.GetAtoms()]
    E = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble()) for b in m.GetBonds()]
    return np.array(X, np.float32), E
def joback(smi):
    try:
        J = Joback(smi); Tb = J.Tb(J.counts); Tc = J.Tc(J.counts, Tb); Pc = J.Pc(J.counts, J.atom_count); Vc = J.Vc(J.counts)
        w = 3 / 7 * np.log10(Pc / 101325) / (Tc / Tb - 1) - 1
        v = np.array([np.log(Tc), np.log(Pc), np.log(Vc), w], np.float32)
        return v if np.all(np.isfinite(v)) and Tc > Tb > 0 else None
    except Exception: return None

CACHE = 'mols_cache.pkl'
if os.path.exists(CACHE): pool = pickle.load(open(CACHE, 'rb'))
else:
    pool = {}
    for src, df in [('IUPAC', c.critical_data_IUPAC), ('Yaws', c.critical_data_Yaws)]:
        for cas, r in df.dropna(subset=['Tc', 'Pc', 'Vc']).iterrows():
            if cas in pool and pool[cas]['src'] == 'IUPAC': continue
            try:
                ch = search_chemical(cas); g = graph(ch.smiles)
                w = r.omega if (src == 'Yaws' and np.isfinite(r.get('omega', np.nan))) else omega_lookup(cas)
                if g is None or w is None or not np.isfinite(w): continue
                pool[cas] = dict(cas=cas, src=src, smi=ch.smiles, MW=ch.MW, X=g[0], E=g[1], y=np.array([np.log(r.Tc), np.log(r.Pc), np.log(r.Vc), w], np.float32), jb=joback(ch.smiles))
            except Exception: pass
    pickle.dump(pool, open(CACHE, 'wb'))
print("compuestos disponibles:", len(pool), " (IUPAC:", sum(p['src'] == 'IUPAC' for p in pool.values()), ")", flush=True)

cp_cas = {}
for f in CP.FluidsList():
    try: cp_cas[CP.get_fluid_param_string(f, 'CAS')] = f
    except Exception: pass
test = [p for p in pool.values() if p['cas'] in cp_cas and p['src'] == 'IUPAC']        # mismos ~85 fluidos de prueba, con DNI experimental IUPAC
test_cas = {p['cas'] for p in test}

def batch(ms):
    Xs, rows, cols, vals, seg, off = [], [], [], [], [], 0
    for k, m in enumerate(ms):
        Xs.append(m['X']); n = len(m['X']); seg += [k] * n
        for i, j, v in m['E']: rows += [i + off, j + off]; cols += [j + off, i + off]; vals += [v, v]
        off += n
    N = off; A = torch.sparse_coo_tensor(torch.tensor([rows, cols]) if rows else torch.zeros(2, 0, dtype=torch.long), torch.tensor(vals, dtype=torch.float32), (N, N))
    return torch.tensor(np.concatenate(Xs)), A, torch.tensor(seg), len(ms)
class MPNN(nn.Module):
    def __init__(s, nin=15, h=128, R_=4, extra=0):
        super().__init__(); s.emb = nn.Linear(nin, h); s.msg = nn.ModuleList([nn.Linear(h, h) for _ in range(R_)]); s.upd = nn.ModuleList([nn.GRUCell(h, h) for _ in range(R_)])
        s.out = nn.Sequential(nn.Linear(2 * h + extra, h), nn.ReLU(), nn.Linear(h, 4))
    def forward(s, X, A, seg, B, extra=None):
        h = torch.relu(s.emb(X))
        for m, u in zip(s.msg, s.upd): h = u(torch.sparse.mm(A, torch.relu(m(h))), h)
        S = torch.zeros(B, h.shape[1]).index_add_(0, seg, h); cnt = torch.zeros(B).index_add_(0, seg, torch.ones(len(seg)))[:, None]
        z = torch.cat([S, S / cnt] + ([extra] if extra is not None else []), 1)
        return s.out(z)
def train_and_predict(train, hybrid, epochs=25, seed=0):
    torch.manual_seed(seed); rng = np.random.default_rng(seed)
    Y = np.stack([m['y'] for m in train]); J = np.stack([m['jb'] for m in train]) if hybrid else None
    tgt = Y - J if hybrid else Y; mu, sd = tgt.mean(0), tgt.std(0) + 1e-6
    jm, js = (J.mean(0), J.std(0) + 1e-6) if hybrid else (0, 1)
    net = MPNN(extra=4 if hybrid else 0); opt = torch.optim.Adam(net.parameters(), lr=1e-3)
    for ep in range(epochs):
        for b in np.array_split(rng.permutation(len(train)), max(1, len(train) // 64)):
            ms = [train[i] for i in b]; X, A, seg, B = batch(ms)
            ex = torch.tensor((np.stack([m['jb'] for m in ms]) - jm) / js) if hybrid else None
            loss = ((net(X, A, seg, B, ex) - torch.tensor((tgt[b] - mu) / sd)) ** 2).mean(); opt.zero_grad(); loss.backward(); opt.step()
    X, A, seg, B = batch(test)
    with torch.no_grad():
        ex = torch.tensor((np.stack([m['jb'] for m in test]) - jm) / js) if hybrid else None
        P = net(X, A, seg, B, ex).numpy() * sd + mu
    return P + np.stack([m['jb'] for m in test]) if hybrid else P

# Joback necesita resultado valido en los fluidos de prueba para el hibrido
test = [m for m in test if m['jb'] is not None]; print("fluidos de prueba:", len(test), flush=True)
configs = {
  "GNN, solo IUPAC (~300)": dict(src={'IUPAC'}, hybrid=False),
  "GNN, IUPAC + Yaws (~7000)": dict(src={'IUPAC', 'Yaws'}, hybrid=False),
  "HÍBRIDO GNN+Joback, IUPAC + Yaws": dict(src={'IUPAC', 'Yaws'}, hybrid=True),
}
preds = {}
for name, cfg in configs.items():
    tr = [m for m in pool.values() if m['src'] in cfg['src'] and m['cas'] not in test_cas and (m['jb'] is not None or not cfg['hybrid'])]
    preds[name] = np.mean([train_and_predict(tr, cfg['hybrid'], seed=s) for s in range(2)], 0)
    tc = np.mean(np.abs(np.exp(preds[name][:, 0]) - np.exp([m['y'][0] for m in test])) / np.exp([m['y'][0] for m in test]) * 100)
    print(f"{name:36s} entrenado con {len(tr):5d} | error Tc en fluidos nuevos: {tc:.1f}%", flush=True)
preds["Joback (clásico)"] = np.stack([m['jb'] for m in test]); preds["DNI real"] = np.stack([m['y'] for m in test])
pickle.dump(dict(preds=preds, test=[(m['cas'], m['MW']) for m in test], cp=cp_cas), open('pipelineC2_preds.pkl', 'wb'))
print("listo", flush=True)
