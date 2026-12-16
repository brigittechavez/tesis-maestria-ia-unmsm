"""MODO B (todo desde la molecula): GNN -> (Tc, Pc, Vc, omega) -> Helmholtz neuronal (afinada con ThermoML) -> propiedades.
Por particion: la GNN se entrena SIN los compuestos de prueba de esa particion (ni sus constantes criticas). Comparacion con SPT-PC-SAFT
(que tambien parte solo del SMILES) en las mismas mediciones."""
import sys, numpy as np, pandas as pd, torch, torch.nn as nn, pickle, time
FOLD = int(sys.argv[1])
_s = open('realft5.py').read(); exec(_s.split("Fte = feats(te)")[0])          # datos, particion (misma), funciones, red
ck = torch.load(f'realft_net_f{FOLD}.pt', weights_only=False); net.load_state_dict(ck['state'])
_p = open('pipelineC2.py').read(); exec("def batch" + _p.split("def batch")[1].split("def train_and_predict")[0])
exec("def pr_one" + _s.split("def pr_one")[1].split("te['pred_PR']")[0])
from rdkit import Chem
ELEM = ['C', 'N', 'O', 'F', 'Cl', 'Br', 'I', 'S', 'Si', 'P']
def graph(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None or m.GetNumAtoms() == 0: return None
    Xg = [[a.GetSymbol() == s for s in ELEM] + [a.GetSymbol() not in ELEM, a.GetDegree() / 4, a.GetTotalNumHs() / 4, a.GetIsAromatic(), a.IsInRing()] for a in m.GetAtoms()]
    E = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble()) for b in m.GetBonds()]
    return np.array(Xg, np.float32), E
pool = pickle.load(open('mols_cache.pkl', 'rb'))
test_cas = {sup[k]['CAS'] for k in test_k}
def _ik14(m):   # [FUGA] InChIKey (14 primeros caracteres = mismo esqueleto) desde el SMILES del pool
    try:
        from rdkit import RDLogger; RDLogger.DisableLog('rdApp.*'); mm = Chem.MolFromSmiles(m.get('smi') or ''); return Chem.MolToInchiKey(mm)[:14] if mm is not None else ''
    except Exception: return ''
_T14 = globals().get('TEST14', set())
trainG = [m for m in pool.values() if m['cas'] not in test_cas and (not _T14 or _ik14(m) not in _T14)]
print(f"[fold {FOLD}] GNN: entrenando con {len(trainG)} compuestos (sin los {len(test_cas)} de prueba)", flush=True)
Yg = np.stack([m['y'] for m in trainG]); mu_g, sd_g = Yg.mean(0), Yg.std(0) + 1e-6
gnns = []
for seed in range(2):
    torch.manual_seed(seed); rng = np.random.default_rng(seed); g = MPNN(); og = torch.optim.Adam(g.parameters(), lr=1e-3)
    for ep in range(25):
        for b in np.array_split(rng.permutation(len(trainG)), len(trainG) // 64):
            ms = [trainG[i] for i in b]; Xb, A, seg, B = batch(ms)
            l = ((g(Xb, A, seg, B) - torch.tensor((Yg[b] - mu_g) / sd_g)) ** 2).mean(); og.zero_grad(); l.backward(); og.step()
    gnns.append(g); print(f"  GNN semilla {seed} lista ({time.time()-t0:.0f}s)", flush=True)
# prediccion de constantes criticas para los compuestos de prueba
supB = {}; errTc = []
for k in test_k:
    r = dict(sup[k]); gr = graph(r['smiles'])
    if gr is None: continue
    Xb, A, seg, B = batch([dict(X=gr[0], E=gr[1])])
    with torch.no_grad(): yp = np.mean([g(Xb, A, seg, B).numpy()[0] for g in gnns], 0) * sd_g + mu_g
    if np.isfinite(r.get('Tc', np.nan)): errTc.append(abs(np.exp(yp[0]) - r['Tc']) / r['Tc'] * 100)   # [DIAG] solo diagnostico: sin Tc medida no se puede medir el error
    r['Tc'], r['Pc'], r['Vc'], r['omega'] = float(np.exp(yp[0])), float(np.exp(yp[1])), float(np.exp(yp[2])), float(yp[3]); r['rhoc_mol'] = 1 / r['Vc']
    supB[k] = r
print(f"  error mediano en Tc predicha (compuestos de prueba): {np.median(errTc):.1f}%", flush=True)
supA = sup
te = te[te['inchikey'].isin(supB.keys())].reset_index(drop=True)
sup = supB; FteB = feats(te); te['pred_B'] = evaluate(FteB, 'B')
te['pred_PR_B'] = [pr_one(x) for _, x in te.iterrows()]
sup = supA
te['err_B'] = (te['pred_B'] - te['value']).abs() / te['value'] * 100
te.to_csv(f'modeB_f{FOLD}.csv.gz', index=False); print(f"[fold {FOLD}] listo ({time.time()-t0:.0f}s)")
