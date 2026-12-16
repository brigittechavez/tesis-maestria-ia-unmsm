"""EXPERIMENTO DE CONTROL: misma GNN, mismos datos, mismo entrenamiento de punta a punta, pero la segunda mitad es la
ECUACION FIJA PC-SAFT (GNN -> m, sigma, eps/k, kappa_AB, eps_AB/k -> PC-SAFT) en vez de nuestra Helmholtz aprendida.
Ancla de la GNN: parametros PC-SAFT ajustados (Esper 2023) de compuestos que NO son de prueba (equivalente a nuestras constantes criticas).
Sin termino dipolar (limitacion: se reporta aparte el subconjunto no polar/hidrocarburos)."""
import sys, json, numpy as np, pandas as pd, torch, torch.nn as nn, pickle, time, math
FOLD = int(sys.argv[1]); ITER = 1200
_s = open('realft5.py').read(); exec(_s.split("Fte = feats(te)")[0])          # misma particion, datos, sup
torch.set_num_threads(2)
_p = open('pipelineC2.py').read(); exec("def batch" + _p.split("def batch")[1].split("def train_and_predict")[0])
_m = open('modeB.py').read(); exec("from rdkit import Chem\nELEM = " + _m.split("ELEM = ", 1)[1].split("pool = pickle.load")[0])   # graph()
from rdkit.Chem import Lipinski
from pcsaft_torch import alphar as ar_pc
# --- anclas: parametros PC-SAFT ajustados (sin compuestos de prueba)
test_ik = set(test_k); anchors = []
for r in json.load(open('feosparams/esper2023.json')):
    smi = r['identifier'].get('smiles'); m = Chem.MolFromSmiles(smi) if smi else None
    if m is None or Chem.MolToInchiKey(m) in test_ik: continue
    gr = graph(smi)
    if gr is None: continue
    a = r.get('association_sites', [{}])[0]
    anchors.append(dict(X=gr[0], E=gr[1], y=np.array([np.log(r['m']), np.log(r['sigma']), np.log(r['epsilon_k']),
                   np.log10(a['kappa_ab']) if 'kappa_ab' in a else np.nan, a['epsilon_k_ab'] / 1000 if 'epsilon_k_ab' in a else np.nan], np.float32)))
Ya = np.stack([a['y'] for a in anchors]); mu_a, sd_a = np.nanmean(Ya, 0), np.nanstd(Ya, 0) + 1e-6
print(f"[fold {FOLD}] anclas PC-SAFT: {len(anchors)} compuestos (sin los de prueba)", flush=True)
def assoc_flag(smi):
    m = Chem.MolFromSmiles(smi); return float(m is not None and Lipinski.NumHDonors(m) > 0 and Lipinski.NumHAcceptors(m) > 0)
gnn = MPNN(); gnn.out[2] = nn.Linear(128, 5)
MU, SD = torch.tensor(mu_a, dtype=torch.float32), torch.tensor(sd_a, dtype=torch.float32)
def params(out):
    y = out * SD + MU; return torch.exp(y[:, 0]), torch.exp(y[:, 1]), torch.exp(y[:, 2]), 10 ** y[:, 3], y[:, 4] * 1000
# --- pre-entrenamiento con anclas (igual que nuestra GNN con constantes criticas)
og = torch.optim.Adam(gnn.parameters(), lr=1e-3); rng = np.random.default_rng(0); torch.manual_seed(0)
for ep in range(25):
    for b in np.array_split(rng.permutation(len(anchors)), max(1, len(anchors) // 64)):
        Xb, A, seg, B = batch([anchors[i] for i in b]); o = gnn(Xb, A, seg, B); t = torch.tensor((Ya[b] - mu_a) / sd_a); mk = torch.isfinite(t)
        l = ((o[mk] - t[mk]) ** 2).mean(); og.zero_grad(); l.backward(); og.step()
print(f"  GNN->PC-SAFT pre-entrenada ({time.time()-t0:.0f}s)", flush=True)
G = {k: dict(X=graph(sup[k]['smiles'])[0], E=graph(sup[k]['smiles'])[1]) for k in set(tr['inchikey']) | set(te['inchikey']) if graph(sup[k]['smiles']) is not None}
AF = {k: assoc_flag(sup[k]['smiles']) for k in G}
TR, RR = 500.0, 1.0e4                                                  # escalas de referencia fijas (tau = TR/T, delta = rho/RR)
def per_row(keys):
    uk = sorted(set(keys)); pos = {k: i for i, k in enumerate(uk)}; ix = torch.tensor([pos[k] for k in keys])
    Xb, A, seg, B = batch([G[k] for k in uk]); p = [v[ix] for v in params(gnn(Xb, A, seg, B))]
    af = torch.tensor([AF[k] for k in keys], dtype=torch.float32); return p, af
def derivs_pc(tau, delta, p, af):
    tau = tau.clone().requires_grad_(True); delta = delta.clone().requires_grad_(True)
    m, s, e, k, ea = p
    A = ar_pc(TR / tau, delta * RR, m, s, e, k * af + 1e-12, ea * af)
    g = lambda y, x: torch.autograd.grad(y.sum(), x, create_graph=True)[0]
    Ad = g(A, delta); At = g(A, tau); return A, Ad, g(At, tau), g(Ad, delta), g(Ad, tau)
def props(rows, delta, p=None, af=None):
    keys = list(rows['inchikey'])
    if p is None: p, af = per_row(keys)
    T = T_(rows['T_K'].values); tau = TR / T; dl = T_(delta)
    A, Ad, Att, Add, Adt = derivs_pc(tau, dl, p, af)
    K = 1 + 2 * dl * Ad + dl ** 2 * Add; cp0 = T_([cp0_at(sup[k], t) for k, t in zip(keys, rows['T_K'].values)])
    cv = cp0 / R - 1 - tau ** 2 * Att; num = (1 + dl * Ad - dl * tau * Adt) ** 2; M = T_([sup[k]['M'] for k in keys])
    return 1 + dl * Ad, K, (cv + num / K) * R, torch.sqrt(torch.clamp(R * T / M * (K + num / cv), min=1.0)), A
def solve(rows):
    """densidad de estado: malla en fraccion de empaquetamiento; raiz de P con menor Gibbs (liquido: la mas densa)"""
    out = np.full(len(rows), np.nan); eta = np.concatenate([10 ** np.linspace(-7, -1, 80), np.linspace(0.1, 0.72, 220)])
    with torch.no_grad(): p_all, af_all = per_row(list(rows['inchikey']))
    for j, (_, x) in enumerate(rows.iterrows()):
        p = [v[j:j + 1].expand(len(eta)).detach() for v in p_all]; af = af_all[j:j + 1].expand(len(eta))
        m, s, e = p[0][0].item(), p[1][0].item(), p[2][0].item(); T = x['T_K']; d = s * (1 - 0.12 * math.exp(-3 * e / T))
        rho = eta / (math.pi / 6 * m * d ** 3 * 6.02214076e23 * 1e-30); dl = rho / RR
        A, Ad = [v.detach().numpy() for v in derivs_pc(T_(np.full(len(eta), TR / T)), T_(dl), p, af)[:2]]
        P = dl * RR * R * T * (1 + dl * Ad); Pm = x['P_kPa'] * 1000; idx = np.where(np.diff(np.sign(P - Pm)) != 0)[0]
        if len(idx) == 0: continue
        roots = [dl[i] + (dl[i + 1] - dl[i]) * (Pm - P[i]) / (P[i + 1] - P[i]) for i in idx]
        if x['fase'] == 'liquido': out[j] = max(roots); continue
        gib = [np.interp(r_, dl, A) + r_ * np.interp(r_, dl, Ad) + np.log(r_) for r_ in roots]; out[j] = roots[int(np.argmin(gib))]
    return out
# --- entrenamiento de punta a punta con las MISMAS perdidas y pesos que nuestro modelo
tr = tr[tr['inchikey'].isin(G.keys())].reset_index(drop=True)
rho_rows = tr[tr['p'] == 'rho'].reset_index(drop=True); cw_rows = tr[tr['p'] != 'rho'].reset_index(drop=True)
rho_meas = rho_rows['value'].values / rho_rows['inchikey'].map(lambda k: sup[k]['M']).values
Zm = rho_rows['P_kPa'].values * 1000 / (rho_meas * R * rho_rows['T_K'].values)
opt = torch.optim.Adam(gnn.parameters(), lr=1e-4); rng = np.random.default_rng(7)
for it in range(ITER):
    if it % 400 == 0:
        dcw = solve(cw_rows); okc = np.where(np.isfinite(dcw))[0]; print(f"  [it {it}] densidades de estado recalculadas ({time.time()-t0:.0f}s)", flush=True)
    br = rng.choice(len(rho_rows), 256); Z, K, _, _, _ = props(rho_rows.iloc[br], rho_meas[br] / RR)
    e_rho = torch.nan_to_num(torch.clamp((Z - T_(Zm[br])) / torch.clamp(K, min=0.5), -0.5, 0.5), nan=0.5); l_rho = nn.functional.smooth_l1_loss(e_rho, torch.zeros_like(e_rho), beta=0.02)
    bc = okc[rng.choice(len(okc), 256)]; rows = cw_rows.iloc[bc]; _, _, cp, w, _ = props(rows, dcw[bc]); yv = T_(rows['value'].values)
    e_cw = torch.nan_to_num(torch.clamp((torch.where(T_((rows['p'] == 'w').values.astype(np.float32)) > 0, w, cp) - yv) / yv, -0.5, 0.5), nan=0.5)
    l_cw = nn.functional.smooth_l1_loss(e_cw, torch.zeros_like(e_cw), beta=0.02)
    ba = rng.choice(len(anchors), 128); Xb, Ab, segb, Bb = batch([anchors[i] for i in ba]); o = gnn(Xb, Ab, segb, Bb); t = torch.tensor((Ya[ba] - mu_a) / sd_a); mk = torch.isfinite(t)
    l_anc = ((o[mk] - t[mk]) ** 2).mean()
    loss = 20 * l_rho + 5 * l_cw + 0.5 * l_anc
    if torch.isfinite(loss):
        opt.zero_grad(); loss.backward()
        if all(torch.isfinite(q.grad).all() for q in gnn.parameters() if q.grad is not None):
            torch.nn.utils.clip_grad_norm_(gnn.parameters(), 1.0); opt.step()
        else: nskip = globals().get('nskip', 0) + 1; globals()['nskip'] = nskip
    if it % 200 == 0: print(f"  it {it}: dens med {e_rho.abs().median().item()*100:.2f}% | Cp/w med {e_cw.abs().median().item()*100:.2f}% ({time.time()-t0:.0f}s)", flush=True)
# --- evaluacion en las mismas filas de prueba que nuestro modelo (modeBe2e_f{FOLD})
ev = pd.read_csv(f'modeBe2e_f{FOLD}.csv.gz', low_memory=False); ev = ev[ev['inchikey'].isin(G.keys())].reset_index(drop=True)
dl = solve(ev); ok = np.isfinite(dl); pred = np.full(len(ev), np.nan)
Z, K, cp, w, _ = [v.detach().numpy() for v in props(ev[ok], dl[ok])]
rho = dl[ok] * RR * ev[ok]['inchikey'].map(lambda k: sup[k]['M']).values; p_ = ev[ok]['p'].values
pred[ok] = np.where(p_ == 'rho', rho, np.where(p_ == 'cp', cp, w))
ev['pred_GNNPC'] = pred; ev['err_GNNPC'] = (ev['pred_GNNPC'] - ev['value']).abs() / ev['value'] * 100
ev.to_csv(f'control_f{FOLD}.csv.gz', index=False); print(f"  pasos saltados por inestabilidad: {globals().get('nskip', 0)}"); print(f"[fold {FOLD}] listo ({time.time()-t0:.0f}s)")
