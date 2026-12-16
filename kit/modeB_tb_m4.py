"""MODO B de PUNTA A PUNTA: GNN + Helmholtz se afinan JUNTAS con las mediciones de ThermoML (compuestos de entrenamiento).
Las constantes (Tc, Pc, Vc, omega) salen de la GNN y son DIFERENCIABLES: el error en densidad/Cp/w corrige tambien a la GNN.
Anclas para no olvidar: (1) datos criticos medidos del pool (sin compuestos de prueba), (2) datos CoolProp."""
import sys, numpy as np, pandas as pd, torch, torch.nn as nn, pickle, time
FOLD = int(sys.argv[1]); ITER = int(sys.argv[2]) if len(sys.argv) > 2 else 1200
_s = open('realft5.py').read().replace('.expand(len(grid), 2)', '.expand(len(grid), -1)'); exec(_s.split("Fte = feats(te)")[0])
ck = torch.load(f'realft_net_f{FOLD}.pt', weights_only=False); net.load_state_dict(ck['state'])
import os
ASSOC = os.environ.get('ASSOC', '0') == '1'; SEED = int(os.environ.get('SEED', '0')); TAG = os.environ.get('TAG', 'x')
torch.manual_seed(SEED)
if ASSOC:
    # TERMINO DE ASOCIACION (Wertheim, esquema 2B) en variables reducidas, para TODAS las moleculas:
    #   q = delta * kappa(z) * (exp(eps(z) * tau) - 1),  X = 2 / (1 + sqrt(1 + 4 q)),  a_assoc = 2 (ln X - X/2 + 1/2)
    # kappa y eps los predice la red desde la huella z; si la molecula no se asocia, la red puede llevar kappa -> 0.
    net.assoc = nn.Linear(16, 2)
    with torch.no_grad(): net.assoc.weight.mul_(0.01); net.assoc.bias.copy_(torch.tensor([np.log(1e-3), 4.0]))
    _base_alphar = net.alphar
    def _alphar_assoc(tau, delta, d):
        A = _base_alphar(tau, delta, d); c = net.assoc(net.enc(d))
        kap = torch.exp(torch.clamp(c[:, 0], max=2.0)); eps = torch.clamp(nn.functional.softplus(c[:, 1]), max=12.0)
        q = delta * kap * (torch.exp(eps * tau) - 1); X = 2 / (1 + torch.sqrt(1 + 4 * q))
        return A + 2 * (torch.log(X) - X / 2 + 0.5)
    net.alphar = _alphar_assoc
EMB = os.environ.get('EMB', '0') == '1'; EDIM = 128
net.proj = nn.Linear(EDIM, 16)
with torch.no_grad(): net.proj.weight.zero_(); net.proj.bias.zero_()
def _zfun(d):
    z = net.enc(d[:, :2])
    return z + net.proj(d[:, 2:]) if (EMB and d.shape[1] > 2) else z
def _alphar_full(tau, delta, d):
    z = _zfun(d); A = delta * net.f(torch.cat([tau[:, None], delta[:, None], torch.log(delta)[:, None], z], 1)).squeeze(1)
    c = net.crit(z).view(-1, 5, net.K); n = 0.5 * torch.tanh(c[:, 0]); Ak = 0.5 * torch.exp(c[:, 1]); Bk = 0.5 * torch.exp(c[:, 2])
    Ck = 15 * torch.exp(c[:, 3]); Dk = 400 * torch.exp(c[:, 4]); dd2 = (delta[:, None] - 1) ** 2 + 1e-10
    theta = (1 - tau[:, None]) + Ak * dd2 ** (1 / (2 * BETA_C)); Dl = theta ** 2 + Bk * dd2 ** 3.5 + 1e-10
    psi = torch.exp(-Ck * dd2 - Dk * (tau[:, None] - 1) ** 2); A = A + (n * Dl ** net.bexp * delta[:, None] * psi).sum(1)
    if ASSOC:
        cc = net.assoc(z); kap = torch.exp(torch.clamp(cc[:, 0], max=2.0)); eps = torch.clamp(nn.functional.softplus(cc[:, 1]), max=12.0)
        q = delta * kap * (torch.exp(eps * tau) - 1); X = 2 / (1 + torch.sqrt(1 + 4 * q)); A = A + 2 * (torch.log(X) - X / 2 + 0.5)
    return A
net.alphar = _alphar_full
_p = open('pipelineC2.py').read(); exec("def batch" + _p.split("def batch")[1].split("def train_and_predict")[0])
exec("def pr_one" + _s.split("def pr_one")[1].split("te['pred_PR']")[0])
# [M4] fluidos de validacion CoolProp sin ficha en thermoml_support.pkl: quedan fuera del pool de la GNN por esqueleto (TEST14)
_m = open('modeB.py').read(); _a4 = "{sup[k]['CAS'] for k in test_k}"; assert _m.count(_a4) == 1; _m = _m.replace(_a4, "{sup[k]['CAS'] for k in test_k if k in sup}"); _b4 = "for k in test_k:\n    r = dict(sup[k])"; assert _m.count(_b4) == 1; _m = _m.replace(_b4, "for k in [k for k in test_k if k in sup]:\n    r = dict(sup[k])"); exec("from rdkit import Chem\nELEM = " + _m.split("ELEM = ", 1)[1].split("supA = sup")[0])   # entrena 2 GNN sin compuestos de prueba + supB (antes)
_feats0 = feats
def feats(df):
    F = _feats0(df)
    if EMB and all('emb' in sup[k] for k in df['inchikey']): F['d'] = np.concatenate([F['d'], np.stack([sup[k]['emb'] for k in df['inchikey']])], 1).astype(np.float32)
    return F
supA = sup
PSAT = os.environ.get('PSAT', '0') == '1'
_ps = pd.read_csv('thermoml_clean.csv.gz', low_memory=False); _ps = _ps[(_ps['p'] == 'psat') & (_ps['fase'] == 'liquido') & _ps['inchikey'].isin(sup.keys())]
_ps = _ps[_ps['inchikey'].map(lambda k: isinstance(sup[k].get('smiles'), str))]
_ps['Tr0'] = _ps['T_K'] / _ps['inchikey'].map(lambda k: sup[k].get('Tc', np.nan)); _ps = _ps[(_ps['Tr0'] < 0.9) | _ps['Tr0'].isna()]
_ps = _ps[(_ps['value'] > 0.05) & (_ps['value'] < 5000)].sample(frac=1, random_state=0)                 # 0.05 kPa - 5 MPa
tr_ps = _ps[~_ps['inchikey'].isin(test_k) & ~_ps['inchikey'].str[:14].isin(TEST14)]; tr_ps = tr_ps[tr_ps.groupby('inchikey').cumcount() < 30].reset_index(drop=True)
te_ps = _ps[_ps['inchikey'].isin(test_k)]; te_ps = te_ps[te_ps.groupby('inchikey').cumcount() < 12].reset_index(drop=True)
print(f"  presion de vapor: entrenamiento {len(tr_ps)} datos de {tr_ps['inchikey'].nunique()} compuestos | prueba {len(te_ps)} de {te_ps['inchikey'].nunique()}", flush=True)
TB = os.environ.get('TB', '0') == '1'; WTB = float(os.environ.get('WTB', '10'))
_WGAS = float(os.environ.get('WGAS', '0')); _WVAP = float(os.environ.get('WVAP', '0'))   # [M4] DSRM (apagados por defecto, sin cambio)
SMI = {}
if TB:
    _tb = pd.read_csv('tb_yaws.csv'); _tb = _tb[~_tb['inchikey'].isin(set(test_k) | set(te_ps['inchikey'])) & ~_tb['inchikey'].astype(str).str[:14].isin(TEST14)]
    SMI = dict(zip(_tb['inchikey'], _tb['smiles']))
    tr_tb = pd.DataFrame(dict(inchikey=_tb['inchikey'].values, T_K=_tb['T_K'].values, value=101.325, fase='liquido', p='psat'))
    print(f"  puntos de ebullicion (Yaws) para entrenamiento: {len(tr_tb)} compuestos (sin compuestos de prueba)", flush=True)
else: tr_tb = pd.DataFrame(columns=['inchikey', 'T_K', 'value', 'fase', 'p'])
gnn = gnns[SEED % 2]                                                           # se afina la GNN de semilla 0
G = {}
for k in set(tr['inchikey']) | set(te['inchikey']) | set(tr_ps['inchikey']) | set(te_ps['inchikey']) | set(tr_tb['inchikey']):
    _smi = sup[k]['smiles'] if k in sup else SMI.get(k); gr = graph(_smi) if isinstance(_smi, str) else None; G[k] = dict(X=gr[0], E=gr[1]) if gr is not None else None
tr = tr[tr['inchikey'].map(lambda k: G.get(k) is not None)].reset_index(drop=True)
MU, SDG = torch.tensor(mu_g, dtype=torch.float32), torch.tensor(sd_g, dtype=torch.float32)
def gnn_full(graphs):
    Xb, A, seg, B = batch(graphs); h = torch.relu(gnn.emb(Xb))
    for m_, u_ in zip(gnn.msg, gnn.upd): h = u_(torch.sparse.mm(A, torch.relu(m_(h))), h)
    S = torch.zeros(B, h.shape[1]).index_add_(0, seg, h); cnt = torch.zeros(B).index_add_(0, seg, torch.ones(len(seg)))[:, None]
    e = gnn.out[1](gnn.out[0](torch.cat([S, S / cnt], 1))); return gnn.out[2](e), e
def consts(keys, with_emb=False):
    y, e = gnn_full([G[k] for k in keys]); y = y * SDG + MU
    out = (torch.exp(y[:, 0]), torch.exp(y[:, 1]), torch.exp(y[:, 2]), y[:, 3])
    return out + (e,) if with_emb else out
def make_d(w, Zc, e):
    d = torch.stack([(w - float(Dm[0])) / float(Ds[0]), (Zc - float(Dm[1])) / float(Ds[1])], 1)
    return torch.cat([d, e], 1) if EMB else d
def props_dyn(rows, delta=None):
    keys = list(rows['inchikey']); uk = sorted(set(keys)); pos = {k: i for i, k in enumerate(uk)}; ix = torch.tensor([pos[k] for k in keys])
    Tc, Pc, Vc, w, e = [v[ix] for v in consts(uk, True)]
    T = T_(rows['T_K'].values); tau = Tc / T; Zc = Pc * Vc / (R * Tc)
    d = make_d(w, Zc, e)
    if delta is None: dl = T_(rows['value'].values / rows['inchikey'].map(lambda k: sup[k]['M']).values) * Vc       # rho medido * Vc
    else: dl = T_(delta)
    A, Ad, Att, Add, Adt = net.derivs(tau, dl, d)
    K = 1 + 2 * dl * Ad + dl ** 2 * Add; cp0 = T_([cp0_at(sup[k], t) for k, t in zip(keys, rows['T_K'].values)])
    cv = cp0 / R - 1 - tau ** 2 * Att; num = (1 + dl * Ad - dl * tau * Adt) ** 2; M = T_([sup[k]['M'] for k in keys])
    return 1 + dl * Ad, K, (cv + num / K) * R, torch.sqrt(torch.clamp(R * T / M * (K + num / cv), min=1.0))
def refresh_supB(keys):
    with torch.no_grad(): Tc, Pc, Vc, w, e = [v.numpy() for v in consts(keys, True)]
    out = {}
    for i, k in enumerate(keys):
        r = dict(supA[k]); r.update(Tc=float(Tc[i]), Pc=float(Pc[i]), Vc=float(Vc[i]), omega=float(w[i]), rhoc_mol=1 / float(Vc[i]), emb=e[i]); out[k] = r
    return out
tr_ps = tr_ps[tr_ps['inchikey'].map(lambda k: G.get(k) is not None)].reset_index(drop=True)
tr_tb = tr_tb[tr_tb['inchikey'].map(lambda k: G.get(k) is not None)].reset_index(drop=True)
te_ps = te_ps[te_ps['inchikey'].map(lambda k: G.get(k) is not None)].reset_index(drop=True)
grid_ps = 10 ** np.linspace(-6, np.log10(3.9), 400)
def two_roots(rows, P_kPa):
    """densidades (mol/m3) del liquido y del vapor a la presion P con la red y la GNN actuales"""
    keys = list(rows['inchikey']); uk = sorted(set(keys))
    with torch.no_grad(): Tc, Pc, Vc, w, e = consts(uk, True); dall = make_d(w, Pc * Vc / (R * Tc), e); Tc, Pc, Vc, w = [v.numpy() for v in (Tc, Pc, Vc, w)]
    C = {k: (Tc[i], Pc[i], Vc[i], w[i], dall[i]) for i, k in enumerate(uk)}; rL = np.full(len(rows), np.nan); rV = np.full(len(rows), np.nan)
    for j, (k, T, P) in enumerate(zip(keys, rows['T_K'].values, P_kPa)):
        tc, pc, vc, ww, dk = C[k]; d = dk[None].expand(len(grid_ps), -1)
        A, Ad = [v.detach().numpy() for v in net.derivs(T_(np.full(len(grid_ps), tc / T)), T_(grid_ps), d, second=False)]
        pr = grid_ps / vc * R * T * (1 + grid_ps * Ad); idx = np.where(np.diff(np.sign(pr - P * 1000)) != 0)[0]
        if len(idx) < 2: continue
        roots = [grid_ps[i] + (grid_ps[i + 1] - grid_ps[i]) * (P * 1000 - pr[i]) / (pr[i + 1] - pr[i]) for i in idx]
        if max(roots) < 1.0: continue
        rL[j], rV[j] = max(roots) / vc, min(roots) / vc
    return rL, rV
def dgibbs(rows, rL, rV, P_kPa):
    """g_liq - g_vap (adimensional) a T y P: g/RT = alpha_r + ln(rho) + P/(rho R T) (+ terminos iguales en ambas fases)"""
    keys = list(rows['inchikey']); uk = sorted(set(keys)); pos = {k: i for i, k in enumerate(uk)}; ix = torch.tensor([pos[k] for k in keys])
    Tc, Pc, Vc, w, e = [v[ix] for v in consts(uk, True)]; T = T_(rows['T_K'].values); tau = Tc / T; Zc = Pc * Vc / (R * Tc)
    d = make_d(w, Zc, e); P = T_(P_kPa * 1000)
    out = []
    for rr in (T_(rL), T_(rV)):
        A = net.alphar(tau, rr * Vc, d); out.append(A + torch.log(rr) + P / (rr * R * T))
    return out[0] - out[1]
_cpG, _cpidx = [], []
for gi, g_ in enumerate(data):
    try:
        mm = Chem.MolFromInchi(CP.get_fluid_param_string(g_['f'], 'INCHI')); gr_ = graph(Chem.MolToSmiles(mm)) if mm is not None else None
    except Exception: gr_ = None
    _cpG.append(dict(X=gr_[0], E=gr_[1]) if gr_ is not None else None)
_cp_has = np.array([x is not None for x in _cpG]); _cp_list = [x for x in _cpG if x is not None]; _cp_pos = np.cumsum(_cp_has) - 1
_row_fluid = np.concatenate([np.full(len(g_['X']), gi) for gi, g_ in enumerate(data)])
print(f"  fluidos CoolProp con huella GNN: {_cp_has.sum()} de {len(data)}", flush=True)
rho_rows = tr[tr['p'] == 'rho'].reset_index(drop=True); cw_rows = tr[tr['p'] != 'rho'].reset_index(drop=True)
Zm_all = (rho_rows['P_kPa'].values * 1000) / (rho_rows['value'].values / rho_rows['inchikey'].map(lambda k: sup[k]['M']).values * R * rho_rows['T_K'].values)
poolG = [m for m in trainG]; Ypool = (np.stack([m['y'] for m in poolG]) - mu_g) / sd_g
_assoc_p = list(net.assoc.parameters()) if ASSOC else []; _ids = {id(p) for p in _assoc_p} | {id(p) for p in net.proj.parameters()}
opt = torch.optim.Adam([{'params': gnn.parameters(), 'lr': 1e-4}, {'params': [p for p in net.parameters() if id(p) not in _ids], 'lr': 1e-4}] + ([{'params': _assoc_p, 'lr': 1e-2}] if ASSOC else []) + ([{'params': list(net.proj.parameters()), 'lr': 1e-3}] if EMB else [])); rng = np.random.default_rng(7 + SEED)
sch = torch.optim.lr_scheduler.CosineAnnealingLR(opt, ITER)
for it in range(ITER):
    if it % 400 == 0:
        sup = refresh_supB(sorted(set(cw_rows['inchikey']))) | {k: supA[k] for k in supA if k not in set(cw_rows['inchikey'])}
        Fcw = feats(cw_rows); dcw = solve_delta(Fcw, np.arange(len(cw_rows))); okc = np.where(np.isfinite(dcw))[0]; sup = supA
        if PSAT and it % 400 == 0:
            psL, psV = two_roots(tr_ps, tr_ps['value'].values); okp = np.where(np.isfinite(psL))[0]
            if TB: tbL, tbV = two_roots(tr_tb, tr_tb['value'].values.astype(float)); okt = np.where(np.isfinite(tbL))[0]; print(f"  [it {it}] raices L/V en puntos de ebullicion: {len(okt)} de {len(tr_tb)}", flush=True)
            print(f"  [it {it}] raices L/V para presion de vapor: {len(okp)} de {len(tr_ps)}", flush=True)
        print(f"  [it {it}] densidades de estado recalculadas con la GNN actual ({time.time()-t0:.0f}s)", flush=True)
    b = rng.integers(0, len(X), 1024); t, dl, dd = T_(tau_[b]), T_(de_[b]), T_(Dd[b])
    if EMB:
        b = b[_cp_has[_row_fluid[b]]]; t, dl, dd = T_(tau_[b]), T_(de_[b]), T_(Dd[b])
        _, ecp = gnn_full(_cp_list); dd = torch.cat([dd, ecp[torch.tensor(_cp_pos[_row_fluid[b]])]], 1)
    A, Ad, Att, Add, Adt = net.derivs(t, dl, dd); Pp = torch.stack([A, dl * Ad, t ** 2 * Att, dl ** 2 * Add, dl * t * Adt], 1)
    l_cool = (((Pp - T_(S[b])) / T_(sc)) ** 2).mean()
    if _WGAS > 0:   # [M4a] densidades de gas sorteadas con peso WGAS
        _pr = np.where(rho_rows['fase'].values == 'gas', _WGAS, 1.0); br = rng.choice(len(rho_rows), 256, p=_pr / _pr.sum())
    else: br = rng.choice(len(rho_rows), 256)
    Z, K, _, _ = props_dyn(rho_rows.iloc[br])
    e_rho = torch.clamp((Z - T_(Zm_all[br])) / torch.clamp(K, min=0.5), -0.5, 0.5); l_rho = nn.functional.smooth_l1_loss(e_rho, torch.zeros_like(e_rho), beta=0.02)
    if _WGAS > 0:   # [M4a] velocidad del sonido y Cp de gas sorteados con peso WGAS
        _pc = np.where(cw_rows['fase'].values[okc] == 'gas', _WGAS, 1.0); bc = okc[rng.choice(len(okc), 256, p=_pc / _pc.sum())]
    else: bc = okc[rng.choice(len(okc), 256)]
    rows = cw_rows.iloc[bc]; _, _, cp, w = props_dyn(rows, dcw[bc]); yv = T_(rows['value'].values)
    e_cw = torch.clamp((torch.where(T_((rows['p'] == 'w').values.astype(np.float32)) > 0, w, cp) - yv) / yv, -0.5, 0.5)
    l_cw = nn.functional.smooth_l1_loss(e_cw, torch.zeros_like(e_cw), beta=0.02)
    bp = rng.choice(len(poolG), 128); Xb, Ab, segb, Bb = batch([poolG[i] for i in bp]); l_pool = ((gnn(Xb, Ab, segb, Bb) - T_(Ypool[bp])) ** 2).mean()
    loss = l_cool + 20 * l_rho + 5 * l_cw + 0.5 * l_pool
    if _WVAP > 0:   # [M4b] no idealidad del vapor de los fluidos CoolProp de entrenamiento: error relativo de dalphar/ddelta en delta <= 0,3
        if it == 0:   # (lado vapor; en delta -> 0 es B*rho_c, la restriccion del segundo virial). Piso en el denominador cerca de la T de Boyle
            _vix = np.where((de_ <= 0.3) & (_cp_has[_row_fluid] if EMB else True))[0]; _adr = S[_vix, 1] / de_[_vix]; _fl = 0.1 * np.median(np.abs(_adr))
            print(f"  [M4b] estados de vapor del ancla CoolProp: {len(_vix)} (piso {_fl:.4f})", flush=True)
        bv = rng.choice(len(_vix), 256); iv = _vix[bv]; tv, dv, ddv = T_(tau_[iv]), T_(de_[iv]), T_(Dd[iv])
        if EMB: ddv = torch.cat([ddv, ecp[torch.tensor(_cp_pos[_row_fluid[iv]])]], 1)
        _, Adv, _, _, _ = net.derivs(tv, dv, ddv); _ar = T_(_adr[bv])
        e_v = torch.clamp((Adv - _ar) / torch.clamp(_ar.abs(), min=float(_fl)), -1, 1); loss = loss + _WVAP * nn.functional.smooth_l1_loss(e_v, torch.zeros_like(e_v), beta=0.02)
    if PSAT and len(okp) > 0:
        bq = okp[rng.choice(len(okp), 256)]; rows_p = tr_ps.iloc[bq]
        e_ps = torch.clamp(dgibbs(rows_p, psL[bq], psV[bq], rows_p['value'].values), -1, 1); l_ps = nn.functional.smooth_l1_loss(e_ps, torch.zeros_like(e_ps), beta=0.02)
        loss = loss + float(os.environ.get('WPS', '5')) * l_ps; _eps_med = e_ps.abs().median().item()
        if TB and len(okt) > 0:
            bt = okt[rng.choice(len(okt), 256)]; rows_t = tr_tb.iloc[bt]
            e_tb = torch.clamp(dgibbs(rows_t, tbL[bt], tbV[bt], rows_t['value'].values.astype(float)), -1, 1)
            loss = loss + WTB * nn.functional.smooth_l1_loss(e_tb, torch.zeros_like(e_tb), beta=0.02)
    opt.zero_grad(); loss.backward(); torch.nn.utils.clip_grad_norm_(list(gnn.parameters()) + list(net.parameters()), 1.0); opt.step(); sch.step()
    if it % 200 == 0: print(f"  it {it}: Psat(dG) med {globals().get('_eps_med', float('nan'))*100:.1f}% | dens med {e_rho.abs().median().item()*100:.2f}% | Cp/w med {e_cw.abs().median().item()*100:.2f}% | ancla GNN {l_pool.item():.3f} ({time.time()-t0:.0f}s)", flush=True)
test_keys = sorted(set(te['inchikey']) & {k for k in G if G[k] is not None})
supB2 = refresh_supB(test_keys)
errTc = [abs(supB2[k]['Tc'] - supA[k]['Tc']) / supA[k]['Tc'] * 100 for k in test_keys]; print(f"  error mediano Tc (prueba) tras punta a punta: {np.median(errTc):.1f}%")
te = te[te['inchikey'].isin(test_keys)].reset_index(drop=True)
sup = supB2; te['pred_E2E'] = evaluate(feats(te), 'e2e'); sup = supA
te['err_E2E'] = (te['pred_E2E'] - te['value']).abs() / te['value'] * 100
te.to_csv(f'assoc_{TAG}_f{FOLD}.csv.gz', index=False)
def psat_eval(df):
    lnP = np.full(len(df), np.log(1.0))
    for _ in range(25):
        pk = np.exp(lnP); rL, rV = two_roots(df, pk); ok = np.isfinite(rL)
        if ok.sum() == 0: break
        with torch.no_grad(): dg = dgibbs(df[ok], rL[ok], rV[ok], pk[ok]).numpy()
        Tt = df['T_K'].values[ok]; ZL = pk[ok] * 1000 / (rL[ok] * R * Tt); ZV = pk[ok] * 1000 / (rV[ok] * R * Tt)
        lnP[ok] = lnP[ok] + np.clip(dg / (ZV - ZL), -2, 2); lnP[~ok] = lnP[~ok] - 1.0
    pred = np.where(np.isfinite(two_roots(df, np.exp(lnP))[0]), np.exp(lnP), np.nan)
    return pred, (pred - df['value'].values) / df['value'].values * 100
te_ps['pred_E2E'], err = psat_eval(te_ps); te_ps['err_E2E'] = np.abs(err); te_ps['sesgo'] = err
te_ps.to_csv(f'assocPS_{TAG}_f{FOLD}.csv.gz', index=False)
_trs = tr_ps[tr_ps['inchikey'].isin(pd.Series(tr_ps['inchikey'].unique()).sample(120, random_state=1))].groupby('inchikey').head(8).reset_index(drop=True)
_trs['pred'], err2 = psat_eval(_trs); _trs['err'] = np.abs(err2); _trs['sesgo'] = err2
print(f"  DIAGNOSTICO presion de vapor | ENTRENAMIENTO (vistos): mediana {_trs.groupby('inchikey')['err'].median().median():.1f}% | PRUEBA (nunca vistos): mediana {te_ps.groupby('inchikey')['err_E2E'].median().median():.1f}%")
print(f"  sesgo (signo) mediano: entrenamiento {np.nanmedian(_trs['sesgo']):+.1f}% | prueba {np.nanmedian(te_ps['sesgo']):+.1f}%")
_trs['Tr'] = _trs['T_K'] / _trs['inchikey'].map(lambda k: supA[k].get('Tc', np.nan)); te_ps['Tr'] = te_ps['T_K'] / te_ps['inchikey'].map(lambda k: supA[k].get('Tc', np.nan))
for lo, hi in [(0, 0.55), (0.55, 0.7), (0.7, 0.9)]:
    a_ = _trs[(_trs['Tr'] >= lo) & (_trs['Tr'] < hi)]['err']; b_ = te_ps[(te_ps['Tr'] >= lo) & (te_ps['Tr'] < hi)]['err_E2E']
    print(f"    Tr {lo:.2f}-{hi:.2f}: entrenamiento {np.nanmedian(a_) if len(a_) else np.nan:5.1f}% (n={len(a_)}) | prueba {np.nanmedian(b_) if len(b_) else np.nan:5.1f}% (n={len(b_)})")
