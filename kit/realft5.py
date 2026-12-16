"""PASO 5: reentrenar (afinar) la Helmholtz neuronal con MEDICIONES EXPERIMENTALES de ThermoML (densidad, Cp, velocidad del sonido),
separando COMPUESTOS de entrenamiento (80 %) y de prueba (20 %, nunca vistos). Se mantiene el entrenamiento con CoolProp (no olvidar).
Perdidas experimentales (relativas, todas salen de la MISMA funcion de Helmholtz):
  densidad: (Z_red - Z_medido)/K_red  ~ error relativo de densidad     (Z = P/(rho R T), K = 1 + 2 d Ad + d^2 Add)
  Cp, w   : error relativo evaluado en la densidad del estado (re-calculada con la red 3 veces durante el entrenamiento)"""
import numpy as np, pandas as pd, torch, pickle, time, warnings; warnings.filterwarnings('ignore')
exec(open('realtest_eval.py').read().split("# ---------------- 3. datos experimentales de prueba")[0])   # datos CoolProp + HelmNet + red pre-entrenada
torch.set_num_threads(int(__import__('os').environ.get('HILOS', '2'))); t0 = time.time()
sup = pickle.load(open('thermoml_support.pkl', 'rb'))
ex = pd.read_csv('thermoml_clean.csv.gz', low_memory=False)
ex = ex[ex['p'].isin(['rho', 'cp', 'w']) & ex['fase'].isin(['liquido', 'gas', 'fluido'])]
ok_k = sorted(k for k, r in sup.items() if not r['en_coolprop'] and 'rhoc_mol' in r and 'cp0_v' in r and np.isfinite(r.get('M', np.nan))
              and all(np.isfinite([r['Tc'], r['Pc'], r['Vc'], r['omega']])))
ex = ex[ex['inchikey'].isin(ok_k)].copy(); ex['Tr'] = ex['T_K'] / ex['inchikey'].map(lambda k: sup[k]['Tc'])
ex = ex[ex['Tr'] < 0.9]                                   # se excluye la zona con Tc dudosas (ver diagnostico)
keys = sorted(ex['inchikey'].unique()); rs = np.random.default_rng(42); rs.shuffle(keys)
import sys; FOLD = int(sys.argv[1]); test_k = set(keys[FOLD::5]); train_k = set(keys) - test_k; TEST14 = set()
import os
if os.environ.get('GRUPO14') == '1' and not os.environ.get('FAM'):   # [GRUPO14] etapa 5 sin fuga: folds por esqueleto (14 caracteres del InChIKey); PARTE = fold 0-4
    _g14 = sorted({k[:14] for k in keys}); np.random.default_rng(42).shuffle(_g14); TEST14 = set(_g14[int(os.environ.get('PARTE', FOLD))::5])
    test_k = {k for k in keys if k[:14] in TEST14}; train_k = {k for k in keys if k[:14] not in TEST14}
    print(f"FOLDS AGRUPADOS POR 14 CARACTERES: parte {os.environ.get('PARTE', FOLD)}, {len(test_k)} compuestos de prueba", flush=True)
if os.environ.get('FAM'):
    _fam = pd.read_csv(os.environ.get('FAMCSV', 'families.csv')); test_k = set(_fam[_fam['family'] == os.environ['FAM']]['inchikey']); TEST14 = {k[:14] for k in test_k}; train_k = {k for k in keys if k[:14] not in TEST14}   # [FUGA] tambien estereoisomeros (mismo grafo para la GNN)
    print(f"FAMILIA EXCLUIDA: {os.environ['FAM']} ({len(test_k)} compuestos de prueba)", flush=True)
tr = ex[ex['inchikey'].isin(train_k)].sample(frac=1, random_state=0); tr = tr[tr.groupby(['inchikey', 'p', 'fase']).cumcount() < 60].reset_index(drop=True)
te = ex[ex['inchikey'].isin(test_k)].sample(frac=1, random_state=0); te = te[te.groupby(['inchikey', 'p', 'fase']).cumcount() < 25].reset_index(drop=True)
print(f"entrenamiento experimental: {len(tr)} mediciones de {tr['inchikey'].nunique()} compuestos | prueba: {len(te)} de {te['inchikey'].nunique()} compuestos NUNCA vistos", flush=True)
def cp0_at(r, T): m = np.isfinite(r['cp0_v']); return np.interp(T, r['cp0_T'][m], r['cp0_v'][m])
def feats(df):
    r = [sup[k] for k in df['inchikey']]
    return dict(tau=np.array([x['Tc'] for x in r]) / df['T_K'].values, Tc=np.array([x['Tc'] for x in r]), rc=np.array([x['rhoc_mol'] for x in r]),
                M=np.array([x['M'] for x in r]), d=np.stack([(np.array([x['omega'], x['Pc'] / (x['rhoc_mol'] * R * x['Tc'])]) - Dm) / Ds for x in r]).astype(np.float32),
                cp0=np.array([cp0_at(x, T) for x, T in zip(r, df['T_K'].values)]), T=df['T_K'].values, P=df['P_kPa'].values * 1000,
                y=df['value'].values, p=df['p'].values, fase=df['fase'].values)
grid = 10 ** np.linspace(-3.3, np.log10(3.9), 300)
_RAIZ_MAYOR = os.environ.get('RAIZ_LIQ') == 'mayor'
def solve_delta(F, i_all):
    out = np.full(len(i_all), np.nan)
    for j, i in enumerate(i_all):
        dd = T_(F['d'][i])[None].expand(len(grid), 2)
        A, Ad = [v.detach().numpy() for v in net.derivs(T_(np.full(len(grid), F['tau'][i])), T_(grid), dd, second=False)]
        pr = grid * F['rc'][i] * R * F['T'][i] * (1 + grid * Ad); idx = np.where(np.diff(np.sign(pr - F['P'][i])) != 0)[0]
        if len(idx) == 0: continue
        roots = [grid[k] + (grid[k + 1] - grid[k]) * (F['P'][i] - pr[k]) / (pr[k + 1] - pr[k]) for k in idx]
        if F['fase'][i] == 'liquido' and _RAIZ_MAYOR:   # [RAIZ] opcion: la raiz liquida estable (dP/ddelta > 0) de mayor densidad, como two_roots; sin la opcion, igual que antes
            st_ = [x for x, k in zip(roots, idx) if pr[k + 1] > pr[k] and x > 1.0]; out[j] = max(st_) if st_ else max(roots); continue
        if F['fase'][i] == 'liquido': roots = [x for x in roots if x > 1.0] or roots
        if F['fase'][i] == 'gas': roots = [x for x in roots if x < 1.0] or roots
        gib = [np.log(x) + np.interp(x, grid, A) + x * np.interp(x, grid, Ad) for x in roots]; out[j] = roots[int(np.argmin(gib))]
    return out
def props_at(F, idx, delta):
    """densidad->Z, Cp, w de la red en (T, delta) dados (tensores, diferenciable)"""
    t = T_(F['tau'][idx]); dl = T_(delta); A, Ad, Att, Add, Adt = net.derivs(t, dl, T_(F['d'][idx]))
    K = 1 + 2 * dl * Ad + dl ** 2 * Add; cv = T_(F['cp0'][idx]) / R - 1 - t ** 2 * Att; num = (1 + dl * Ad - dl * t * Adt) ** 2
    cp = (cv + num / K) * R; w = torch.sqrt(torch.clamp(R * T_(F['T'][idx]) / T_(F['M'][idx]) * (K + num / cv), min=1.0))
    return 1 + dl * Ad, K, cp, w
def evaluate(F, tag):
    dl = solve_delta(F, np.arange(len(F['y'])))
    ok = np.isfinite(dl); pred = np.full(len(dl), np.nan)
    with torch.enable_grad():
        Z, K, cp, w = [v.detach().numpy() for v in props_at(F, np.where(ok)[0], dl[ok])]
    rho = dl[ok] * F['rc'][ok] * F['M'][ok]; p = F['p'][ok]
    pred[ok] = np.where(p == 'rho', rho, np.where(p == 'cp', cp, w)); return pred
Fte = feats(te); te['pred_antes'] = evaluate(Fte, 'antes'); print(f"red ANTES evaluada ({time.time()-t0:.0f}s)", flush=True)
Ftr = feats(tr)
rho_meas = Ftr['y'] / Ftr['M']                                         # mol/m3 para filas de densidad
is_rho = Ftr['p'] == 'rho'; idx_rho = np.where(is_rho)[0]; idx_cw = np.where(~is_rho)[0]
delta_rho = rho_meas[idx_rho] / Ftr['rc'][idx_rho]; Zmeas = Ftr['P'][idx_rho] / (rho_meas[idx_rho] * R * Ftr['T'][idx_rho])
opt = torch.optim.Adam(net.parameters(), lr=3e-4); rng = np.random.default_rng(1); ITER = 3000
for it in range(ITER):
    if it % 1000 == 0:
        delta_cw = solve_delta(Ftr, idx_cw); okc = np.isfinite(delta_cw); print(f"  densidades Cp/w recalculadas (it {it}, {time.time()-t0:.0f}s)", flush=True)
    b = rng.integers(0, len(X), 2048); t, dl, dd = T_(tau_[b]), T_(de_[b]), T_(Dd[b])
    A, Ad, Att, Add, Adt = net.derivs(t, dl, dd); Pp = torch.stack([A, dl * Ad, t ** 2 * Att, dl ** 2 * Add, dl * t * Adt], 1)
    l_cp = (((Pp - T_(S[b])) / T_(sc)) ** 2).mean()                              # CoolProp (no olvidar)
    br = rng.choice(len(idx_rho), 512); i = idx_rho[br]
    Z, K, _, _ = props_at(Ftr, i, delta_rho[br]); e_rho = torch.clamp((Z - T_(Zmeas[br])) / torch.clamp(K, min=0.5), -0.5, 0.5)
    l_rho = torch.nn.functional.smooth_l1_loss(e_rho, torch.zeros_like(e_rho), beta=0.02)
    ic = np.where(okc)[0]; bc = rng.choice(len(ic), 512); i = idx_cw[ic[bc]]
    _, _, cp, w = props_at(Ftr, i, delta_cw[ic[bc]]); yv = T_(Ftr['y'][i]); isw = T_((Ftr['p'][i] == 'w').astype(np.float32))
    e_cw = torch.clamp((torch.where(isw > 0, w, cp) - yv) / yv, -0.5, 0.5); l_cw = torch.nn.functional.smooth_l1_loss(e_cw, torch.zeros_like(e_cw), beta=0.02)
    loss = l_cp + 20 * l_rho + 5 * l_cw
    opt.zero_grad(); loss.backward(); torch.nn.utils.clip_grad_norm_(net.parameters(), 1.0); opt.step()
    if it % 500 == 0: print(f"  it {it}: CoolProp {l_cp.item():.4f} | densidad med {e_rho.abs().median().item()*100:.2f}% | Cp/w med {e_cw.abs().median().item()*100:.2f}%", flush=True)
torch.save(dict(state=net.state_dict(), Dm=Dm, Ds=Ds, test_k=sorted(test_k)), f'realft_net_f{FOLD}.pt')
te['pred_despues'] = evaluate(Fte, 'despues')
# Peng-Robinson en la prueba
def pr_one(x):
    r = sup[x['inchikey']]; T = x['T_K']; Pp = x['P_kPa'] * 1000
    try:
        e = PR(Tc=r['Tc'], Pc=r['Pc'], omega=r['omega'], T=T, P=Pp); opts = [ph for ph in 'lg' if getattr(e, 'V_' + ph, None) is not None]
        ph = 'l' if (x['fase'] == 'liquido' and 'l' in opts) else ('g' if (x['fase'] == 'gas' and 'g' in opts) else min((getattr(e, 'G_dep_' + q), q) for q in opts)[1])
        V = getattr(e, 'V_' + ph); c0 = cp0_at(r, T); Cp = c0 + getattr(e, 'Cp_dep_' + ph); Cv = c0 - R + getattr(e, 'Cv_dep_' + ph)
        w2 = -V ** 2 / r['M'] * (Cp / Cv) * getattr(e, 'dP_dV_' + ph)
        return {'rho': r['M'] / V, 'cp': Cp, 'w': np.sqrt(w2) if w2 > 0 else np.nan}[x['p']]
    except Exception: return np.nan
te['pred_PR'] = [pr_one(x) for _, x in te.iterrows()]
for c in ['antes', 'despues', 'PR']: te['err_' + c] = (te['pred_' + c] - te['value']).abs() / te['value'] * 100
te.to_csv(f'realft_test_f{FOLD}.csv.gz', index=False)
lab = {'rho': 'Densidad', 'cp': 'Cp', 'w': 'Velocidad del sonido'}
print("\n=== COMPUESTOS DE PRUEBA NUNCA VISTOS (sin tablas CoolProp) — mediana por compuesto ===")
for (p, f), g in te.groupby(['p', 'fase']):
    c = g.groupby('inchikey')[['err_antes', 'err_despues', 'err_PR']].median()
    if len(c) < 3: continue
    print(f"{lab[p]:22s} {f:8s} comp {len(c):4d} | red SOLO CoolProp {c['err_antes'].median():5.1f}% | red + ThermoML {c['err_despues'].median():5.1f}% | PR {c['err_PR'].median():5.1f}% | mejora en {100*(c['err_despues']<c['err_antes']).mean():3.0f}% de compuestos")
print("FIN")
