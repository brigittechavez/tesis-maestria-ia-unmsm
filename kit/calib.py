"""MODO 'UN DATO': la red entrenada (fold 0, sin compuestos de prueba) + UN solo dato facil de conseguir por molecula nueva.
Se congela todo y se ajusta UN numero por compuesto (correccion de la escala de temperatura, ln Tc) con:
  (a) su punto de ebullicion normal (Yaws; los de prueba NUNCA se usaron al entrenar), o
  (b) un solo dato de presion de vapor (el de temperatura media); se evalua en los demas.
Luego se evalua TODO (presion de vapor, densidad, Cp, velocidad del sonido) con esa correccion, para ver que no se rompa nada."""
import os, sys
_src = open('modeB_tb.py').read()
exec(_src.split("for it in range(ITER):")[0])
ck = torch.load(f'decomp_dec_f{FOLD}.pt', weights_only=False); gnn.load_state_dict(ck['gnn']); net.load_state_dict(ck['net'])
for p_ in list(gnn.parameters()) + list(net.parameters()): p_.requires_grad_(False)
exec("def psat_eval" + _src.split("def psat_eval")[1].split("te_ps['pred_E2E']")[0])
_gf = gnn_full; MODE = {'m': None}; PIDX = {}; PAR = torch.zeros(1, 1)
def consts(keys, with_emb=False):
    y, e = _gf([G[k] for k in keys]); y = y * SDG + MU
    if MODE['m'] == 'fit':
        ix = [PIDX.get(k, -1) for k in keys]; m = torch.tensor([float(i >= 0) for i in ix])
        y = torch.cat([y[:, :1] + PAR[torch.tensor([max(i, 0) for i in ix])] * m[:, None], y[:, 1:]], 1)
    out = (torch.exp(y[:, 0]), torch.exp(y[:, 1]), torch.exp(y[:, 2]), y[:, 3])
    return out + (e,) if with_emb else out
def fit_one(rows):
    """ajusta 1 numero por compuesto para que la red reproduzca esas filas de presion de vapor"""
    global PAR, PIDX
    keys = sorted(set(rows['inchikey'])); PIDX = {k: i for i, k in enumerate(keys)}; PAR = torch.zeros(len(keys), 1, requires_grad=True)
    MODE['m'] = 'fit'; o = torch.optim.Adam([PAR], lr=0.01)
    for it in range(300):
        if it % 30 == 0: L_, V_ = two_roots(rows, rows['value'].values.astype(float)); ok_ = np.where(np.isfinite(L_))[0]
        if len(ok_) == 0: break
        e_ = torch.clamp(dgibbs(rows.iloc[ok_], L_[ok_], V_[ok_], rows['value'].values.astype(float)[ok_]), -1, 1)
        l_ = nn.functional.smooth_l1_loss(e_, torch.zeros_like(e_), beta=0.02); o.zero_grad(); l_.backward(); o.step()
    print(f"    correccion mediana de la escala de temperatura: {PAR.detach().abs().median().item()*100:.2f}%", flush=True)
def eval_all(tag, keys_ok):
    tp = te_ps[te_ps['inchikey'].isin(keys_ok)].reset_index(drop=True)
    tp['pred'], e = psat_eval(tp); tp['e'] = np.abs(e)   # [SALIDA] se guarda tambien la prediccion (para ensamble y dispersion)
    tk = sorted(set(te['inchikey']) & set(keys_ok) & {k for k in G if G[k] is not None})
    global sup
    supB2 = refresh_supB(tk); t2 = te[te['inchikey'].isin(tk)].reset_index(drop=True)
    sup = supB2; t2['pred'] = evaluate(feats(t2), tag); sup = supA
    t2['e'] = (t2['pred'] - t2['value']).abs() / t2['value'] * 100
    r = dict(psat=tp.groupby('inchikey')['e'].median().median(), n_psat=tp['inchikey'].nunique())
    for p in ('rho', 'cp', 'w'): r[p] = t2[t2['p'] == p].groupby('inchikey')['e'].median().median()
    r['n_rcw'] = t2['inchikey'].nunique(); return r, tp, t2
tb = pd.read_csv('tb_yaws.csv'); tb = tb[tb['inchikey'].isin(set(test_k))].drop_duplicates('inchikey')
keys_tb = sorted(set(tb['inchikey']) & {k for k in G if G[k] is not None})
print(f"  compuestos de prueba con punto de ebullicion conocido: {len(keys_tb)}", flush=True)
res = {}
MODE['m'] = None; res['solo molecula'], _, _ = eval_all('base', keys_tb); print('  RESULTADO', res, flush=True)
rows_tb = pd.DataFrame(dict(inchikey=tb[tb['inchikey'].isin(keys_tb)]['inchikey'].values, T_K=tb[tb['inchikey'].isin(keys_tb)]['T_K'].values, value=101.325, fase='liquido', p='psat'))
print("  (a) calibrando con el punto de ebullicion...", flush=True); fit_one(rows_tb)
res['molecula + Tb'], tpa, t2a = eval_all('tb', keys_tb)
print('  RESULTADO', res, flush=True); tpa.to_csv(f'calib_tb_psat_f{FOLD}.csv.gz', index=False); t2a.to_csv(f'calib_tb_rcw_f{FOLD}.csv.gz', index=False)
# (b) un dato de presion de vapor (el de temperatura mediana); se evalua en el resto
MODE['m'] = None
_ts = te_ps.sort_values('T_K').reset_index(drop=True); _ts['_r'] = _ts.groupby('inchikey').cumcount(); _ts['_n'] = _ts.groupby('inchikey')['T_K'].transform('size'); one = _ts[_ts['_r'] == _ts['_n'] // 2].reset_index(drop=True)
print("  (b) calibrando con UN dato de presion de vapor...", flush=True); fit_one(one[['inchikey', 'T_K', 'value', 'fase', 'p']])
rest = te_ps.merge(one[['inchikey', 'T_K']], on=['inchikey', 'T_K'], how='left', indicator=True); rest = rest[rest['_merge'] == 'left_only'].drop(columns='_merge')
rest = rest.reset_index(drop=True); rest['pred'], eb = psat_eval(rest); rest['e'] = np.abs(eb)   # [SALIDA]
res['molecula + 1 Psat'] = dict(psat=rest.groupby('inchikey')['e'].median().median(), n_psat=rest['inchikey'].nunique())
print("\n  RESUMEN (fold 0, compuestos NUNCA vistos; mediana por compuesto)")
for k, r in res.items():
    print(f"    {k:20s} Psat {r['psat']:5.1f}% (n={r['n_psat']})" + (f" | dens {r['rho']:.2f}% | Cp {r['cp']:.2f}% | w {r['w']:.2f}% (n={r['n_rcw']})" if 'rho' in r else ''))
