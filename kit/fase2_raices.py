"""FASE 2 (diagnostico, no cambia nada): raices de densidad que encuentra solve_delta (realft5.py) en las mediciones de densidad de prueba,
con el modelo +Tb ya entrenado de un fold (igual que calib.py). Para cada medicion de densidad se listan TODAS las raices de P(delta) = P,
la pendiente dP/ddelta en cada una (negativa = raiz mecanicamente inestable) y la energia de Gibbs que usa solve_delta para elegir.
Uso: python fase2_raices.py FOLD (con las variables de entorno de esa corrida). Salida: fase2_raices_f{FOLD}.csv"""
import os, sys
_src = open('modeB_tb.py').read()
exec(_src.split("for it in range(ITER):")[0])
ck = torch.load(f'decomp_dec_f{FOLD}.pt', weights_only=False); gnn.load_state_dict(ck['gnn']); net.load_state_dict(ck['net'])
for p_ in list(gnn.parameters()) + list(net.parameters()): p_.requires_grad_(False)
_c = open('calib.py').read(); exec("_gf = gnn_full" + _c.split("_gf = gnn_full", 1)[1].split("def eval_all")[0])
tb = pd.read_csv('tb_yaws.csv'); tb = tb[tb['inchikey'].isin(set(test_k))].drop_duplicates('inchikey')
keys_tb = sorted(set(tb['inchikey']) & {k for k in G if G[k] is not None})
rows_tb = pd.DataFrame(dict(inchikey=tb[tb['inchikey'].isin(keys_tb)]['inchikey'].values, T_K=tb[tb['inchikey'].isin(keys_tb)]['T_K'].values, value=101.325, fase='liquido', p='psat'))
fit_one(rows_tb)                                                    # misma calibracion con Tb que calib.py
tk = sorted(set(te['inchikey']) & set(keys_tb) & {k for k in G if G[k] is not None})
supB2 = refresh_supB(tk); t2 = te[te['inchikey'].isin(tk) & (te['p'] == 'rho')].reset_index(drop=True)
sup = supB2; Fd = feats(t2); sup = supA
out = []
for i in range(len(t2)):
    dd = T_(Fd['d'][i])[None].expand(len(grid), -1)
    A, Ad = [v.detach().numpy() for v in net.derivs(T_(np.full(len(grid), Fd['tau'][i])), T_(grid), dd, second=False)]
    pr = grid * Fd['rc'][i] * R * Fd['T'][i] * (1 + grid * Ad); idx = np.where(np.diff(np.sign(pr - Fd['P'][i])) != 0)[0]
    roots = [grid[k] + (grid[k + 1] - grid[k]) * (Fd['P'][i] - pr[k]) / (pr[k + 1] - pr[k]) for k in idx]
    slope = [(pr[k + 1] - pr[k]) / (grid[k + 1] - grid[k]) for k in idx]
    gib = [np.log(x) + np.interp(x, grid, A) + x * np.interp(x, grid, Ad) for x in roots]
    cand = [x for x in roots if x > 1.0] if Fd['fase'][i] == 'liquido' else roots
    cand = cand or roots
    elegida = cand[int(np.argmin([gib[roots.index(x)] for x in cand]))] if cand else np.nan    # regla de solve_delta
    estables = [x for x, s in zip(roots, slope) if s > 0]
    rho = lambda x: x * Fd['rc'][i] * Fd['M'][i]
    # malla extendida hasta delta = 8 (la de solve_delta termina en 3,9): hay una raiz liquida estable mas alla?
    ge = 10 ** np.linspace(-3.3, np.log10(8.0), 600); de_ = T_(Fd['d'][i])[None].expand(len(ge), -1)
    Ae, Ade = [v.detach().numpy() for v in net.derivs(T_(np.full(len(ge), Fd['tau'][i])), T_(ge), de_, second=False)]
    pe = ge * Fd['rc'][i] * R * Fd['T'][i] * (1 + ge * Ade); ie = np.where(np.diff(np.sign(pe - Fd['P'][i])) != 0)[0]
    re_ = [ge[k] + (ge[k + 1] - ge[k]) * (Fd['P'][i] - pe[k]) / (pe[k + 1] - pe[k]) for k in ie]; se_ = [(pe[k + 1] - pe[k]) for k in ie]
    est_ext = [x for x, sl in zip(re_, se_) if sl > 0 and x > 1.0]
    out.append(dict(inchikey=t2['inchikey'][i], name=t2['name'][i], T_K=t2['T_K'][i], P_kPa=t2['P_kPa'][i], value=t2['value'][i], n_raices=len(roots),
                    raices_rho=';'.join(f'{rho(x):.1f}' for x in roots), pendientes=';'.join('+' if s > 0 else '-' for s in slope), gibbs=';'.join(f'{g:.4f}' for g in gib),
                    rho_elegida=rho(elegida) if np.isfinite(elegida) else np.nan, elegida_estable=bool(elegida in estables) if np.isfinite(elegida) else False,
                    rho_mayor=rho(max(roots)) if roots else np.nan, delta_elegida=elegida, P_en_delta39_sobre_P=pr[-1] / Fd['P'][i],
                    raices_ext_rho=';'.join(f'{rho(x):.1f}' for x in re_), pendientes_ext=';'.join('+' if sl > 0 else '-' for sl in se_),
                    rho_liq_estable_ext=rho(max(est_ext)) if est_ext else np.nan, delta_liq_estable_ext=max(est_ext) if est_ext else np.nan))
O = pd.DataFrame(out); O['e_elegida'] = (O['rho_elegida'] - O['value']).abs() / O['value'] * 100; O['e_mayor'] = (O['rho_mayor'] - O['value']).abs() / O['value'] * 100; O['e_estable_ext'] = (O['rho_liq_estable_ext'] - O['value']).abs() / O['value'] * 100
O.to_csv(f'fase2_raices_f{FOLD}.csv', index=False)
print(f"mediciones de densidad: {len(O)} | con mas de una raiz liquida (>1 delta): {(O['n_raices'] > 1).sum()} | elegida inestable (dP/ddelta<0): {(~O['elegida_estable']).sum()} | elegida distinta de la mayor: {(O['rho_elegida'] != O['rho_mayor']).sum()}")
print(O[O['name'].str.contains('carvone|octadienal', na=False)][['name', 'T_K', 'value', 'raices_rho', 'pendientes', 'gibbs', 'rho_elegida', 'e_elegida', 'e_mayor', 'raices_ext_rho', 'pendientes_ext', 'e_estable_ext']].to_string(index=False))
print(f"elegida inestable y liquido estable solo mas alla de delta 3,9: {((~O['elegida_estable']) & (O['delta_liq_estable_ext'] > 3.9)).sum()} | sin ninguna raiz liquida estable ni con la malla extendida: {O['rho_liq_estable_ext'].isna().sum()}")
c = O.groupby('inchikey')[['e_elegida', 'e_mayor', 'e_estable_ext']].median(); print(f"mediana por compuesto: regla actual {c['e_elegida'].median():.2f}% | raiz de mayor densidad {c['e_mayor'].median():.2f}% | liquida estable con malla extendida {c['e_estable_ext'].median():.2f}%")
