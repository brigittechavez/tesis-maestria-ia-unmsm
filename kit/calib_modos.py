"""FASE 3: modos de calibracion con UN dato por compuesto sobre el modelo ya entrenado (no cambia el entrenamiento ni calib.py).
  tb    : punto de ebullicion de Yaws -> escala de temperatura (ln Tc), igual que calib.py (a)
  rho1  : la medicion de densidad (liquido) mas cercana a 298,15 K -> escala de volumen (ln Vc); ese punto sale de la evaluacion
  psat1 : la medicion de presion de vapor mas cercana a 298,15 K -> escala de temperatura (ln Tc); ese punto sale de la evaluacion
Para cada modo se evaluan TODAS las propiedades de prueba (presion de vapor, densidad, Cp, w) en los puntos restantes, y la presion de
vapor de cada compuesto de prueba entre 50 y 80 C (curva, para el caso del limon). Ajuste igual que fit_one de calib.py (Adam, 300 pasos).
Uso: python calib_modos.py FOLD (mismas variables de entorno de la corrida). Salidas: modos_{modo}_{psat|rcw|curva}_f{FOLD}.csv.gz, modos_calib_f{FOLD}.csv"""
import os, sys
_src = open('modeB_tb.py').read()
exec(_src.split("for it in range(ITER):")[0])
ck = torch.load(f'decomp_dec_f{FOLD}.pt', weights_only=False); gnn.load_state_dict(ck['gnn']); net.load_state_dict(ck['net'])
for p_ in list(gnn.parameters()) + list(net.parameters()): p_.requires_grad_(False)
exec("def psat_eval" + _src.split("def psat_eval")[1].split("te_ps['pred_E2E']")[0])
_gf = gnn_full; MODE = {'m': None, 'col': 0}; PIDX = {}; PAR = torch.zeros(1, 1)
def consts(keys, with_emb=False):
    y, e = _gf([G[k] for k in keys]); y = y * SDG + MU
    if MODE['m'] == 'fit':
        ix = [PIDX.get(k, -1) for k in keys]; m = torch.tensor([float(i >= 0) for i in ix]); c = MODE['col']
        y = torch.cat([y[:, :c], y[:, c:c + 1] + PAR[torch.tensor([max(i, 0) for i in ix])] * m[:, None], y[:, c + 1:]], 1)
    out = (torch.exp(y[:, 0]), torch.exp(y[:, 1]), torch.exp(y[:, 2]), y[:, 3])
    return out + (e,) if with_emb else out
def ajustar(rows, col, tipo):
    """un numero por compuesto en la columna col (0 = ln Tc, 2 = ln Vc) para reproducir rows (presion de vapor o densidad)"""
    global PAR, PIDX
    keys = sorted(set(rows['inchikey'])); PIDX = {k: i for i, k in enumerate(keys)}; PAR = torch.zeros(len(keys), 1, requires_grad=True)
    MODE['m'] = 'fit'; MODE['col'] = col; o = torch.optim.Adam([PAR], lr=0.01); rows = rows.reset_index(drop=True)
    if tipo == 'rho': Zm = T_((rows['P_kPa'].values * 1000) / (rows['value'].values / rows['inchikey'].map(lambda k: sup[k]['M']).values * R * rows['T_K'].values))
    for it in range(300):
        if tipo == 'psat':
            if it % 30 == 0: L_, V_ = two_roots(rows, rows['value'].values.astype(float)); ok_ = np.where(np.isfinite(L_))[0]
            if len(ok_) == 0: break
            e_ = torch.clamp(dgibbs(rows.iloc[ok_], L_[ok_], V_[ok_], rows['value'].values.astype(float)[ok_]), -1, 1)
        else:
            Z, K, _, _ = props_dyn(rows); e_ = torch.clamp((Z - Zm) / torch.clamp(K, min=0.5), -0.5, 0.5)
        l_ = nn.functional.smooth_l1_loss(e_, torch.zeros_like(e_), beta=0.02); o.zero_grad(); l_.backward(); o.step()
    print(f"    {tipo}: correccion mediana {PAR.detach().abs().median().item()*100:.2f}% en {len(keys)} compuestos", flush=True)
    return dict(zip(keys, PAR.detach().numpy()[:, 0]))
def evaluar(tag, keys_ok, quitar):
    """evalua presion de vapor y densidad/Cp/w de los compuestos keys_ok, sin las filas de 'quitar' (el dato usado para calibrar)"""
    global sup
    tp = te_ps[te_ps['inchikey'].isin(keys_ok)].reset_index(drop=True)
    t2 = te[te['inchikey'].isin(keys_ok) & te['inchikey'].map(lambda k: G.get(k) is not None)].reset_index(drop=True)
    if quitar is not None:
        q = quitar[['inchikey', 'T_K', 'value', 'p']].drop_duplicates().assign(_q=1)
        tp = tp.merge(q, on=['inchikey', 'T_K', 'value', 'p'], how='left'); tp = tp[tp['_q'].isna()].drop(columns='_q').reset_index(drop=True)
        t2 = t2.merge(q, on=['inchikey', 'T_K', 'value', 'p'], how='left'); t2 = t2[t2['_q'].isna()].drop(columns='_q').reset_index(drop=True)
    if len(tp): tp['pred'], e = psat_eval(tp); tp['e'] = np.abs(e)
    if len(t2):
        supB2 = refresh_supB(sorted(set(t2['inchikey']))); sup = supB2; t2['pred'] = evaluate(feats(t2), tag); sup = supA
        t2['e'] = (t2['pred'] - t2['value']).abs() / t2['value'] * 100
    cur = pd.DataFrame([(k, T) for k in sorted(keys_ok) for T in np.arange(323.15, 353.16, 5.0)], columns=['inchikey', 'T_K']); cur['value'] = 1.0; cur['fase'] = 'liquido'; cur['p'] = 'psat'
    cur['pred'], _ = psat_eval(cur); cur = cur.drop(columns='value')
    tp.to_csv(f'modos_{tag}_psat_f{FOLD}.csv.gz', index=False); t2.to_csv(f'modos_{tag}_rcw_f{FOLD}.csv.gz', index=False); cur.to_csv(f'modos_{tag}_curva_f{FOLD}.csv.gz', index=False)
    r = dict(modo=tag, n_psat=tp['inchikey'].nunique() if len(tp) else 0, psat=tp.groupby('inchikey')['e'].median().median() if len(tp) else np.nan)
    for p in ('rho', 'cp', 'w'): r[p] = t2[t2['p'] == p].groupby('inchikey')['e'].median().median() if len(t2) else np.nan
    print('  RESULTADO', r, flush=True); return r
def mas_cercano(df):
    d = df.assign(_d=(df['T_K'] - 298.15).abs()).sort_values(['inchikey', '_d', 'T_K', 'P_kPa', 'value'])
    return d.groupby('inchikey').head(1).drop(columns='_d').reset_index(drop=True)
gk = {k for k in G if G[k] is not None}; cal = []; res = []
# --- modo tb (igual que calib.py a)
tb = pd.read_csv('tb_yaws.csv'); tb = tb[tb['inchikey'].isin(set(test_k))].drop_duplicates('inchikey')
keys_tb = sorted(set(tb['inchikey']) & gk)
rows_tb = pd.DataFrame(dict(inchikey=tb[tb['inchikey'].isin(keys_tb)]['inchikey'].values, T_K=tb[tb['inchikey'].isin(keys_tb)]['T_K'].values, value=101.325, fase='liquido', p='psat'))
print("  modo tb", flush=True); c = ajustar(rows_tb, 0, 'psat'); cal += [dict(modo='tb', inchikey=k, T_K=t, valor=101.325, correccion=c.get(k)) for k, t in zip(rows_tb['inchikey'], rows_tb['T_K'])]
res.append(evaluar('tb', set(keys_tb), None))
# --- modo rho1 (escala de volumen con la densidad liquida mas cercana a 298,15 K)
MODE['m'] = None
d1 = mas_cercano(te[(te['p'] == 'rho') & (te['fase'] == 'liquido') & te['inchikey'].isin(gk)])
print(f"  modo rho1 ({len(d1)} compuestos)", flush=True); c = ajustar(d1, 2, 'rho')
cal += [dict(modo='rho1', inchikey=k, T_K=t, P_kPa=pp, valor=v, correccion=c.get(k)) for k, t, pp, v in zip(d1['inchikey'], d1['T_K'], d1['P_kPa'], d1['value'])]
res.append(evaluar('rho1', set(d1['inchikey']), d1))
# --- modo psat1 (escala de temperatura con la presion de vapor mas cercana a 298,15 K)
MODE['m'] = None
p1 = mas_cercano(te_ps[te_ps['inchikey'].isin(gk)])
print(f"  modo psat1 ({len(p1)} compuestos)", flush=True); c = ajustar(p1[['inchikey', 'T_K', 'P_kPa', 'value', 'fase', 'p']], 0, 'psat')
cal += [dict(modo='psat1', inchikey=k, T_K=t, P_kPa=pp, valor=v, correccion=c.get(k)) for k, t, pp, v in zip(p1['inchikey'], p1['T_K'], p1['P_kPa'], p1['value'])]
res.append(evaluar('psat1', set(p1['inchikey']), p1))
pd.DataFrame(cal).to_csv(f'modos_calib_f{FOLD}.csv', index=False)
print("\n  RESUMEN (compuestos de prueba; mediana por compuesto)"); print(pd.DataFrame(res).round(2).to_string(index=False))
