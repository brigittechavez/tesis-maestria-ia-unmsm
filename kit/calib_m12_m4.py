"""DSRM iteracion 2 (caso de refrigeracion). Modos de calibracion con DOS datos por compuesto sobre el modelo ya entrenado (no cambia el
entrenamiento, ni calib.py, ni calib_modos.py). Se ajustan DOS numeros del modelo por compuesto: la escala de temperatura (ln Tc, columna 0
de la GNN) y el factor acentrico que recibe la red (columna 3, la "pendiente" de la presion de vapor).
  tb : solo Tb de Yaws, un numero (ln Tc), igual que calib.py (a)  -> linea base con las mismas filas de evaluacion
  m1 : Tb + factor acentrico tabulado. El factor acentrico se convierte en el punto de presion de vapor que lo define,
       T = 0,7 Tc_tab y P = Pc_tab * 10^(-1 - omega_tab) (Tc, Pc y omega de la libreria chemicals). Sin esos datos, el compuesto queda en +Tb.
  m2 : Tb + la medicion de presion de vapor de prueba mas cercana a Tr = 0,8 (Tr0 = T/Tc de thermoml_support.pkl). Sin datos, queda en +Tb.
Evaluacion (todos los modos sobre las MISMAS filas): presion de vapor de prueba SIN el punto usado por m2, densidad, Cp y velocidad del
sonido de prueba, y entalpia de vaporizacion derivada del modelo (hV - hL en la saturacion, solucionador de orc_modelo.py) a la Tb y a
298,15 K de la tabla CRC (y a 298,15 K de Gharagheizi), donde haya dato tabulado.
Ajuste igual que calib_modos.py (Adam lr 0,01, 300 pasos, misma perdida), ahora con 2 columnas.
Uso: python calib_m12.py FOLD (mismas variables de entorno de la corrida; evaluacion con RAIZ_LIQ=mayor).
Salidas: m12_{modo}_{psat|rcw|dhvap}_f{FOLD}.csv.gz y m12_calib_f{FOLD}.csv"""
import os, sys
_src = open('modeB_tb_m4.py').read()   # [M4] copia de calib_m12.py que usa modeB_tb_m4.py (mismo modelo; solo cambia la exclusion del pool para fluidos sin ficha)
exec(_src.split("for it in range(ITER):")[0])
ck = torch.load(f'decomp_dec_f{FOLD}.pt', weights_only=False); gnn.load_state_dict(ck['gnn']); net.load_state_dict(ck['net'])
for p_ in list(gnn.parameters()) + list(net.parameters()): p_.requires_grad_(False)
exec("def psat_eval" + _src.split("def psat_eval")[1].split("te_ps['pred_E2E']")[0])
_gf = gnn_full; MODE = {'m': None}; PIDX = {}; PAR = torch.zeros(1, 2)
def consts(keys, with_emb=False):
    y, e = _gf([G[k] for k in keys]); y = y * SDG + MU
    if MODE['m'] == 'fit':
        ix = [PIDX.get(k, -1) for k in keys]; m = torch.tensor([float(i >= 0) for i in ix])[:, None]; P_ = PAR[torch.tensor([max(i, 0) for i in ix])] * m
        y = torch.cat([y[:, :1] + P_[:, :1], y[:, 1:3], y[:, 3:4] + P_[:, 1:2], y[:, 4:]], 1)
    out = (torch.exp(y[:, 0]), torch.exp(y[:, 1]), torch.exp(y[:, 2]), y[:, 3])
    return out + (e,) if with_emb else out
def ajustar(rows, ncol):
    """ncol = 1: solo ln Tc; ncol = 2: ln Tc y factor acentrico. Filas de presion de vapor (kPa); compuestos con una sola fila usan solo ln Tc."""
    global PAR, PIDX
    rows = rows.reset_index(drop=True); keys = sorted(set(rows['inchikey'])); PIDX = {k: i for i, k in enumerate(keys)}
    dos = torch.tensor([float(ncol == 2 and (rows['inchikey'] == k).sum() >= 2) for k in keys])[:, None]
    PAR = torch.zeros(len(keys), 2, requires_grad=True); MODE['m'] = 'fit'; o = torch.optim.Adam([PAR], lr=0.01)
    msk = torch.cat([torch.ones(len(keys), 1), dos], 1)
    for it in range(300):
        if it % 30 == 0: L_, V_ = two_roots(rows, rows['value'].values.astype(float)); ok_ = np.where(np.isfinite(L_))[0]
        if len(ok_) == 0: break
        e_ = torch.clamp(dgibbs(rows.iloc[ok_], L_[ok_], V_[ok_], rows['value'].values.astype(float)[ok_]), -1, 1)
        l_ = nn.functional.smooth_l1_loss(e_, torch.zeros_like(e_), beta=0.02); o.zero_grad(); l_.backward(); PAR.grad *= msk; o.step()
    P_ = PAR.detach().numpy()
    print(f"    {len(keys)} compuestos ({int(dos.sum())} con 2 datos): |corr ln Tc| mediana {np.median(np.abs(P_[:, 0]))*100:.2f}% | |corr omega| mediana {np.median(np.abs(P_[dos[:, 0].numpy() > 0, 1])) if dos.sum() else float('nan'):.4f}", flush=True)
    # control: error del ajuste en sus propias filas
    rows['pred'], e = psat_eval(rows); print(f"    error en los puntos de ajuste: mediana {np.nanmedian(np.abs(e)):.2f}% , max {np.nanmax(np.abs(e)):.2f}%", flush=True)
    return {k: P_[i] for i, k in enumerate(keys)}
# ---- solucionador de saturacion de orc_modelo.py (sin cambios) para la entalpia de vaporizacion
import orc_termo as OT
_o = open('orc_modelo.py', encoding='utf-8').read(); exec("GRID = " + _o.split("GRID = ", 1)[1].split("# control:")[0])
class _GI0:      # la entalpia de vaporizacion no depende del gas ideal (se cancela); esto solo llena la interfaz
    cp0 = staticmethod(lambda T: 4 * R + 0 * np.asarray(T, float)); h0 = staticmethod(lambda T: 0 * np.asarray(T, float)); s0 = staticmethod(lambda T, rho: 0 * np.asarray(T, float))
from chemicals import CAS_from_any, omega as _om, Tc as _tc, Pc as _pc
from chemicals.phase_change import Hvap_data_CRC as _CRC, Hvap_data_Gharagheizi as _GH
def tab(k):
    try: cas = CAS_from_any('InChIKey=' + k)
    except Exception: return {}
    r = dict(cas=cas, omega=_om(cas), Tc=_tc(cas), Pc=_pc(cas))
    if cas in _CRC.index: r.update(Tb_crc=_CRC.loc[cas, 'Tb'], Hvap_Tb_crc=_CRC.loc[cas, 'HvapTb'], Hvap298_crc=_CRC.loc[cas, 'Hvap298'])
    if cas in _GH.index: r.update(Hvap298_gh=_GH.loc[cas, 'Hvap298'])
    return r
def dhvap(keys, Tdict, M_ = None):
    out = []
    for k in sorted(keys):
        Ts = [(n, T) for n, T in Tdict.get(k, []) if np.isfinite(T)]
        if not Ts: continue
        try:
            eos = ModelEOS(k, _GI0, sup[k]['M']); o = eos.sat(np.array([T for _, T in Ts]))
            for i, (n, T) in enumerate(Ts): out.append(dict(inchikey=k, punto=n, T_K=T, dhvap_pred=o['hV'][i] - o['hL'][i], psat_pred_kPa=o['P'][i] / 1000))
        except Exception as ex: print('   dhvap sin calcular', k, ex, flush=True)
    return pd.DataFrame(out)
def evaluar(tag, cor, quitar, TD):
    """evalua con las correcciones cor {inchikey: (dlnTc, domega)} los compuestos de cor, sin las filas de 'quitar'"""
    global sup, PAR, PIDX
    keys = sorted(cor); PIDX = {k: i for i, k in enumerate(keys)}; PAR = torch.tensor(np.array([cor[k] for k in keys]), dtype=torch.float32); MODE['m'] = 'fit'
    tp = te_ps[te_ps['inchikey'].isin(keys)].reset_index(drop=True)
    t2 = te[te['inchikey'].isin(keys) & te['inchikey'].map(lambda k: G.get(k) is not None)].reset_index(drop=True)
    q = quitar[['inchikey', 'T_K', 'value', 'p']].drop_duplicates().assign(_q=1)
    tp = tp.merge(q, on=['inchikey', 'T_K', 'value', 'p'], how='left'); tp = tp[tp['_q'].isna()].drop(columns='_q').reset_index(drop=True)
    if len(tp): tp['pred'], e = psat_eval(tp); tp['e'] = np.abs(e)
    if len(t2):
        supB2 = refresh_supB(sorted(set(t2['inchikey']))); sup = supB2; t2['pred'] = evaluate(feats(t2), tag); sup = supA
        t2['e'] = (t2['pred'] - t2['value']).abs() / t2['value'] * 100
    dh = dhvap(keys, TD)
    tp.to_csv(f'm12_{tag}_psat_f{FOLD}.csv.gz', index=False); t2.to_csv(f'm12_{tag}_rcw_f{FOLD}.csv.gz', index=False); dh.to_csv(f'm12_{tag}_dhvap_f{FOLD}.csv.gz', index=False)
    r = dict(modo=tag, n_psat=tp['inchikey'].nunique() if len(tp) else 0, psat=tp.groupby('inchikey')['e'].median().median() if len(tp) else np.nan)
    for p in ('rho', 'cp', 'w'): r[p] = t2[t2['p'] == p].groupby('inchikey')['e'].median().median() if len(t2) else np.nan
    print('  RESULTADO', r, flush=True); MODE['m'] = None; return r
gk = {k for k in G if G[k] is not None}
tb = pd.read_csv('tb_yaws.csv'); tb = tb[tb['inchikey'].isin(set(test_k))].drop_duplicates('inchikey')
keys_tb = sorted(set(tb['inchikey']) & gk); tb = tb[tb['inchikey'].isin(keys_tb)]
rows_tb = pd.DataFrame(dict(inchikey=tb['inchikey'].values, T_K=tb['T_K'].values, value=101.325, fase='liquido', p='psat'))
TAB = {k: tab(k) for k in keys_tb}
TD = {k: [('Tb_crc', float(t.get('Tb_crc', np.nan)))] + [('298', 298.15)] for k, t in TAB.items() if any(np.isfinite(float(t.get(c, np.nan))) for c in ('Hvap_Tb_crc', 'Hvap298_crc', 'Hvap298_gh'))}
# punto de m2: medicion de prueba mas cercana a Tr0 = 0,8
_p = te_ps[te_ps['inchikey'].isin(keys_tb) & te_ps['Tr0'].notna()].copy(); _p['_d'] = (_p['Tr0'] - 0.8).abs()
p08 = _p.sort_values(['inchikey', '_d', 'T_K', 'value']).groupby('inchikey').head(1).drop(columns='_d').reset_index(drop=True)
# punto de m1: el que define el factor acentrico
m1r = [dict(inchikey=k, T_K=0.7 * t['Tc'], value=t['Pc'] * 10 ** (-1 - t['omega']) / 1000, fase='liquido', p='psat')
       for k, t in TAB.items() if all(np.isfinite([t.get('Tc', np.nan), t.get('Pc', np.nan), t.get('omega', np.nan)]))]
m1r = pd.DataFrame(m1r)
print(f"  compuestos de prueba con Tb de Yaws {len(keys_tb)} | con Tc, Pc y omega tabulados {len(m1r)} | con medicion para m2 {len(p08)} | con dhvap CRC {sum('Hvap_Tb_crc' in t for t in TAB.values())}", flush=True)
cal, res = [], []
for tag, filas, nc in (('tb', rows_tb, 1), ('m1', pd.concat([rows_tb, m1r], ignore_index=True), 2), ('m2', pd.concat([rows_tb, p08[['inchikey', 'T_K', 'value', 'fase', 'p']]], ignore_index=True), 2)):
    print(f"  modo {tag}", flush=True); MODE['m'] = None; c = ajustar(filas, nc)
    for k, v in c.items(): cal.append(dict(modo=tag, inchikey=k, dlnTc=v[0], domega=v[1]))
    res.append(evaluar(tag, c, p08, TD))
C = pd.DataFrame(cal); C.to_csv(f'm12_calib_f{FOLD}.csv', index=False)
pd.DataFrame([dict(inchikey=k, **t) for k, t in TAB.items()]).to_csv(f'm12_tabulados_f{FOLD}.csv', index=False)
p08.to_csv(f'm12_punto_m2_f{FOLD}.csv', index=False); m1r.to_csv(f'm12_punto_m1_f{FOLD}.csv', index=False)
print("\n  RESUMEN (compuestos de prueba; mediana por compuesto; presion de vapor sin el punto de m2)"); print(pd.DataFrame(res).round(2).to_string(index=False))
