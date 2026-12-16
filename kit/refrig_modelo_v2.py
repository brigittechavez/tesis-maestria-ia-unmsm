"""REFRIGERACION V2 (DSRM iteracion 2) con NUESTRO modelo, una semilla. Igual que refrig_modelo.py (corre orc_modelo.py con CASO=refrig:
mismo modelo, mismo solucionador, mismas condiciones), salvo la calibracion, que usa el modo elegido en la validacion (MODO_CAL):
  tb : Tb, un numero (ln Tc)                        -> identico a refrig_modelo.py
  m1 : Tb + factor acentrico tabulado (chemicals): punto T = 0,7 Tc_tab, P = Pc_tab 10^(-1-omega); dos numeros (ln Tc y factor acentrico)
  m2 : Tb + la medicion de presion de vapor de prueba mas cercana a Tr0 = 0,8; dos numeros
La calibracion con dos numeros es la funcion ajustar de calib_m12.py (sin cambios). Fluidos sin el segundo dato quedan en +Tb.
Uso: MODO_CAL=m1 SUFIJO=_v2 python refrig_modelo_v2.py FOLD (variables de entorno del entrenamiento del caso).
Salidas refrig_props_mod_f{FOLD}{SUFIJO}.csv, refrig_ciclo_mod_f{FOLD}{SUFIJO}.csv, refrig_calib_mod_f{FOLD}{SUFIJO}.csv"""
import os
os.environ['CASO'] = 'refrig'; MODO_CAL = os.environ.get('MODO_CAL', 'tb'); SUFIJO = os.environ.get('SUFIJO', '_v2')
_o = open('orc_modelo.py', encoding='utf-8').read(); _m = open('calib_m12.py', encoding='utf-8').read()
_cal_viejo = """_c = open('calib.py').read(); exec("_gf = gnn_full" + _c.split("_gf = gnn_full", 1)[1].split("def eval_all")[0])"""
_cal_nuevo = """exec("_gf = gnn_full; MODE" + _m.split("_gf = gnn_full; MODE", 1)[1].split("# ---- solucionador")[0])"""
_fit_viejo = "fit_one(rows_tb)"
_fit_nuevo = """from chemicals import CAS_from_any, omega as _om, Tc as _tc, Pc as _pc
def _tab(k):
    try: cas = CAS_from_any('InChIKey=' + k); return dict(omega=_om(cas), Tc=_tc(cas), Pc=_pc(cas))
    except Exception: return {}
if MODO_CAL == 'm1':
    _r2 = [dict(inchikey=k, T_K=0.7 * t['Tc'], value=t['Pc'] * 10 ** (-1 - t['omega']) / 1000, fase='liquido', p='psat') for k, t in ((k, _tab(k)) for k in FL['inchikey'])
           if all(np.isfinite([t.get('Tc', np.nan) or np.nan, t.get('Pc', np.nan) or np.nan, t.get('omega', np.nan) or np.nan]))]
    ROWS2 = pd.DataFrame(_r2)
elif MODO_CAL == 'm2':
    _p = te_ps[te_ps['inchikey'].isin(set(FL['inchikey'])) & te_ps['Tr0'].notna()].copy(); _p['_d'] = (_p['Tr0'] - 0.8).abs()
    ROWS2 = _p.sort_values(['inchikey', '_d', 'T_K', 'value']).groupby('inchikey').head(1)[['inchikey', 'T_K', 'value', 'fase', 'p']].reset_index(drop=True)
else: ROWS2 = pd.DataFrame(columns=['inchikey', 'T_K', 'value', 'fase', 'p'])
print(f"  modo de calibracion {MODO_CAL}: {len(ROWS2)} fluidos con segundo dato", flush=True)
ROWS2.to_csv(f'refrig_segundo_dato_f{FOLD}{SUFIJO}.csv', index=False)
_cor = ajustar(pd.concat([rows_tb, ROWS2], ignore_index=True), 1 if MODO_CAL == 'tb' else 2); PAR = PAR.detach()"""
_suf_viejo = "_suf = '_prueba' if PRUEBA else ''"
for a in (_cal_viejo, _fit_viejo, _suf_viejo): assert _o.count(a) == 1, a
_o = _o.replace(_cal_viejo, _cal_nuevo).replace(_fit_viejo, _fit_nuevo).replace(_suf_viejo, "_suf = SUFIJO")
exec(_o)
