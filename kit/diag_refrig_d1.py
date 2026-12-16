"""DSRM iteracion 2, diagnostico D1 (no cambia el modelo ni recalcula nada con el): atribucion del error del COP y de la capacidad
volumetrica (VCC) del caso de refrigeracion V1, con las salidas ya guardadas (refrig_ciclo_*.csv y refrig_props_*.csv).
Descomposicion EXACTA en logaritmos (cada termino es la parte del error que desaparece si esa magnitud fuera la de la referencia):
  COP = q / w                     -> ln(COP_m/COP_r) = ln(q_m/q_r) - ln(w_m/w_r)
  q = dhvap(Te) - dhL             (dhL = hL(Tcond) - hL(Te), entalpia del liquido; dhvap = entalpia de vaporizacion a Te)
                                  -> ln(q_m/q_r) = ln(q_m/q_a) [dhvap] + ln(q_a/q_r) [liquido], con q_a = dhvap_r - dhL_m
  VCC = rhoV(Te) * q              -> ln(VCC_m/VCC_r) = ln(rhoV_m/rhoV_r) + ln(q_m/q_r)
  rhoV = P M / (Z R T)            -> ln(rhoV_m/rhoV_r) = ln(Psat_m/Psat_r) [presion de vapor] - ln(Z_m/Z_r) [no idealidad del vapor]
w (trabajo de compresion) queda como un solo termino (depende de la razon de presiones y del vapor); su reparto se hace en D1b,
que si necesita correr el modelo. La densidad del liquido no aparece en este ciclo (sin bomba, valvula isentalpica).
Error contrafactual: el error del COP (o VCC) que quedaria si ese termino fuera exacto = |exp(L_total - L_termino) - 1|.
Modelo = ENSAMBLE (promedio de q, w, rhoV, dhvap y Psat de las 3 semillas, fluidos con las 3 semillas); tambien cada semilla y SPT + Tb.
Mediana por grupo de 14 caracteres del InChIKey y luego entre grupos (como en el caso V1). Tambien compara la Cp de gas ideal que usan
modelo y SPT (thermoml_support.pkl) con la de la referencia (CoolProp). Salidas diag_d1_*.csv y diag_d1_salida.txt (por pantalla)."""
import numpy as np, pandas as pd, pickle, warnings; warnings.filterwarnings('ignore')
import CoolProp.CoolProp as CP
from orc_termo import GasIdeal
R = 8.314462618; SEM = [50, 51, 52]
FL = pd.read_csv('refrig_fluidos.csv'); G14 = dict(zip(FL['fluido'], FL['inchikey'].str[:14]))
M = {f: CP.PropsSI('M', f) for f in FL['fluido']}
def cargar(s):
    c = pd.read_csv(f'refrig_ciclo_{s}.csv'); c = c[c['ok'].astype(bool)].copy()
    c['q'] = c['q_kJ_kg']; c['w'] = c['q'] / c['COP']; c['rhoV'] = c['VCC_kJ_m3'] / c['q']          # kJ/kg, kJ/kg, kg/m3
    p = pd.read_csv(f'refrig_props_{s}.csv'); p = p[p['T_K'] < 300].pivot_table(index=['fluido', 'T_K'], columns='prop', values='valor').reset_index()
    p['T_evap_C'] = np.round(p['T_K'] - 273.15, 2)
    c = c.merge(p[['fluido', 'T_evap_C', 'psat', 'dhvap']], on=['fluido', 'T_evap_C'], how='left')
    c['dhvap'] = c['dhvap'] / c['fluido'].map(M) / 1000; c['psat'] = c['psat'] / 1000   # kJ/kg, kPa
    return c[['fluido', 'T_evap_C', 'q', 'w', 'rhoV', 'psat', 'dhvap', 'COP', 'VCC_kJ_m3']].set_index(['fluido', 'T_evap_C'])
ref = cargar('ref'); spt = cargar('spt'); mods = [cargar(f'mod_f{F}') for F in SEM]
j = ref.index
for m in mods: j = j.intersection(m.index.dropna())
ens = sum(m.loc[j] for m in mods) / len(mods)
def descomp(m, r):
    m, r = m.loc[m.index.intersection(r.index)], r.loc[m.index.intersection(r.index)]
    d = pd.DataFrame(index=m.index)
    d['L_COP'] = np.log((m['q'] / m['w']) / (r['q'] / r['w'])); d['L_q'] = np.log(m['q'] / r['q']); d['L_w'] = np.log(m['w'] / r['w'])
    dhL_m = m['dhvap'] - m['q']; q_a = r['dhvap'] - dhL_m
    d['L_dhvap'] = np.log(m['q'] / q_a); d['L_liq'] = np.log(q_a / r['q'])
    d['L_rhoV'] = np.log(m['rhoV'] / r['rhoV']); d['L_VCC'] = d['L_rhoV'] + d['L_q']
    d['L_psat'] = np.log(m['psat'] / r['psat']); d['L_Z'] = d['L_psat'] - d['L_rhoV']
    d['e_dhvap_pct'] = (m['dhvap'] / r['dhvap'] - 1) * 100; d['e_psat_pct'] = (m['psat'] / r['psat'] - 1) * 100
    d['e_w_pct'] = (m['w'] / r['w'] - 1) * 100; d['e_q_pct'] = (m['q'] / r['q'] - 1) * 100
    return d.reset_index()
def mol(d, col):
    d = d.copy(); d['g'] = d['fluido'].map(G14); return d.groupby('g')[col].median()
TERM_COP = {'calor q (todo)': 'L_q', '  entalpía de vaporización': 'L_dhvap', '  entalpía del líquido': 'L_liq', 'trabajo de compresión w': 'L_w'}
TERM_VCC = {'densidad del vapor (todo)': 'L_rhoV', '  presión de vapor': 'L_psat', '  no idealidad del vapor (Z)': 'L_Z', 'calor q (todo)': 'L_q',
            '  entalpía de vaporización': 'L_dhvap', '  entalpía del líquido': 'L_liq'}
filas = []; print("D1. Atribución del error del ciclo de refrigeración V1 (mediana entre grupos de fluidos)\n")
for nom, m in [('modelo ensamble', ens)] + [(f'modelo semilla {i}', x) for i, x in enumerate(mods)] + [('SPT + Tb', spt)]:
    d = descomp(m, ref); d.to_csv(f"diag_d1_{nom.replace(' ', '_').replace('+', 'mas')}.csv", index=False)
    for Te in (-10.0, 5.0):
        dt = d[d['T_evap_C'] == Te]; n = dt['fluido'].map(G14).nunique()
        for tot, terms in (('COP', TERM_COP), ('VCC', TERM_VCC)):
            base = mol(dt.assign(x=(np.exp(dt[f'L_{tot}']) - 1).abs() * 100), 'x').median()
            filas.append(dict(ecuacion=nom, T_evap_C=Te, salida=tot, termino='error total', grupos=n, error_pct=base, sesgo_mediano_pct=np.nan, explica_pct=np.nan))
            for tn, c in terms.items():
                sg = -1 if (tot == 'COP' and c == 'L_w') else 1
                rest = mol(dt.assign(x=(np.exp(dt[f'L_{tot}'] - sg * dt[c]) - 1).abs() * 100), 'x').median()
                sesgo = mol(dt.assign(x=(np.exp(dt[c]) - 1) * 100), 'x').median()
                filas.append(dict(ecuacion=nom, T_evap_C=Te, salida=tot, termino=tn.strip(), grupos=n, error_pct=rest, sesgo_mediano_pct=sesgo,
                                  explica_pct=100 * (base - rest) / base if base > 0 else np.nan))
T = pd.DataFrame(filas); T.to_csv('diag_d1_resumen.csv', index=False)
for nom in ['modelo ensamble', 'SPT + Tb']:
    for tot in ('COP', 'VCC'):
        print(f"--- {nom}, {tot}. error_pct = error mediano si ese término fuera exacto; sesgo = mediana de (modelo/ref - 1) del término")
        t = T[(T['ecuacion'] == nom) & (T['salida'] == tot)].pivot_table(index='termino', columns='T_evap_C', values=['error_pct', 'sesgo_mediano_pct'], sort=False)
        print(t.round(2).to_string(), '\n')
print("--- por semilla (error total y error si la entalpía de vaporización fuera exacta / si la presión de vapor fuera exacta)")
print(T[(T['ecuacion'].str.startswith('modelo')) & (T['termino'].isin(['error total', 'entalpía de vaporización', 'presión de vapor', 'trabajo de compresión w']))]
      .pivot_table(index=['salida', 'termino'], columns=['ecuacion', 'T_evap_C'], values='error_pct').round(2).to_string())
# Cp de gas ideal: la de la tuberia (modelo y SPT) frente a la de la referencia
sup = pickle.load(open('thermoml_support.pkl', 'rb')); rows = []
for _, fl in FL.iterrows():
    try:
        gi = GasIdeal(sup[fl['inchikey']]); AS = CP.AbstractState('HEOS', fl['fluido'])
        for Tk in (263.15, 278.15, 313.15, 353.15):
            AS.update(CP.DmolarT_INPUTS, 1e-3, Tk); rows.append(dict(fluido=fl['fluido'], T_K=Tk, cp0_tuberia=float(gi.cp0(Tk)), cp0_ref=AS.cp0molar()))
    except Exception as ex: print('  cp0 sin calcular', fl['fluido'], ex)
C0 = pd.DataFrame(rows); C0['e_pct'] = (C0['cp0_tuberia'] / C0['cp0_ref'] - 1) * 100; C0.to_csv('diag_d1_cp0.csv', index=False)
print("\n--- Cp de gas ideal de la tubería frente a la de la referencia, error relativo (%) por temperatura (mediana, |mediana|, máximo |error|)")
print(C0.groupby('T_K')['e_pct'].agg(mediana='median', abs_mediana=lambda x: x.abs().median(), max_abs=lambda x: x.abs().max(), n='size').round(2).to_string())
print(C0.assign(a=C0['e_pct'].abs()).sort_values('a', ascending=False).drop_duplicates('fluido').head(6)[['fluido', 'T_K', 'e_pct']].round(2).to_string(index=False))
# ---------------- D1b. De donde sale el error de dhvap y de w (Clausius-Clapeyron y gas ideal; aproximaciones declaradas)
# dhvap = R * dZ * dlnP/d(-1/T)  (exacta en la saturacion). Pendiente por diferencia finita entre -10 y 5 C (misma formula para modelo y
# referencia), dZ = Z_V - Z_L a la T media (promedio de los dos extremos). ln(dhvap_m/dhvap_r) ~ ln(pendiente_m/pendiente_r) + ln(dZ_m/dZ_r).
# w: gas ideal con Cp0 de la referencia a Te, w_s ~ cp0 T1 ((Pc/Pe)^(R/cp0) - 1): la parte de w que explica la razon de presiones del modelo.
def sat_tab(s):
    p = pd.read_csv(f'refrig_props_{s}.csv').pivot_table(index=['fluido', 'T_K'], columns='prop', values='valor').reset_index()
    p['Z_V'] = p['psat'] / (p['rhoV'] * R * p['T_K']); p['Z_L'] = p['psat'] / (p['rhoL'] * R * p['T_K']); return p.set_index(['fluido', 'T_K'])
def cc(s):
    p = sat_tab(s); out = []
    for f in p.index.get_level_values(0).unique():
        try: a, b, c = p.loc[(f, 263.15)], p.loc[(f, 278.15)], p.loc[(f, 313.15)]
        except KeyError: continue
        sl = np.log(b['psat'] / a['psat']) / (1 / 263.15 - 1 / 278.15); dz = 0.5 * ((a['Z_V'] - a['Z_L']) + (b['Z_V'] - b['Z_L']))
        out.append(dict(fluido=f, pend=sl, dZ=dz, dh=0.5 * (a['dhvap'] + b['dhvap']), Pe=a['psat'], Pe5=b['psat'], Pc=c['psat']))
    return pd.DataFrame(out).set_index('fluido')
cr = cc('ref'); cms = [cc(f'mod_f{F}') for F in SEM]; idx = cr.index
for x in cms: idx = idx.intersection(x.dropna().index)
cm = sum(x.loc[idx] for x in cms) / len(cms); cs = cc('spt')
AS0 = {f: CP.AbstractState('HEOS', f) for f in idx}
def cp0r(f, T): AS0[f].update(CP.DmolarT_INPUTS, 1e-3, T); return AS0[f].cp0molar()
filas = []
for nom, m in (('modelo ensamble', cm), ('SPT + Tb', cs.loc[cs.index.intersection(idx)])):
    r = cr.loc[m.index]
    d = pd.DataFrame(dict(L_dh=np.log(m['dh'] / r['dh']), L_pend=np.log(m['pend'] / r['pend']), L_dZ=np.log(m['dZ'] / r['dZ']),
                          L_Pc=np.log(m['Pc'] / r['Pc']), L_Pe=np.log(m['Pe'] / r['Pe'])), index=m.index)
    for Te, col in ((263.15, 'Pe'), (278.15, 'Pe5')):
        k = np.array([R / cp0r(f, Te) for f in m.index]); ws = lambda P1, P2: (P2 / P1) ** k - 1
        d[f'L_wP_{Te}'] = np.log(ws(m[col], m['Pc']) / ws(r[col], r['Pc']))
    d['g'] = d.index.map(G14); g = d.groupby('g').median()
    pct = lambda c: float(((np.exp(g[c]) - 1) * 100).median())
    filas.append(dict(ecuacion=nom, grupos=len(g), dhvap_sesgo=pct('L_dh'), pendiente_psat_sesgo=pct('L_pend'), dZ_sesgo=pct('L_dZ'),
                      Psat_m10_sesgo=pct('L_Pe'), Psat_40_sesgo=pct('L_Pc'), w_por_razon_P_m10=pct('L_wP_263.15'), w_por_razon_P_5=pct('L_wP_278.15'),
                      dhvap_abs=float(((np.exp(g['L_dh']) - 1).abs() * 100).median()), pendiente_abs=float(((np.exp(g['L_pend']) - 1).abs() * 100).median()),
                      dZ_abs=float(((np.exp(g['L_dZ']) - 1).abs() * 100).median())))
    d.to_csv(f"diag_d1b_{nom.replace(' ', '_').replace('+', 'mas')}.csv")
B = pd.DataFrame(filas); B.to_csv('diag_d1b_resumen.csv', index=False)
print("\n--- D1b. Sesgo mediano entre grupos, (modelo/ref - 1) en %. dhvap ~ pendiente de ln Psat frente a -1/T por dZ (Clausius-Clapeyron),")
print("    promedio de -10 y 5 C; w_por_razon_P = cambio del trabajo isentrópico de gas ideal solo por la razón de presiones de cada ecuación")
print(B.round(2).T.to_string())
