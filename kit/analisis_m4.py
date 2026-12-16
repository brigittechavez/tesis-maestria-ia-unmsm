"""M4 (DSRM iteracion 2, opcion B): analisis de VALIDACION. Control (folds 90, 91, 92) frente a M4 (folds 93, 94, 95), mismas exclusiones
(m4_fluidos.csv, m4_cp_excl.txt), mismo codigo (modeB_decomp_m4.py; el control con WGAS=0 WVAP=0), semillas 0, 1, 2 pareadas.
Modelo = ENSAMBLE de 3 semillas (promedio de predicciones); tambien cada semilla. Regla de aceptacion fijada en PREREGISTRO_M4.md.
A. 127 moleculas halogenadas de ThermoML (validacion_halogenados.csv), modo +Tb, mismas metricas que analisis_m12.py (sus funciones,
   sin cambios): presion de vapor (total y por Tr), entalpia de vaporizacion frente a CRC, densidad, Cp y velocidad del sonido (medidos).
B. 11 fluidos de validacion de CoolProp (m4val_props_*): por fluido, mediana sobre Tr = 0,6, 0,7, 0,8 del error relativo absoluto frente
   a CoolProp de psat, rhoL, rhoV, ZV, dhvap, cpL, cpV, wL, wV; y B(T) a Tr 0,6 a 1,0 (descriptivo).
Cola de errores (pedido 04/12): mediana, percentil 90, maximo, % > 5 % y > 10 % por metrica, y los peores fluidos de B.
Salidas m4_validacion.csv, m4_decision.txt, m4_validacion_salida.txt"""
import os, sys, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from scipy.stats import wilcoxon
_a = open('analisis_m12.py', encoding='utf-8').read(); exec(_a.split('CAND = [')[0] + 'CAND = []\n' + 'def mol' + _a.split('def mol', 1)[1].split('R, MET = {}, {}')[0])
CTRL, M4F = [90, 91, 92], [93, 94, 95]
_PR = os.environ.get('M4_PRUEBA')   # solo para probar el codigo con la corrida corta de prueba (fold 99): resultados sin valor
if _PR: CTRL = M4F = [int(_PR)] * 3
_SUF = '_prueba' if _PR else ''
def stats(e): e = pd.Series(e).dropna(); return dict(n=len(e), mediana=e.median(), p90=e.quantile(0.9), maximo=e.max(), mas5=100 * (e > 5).mean(), mas10=100 * (e > 10).mean())
MET = {}
for nom, folds in (('Control', CTRL), ('M4', M4F)):
    c = cargar(folds, 'tb')
    if c is None: sys.exit(f'faltan salidas m12_tb_* de {nom}')
    P, D = c; ns = P['semilla'].nunique(); assert ns == 3
    en = P.groupby(KEY + ['Tr0'], dropna=False).agg(pred=('pred', 'mean'), n=('semilla', 'nunique')).reset_index(); en = en[en['n'] == ns]
    de = D.groupby(['inchikey', 'punto', 'T_K']).agg(dh=('dhvap_pred', 'mean'), n=('semilla', 'nunique')).reset_index(); de = de[de['n'] == ns]
    MET[nom] = {'ens': {f'127 {k}': v for k, v in metricas(en, de).items()}}
    for s in range(3): MET[nom][s] = {f'127 {k}': v for k, v in metricas(P[P['semilla'] == s], D[D['semilla'] == s].rename(columns={'dhvap_pred': 'dh'})).items()}
# B. CoolProp
ref = pd.read_csv('m4val_props_ref.csv'); K = ['fluido', 'Tr', 'prop']
def err_cp(tab):
    x = tab.merge(ref[K + ['valor']].rename(columns={'valor': 'ref'}), on=K); x['e'] = (x['valor'] / x['ref'] - 1).abs() * 100
    return {f'CoolProp {p}': g.groupby('fluido')['e'].median() for p, g in x.groupby('prop')}
for nom, folds in (('Control', CTRL), ('M4', M4F)):
    T = [pd.read_csv(f'm4val_props_mod_f{F}.csv').assign(semilla=s) for s, F in enumerate(folds)]
    A = pd.concat(T); en = A.groupby(K).agg(valor=('valor', 'mean'), n=('valor', 'count')).reset_index(); en = en[en['n'] == 3]
    MET[nom]['ens'].update(err_cp(en))
    for s in range(3): MET[nom][s].update(err_cp(T[s]))
mets = list(MET['Control']['ens'].keys()); filas = []
for m in mets:
    a, b = MET['M4']['ens'][m], MET['Control']['ens'][m]; j = a.index.intersection(b.index)
    sg = ''.join('+' if MET['M4'][s][m].median() - MET['Control'][s][m].median() > 0 else '-' for s in range(3))
    r = dict(metrica=m, moleculas=len(j), control=b[j].median(), m4=a[j].median(), dif_mediana=np.median(a[j] - b[j]) if len(j) else np.nan,
             p=wilcoxon(a[j], b[j]).pvalue if len(j) >= 10 and (a[j] != b[j]).any() else np.nan, signos_semillas=sg,
             control_sem=';'.join(f"{MET['Control'][s][m].median():.2f}" for s in range(3)), m4_sem=';'.join(f"{MET['M4'][s][m].median():.2f}" for s in range(3)))
    for nom, x in (('control', b[j]), ('m4', a[j])):
        for k, v in stats(x).items():
            if k != 'n': r[f'{nom}_{k}'] = v
    filas.append(r)
T = pd.DataFrame(filas); T.to_csv(f'm4_validacion{_SUF}.csv', index=False)
pd.set_option('display.width', 250)
salida = ["VALIDACION M4 (opcion B). control/m4 = ensamble; dif y p de M4 frente al control (por molecula o fluido); signos = M4 menos control por semilla",
          T[['metrica', 'moleculas', 'control', 'm4', 'dif_mediana', 'p', 'signos_semillas', 'control_sem', 'm4_sem']].round(3).to_string(index=False), '',
          'COLA DE ERRORES (control / M4)', T[['metrica', 'control_p90', 'm4_p90', 'control_maximo', 'm4_maximo', 'control_mas5', 'm4_mas5', 'control_mas10', 'm4_mas10']].round(2).to_string(index=False), '']
for m in ('CoolProp rhoV', 'CoolProp dhvap', 'CoolProp B'):
    if m in MET['M4']['ens']:
        x = pd.DataFrame(dict(control=MET['Control']['ens'][m], m4=MET['M4']['ens'][m])).sort_values('m4', ascending=False)
        salida += [f'{m}: error por fluido (%), de peor a mejor con M4', x.round(2).to_string(), '']
# REGLA (PREREGISTRO_M4.md, seccion "Regla de aceptacion")
def fila(m): return T[T['metrica'] == m].iloc[0]
def empeora(m):
    r = fila(m); return (r['m4'] > r['control']) and (r['signos_semillas'] == '+++') and (r['p'] < 0.05 if np.isfinite(r['p']) else True)
def no_peor(m):
    r = fila(m); return not ((r['m4'] > r['control']) and (r['signos_semillas'] == '+++'))
lin = []
G = ['127 cp', '127 w', 'CoolProp cpL', 'CoolProp wL', 'CoolProp cpV', 'CoolProp wV']
gpeor = [m for m in G if empeora(m)]
lin.append('1. Guardas (Cp y velocidad del sonido): ' + ('empeora ' + ', '.join(gpeor) if gpeor else 'ninguna empeora'))
r = fila('CoolProp rhoV'); prim = (r['m4'] < r['control']) and (r['signos_semillas'] == '---')
lin.append(f"2. Principal, densidad del vapor saturado (CoolProp): control {r['control']:.2f} %, M4 {r['m4']:.2f} %, signos {r['signos_semillas']}, p {r['p']:.3f} -> " + ('mejora' if prim else 'no mejora'))
S = ['CoolProp dhvap', 'CoolProp psat', '127 psat', '127 dhvap CRC', '127 rho', 'CoolProp rhoL']
speor = [m for m in S if not no_peor(m)]
lin.append('3. Sin empeorar (mayor en el ensamble y +++): ' + ('empeora ' + ', '.join(speor) if speor else 'ninguna empeora'))
pasa = (not gpeor) and prim and (not speor)
lin.append('DECISION: ' + ('M4 PASA la regla' if pasa else 'M4 NO PASA la regla; se mantiene la configuracion sin M4'))
open(f'm4_decision{_SUF}.txt', 'w', encoding='utf-8').write('\n'.join(lin) + '\n')
salida += ['REGLA DE ACEPTACION (PREREGISTRO_M4.md)'] + lin
open(f'm4_validacion_salida{_SUF}.txt', 'w', encoding='utf-8').write('\n'.join(salida) + '\n'); print('\n'.join(salida))
