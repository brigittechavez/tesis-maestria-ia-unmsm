"""DSRM iteracion 2: analisis de VALIDACION de las mejoras (halogenados sin fluidos de los casos ni de CoolProp, validacion_halogenados.csv).
Candidatos (los que tengan salidas): +Tb, M1, M2 con los modelos de la Fase 6 (folds 23, 24, 25) y, si existen, M3 (+Tb, M1, M2) con los
modelos reentrenados con WPSALTO=3 (folds 70, 71, 72). Modelo = ENSAMBLE de 3 semillas (promedio de predicciones); tambien cada semilla.
SPT-PC-SAFT con los mismos datos (spt_m12_f23.csv.gz; SPT es determinista y las filas son las mismas en todos los folds de halogenados).
Metricas. Presion de vapor (total y por rango de Tr, sin el punto de M2), entalpia de vaporizacion frente a CRC (a Tb y a 298 K) y a
Gharagheizi (298 K), densidad, Cp y velocidad del sonido. Mediana por compuesto, por molecula (14 caracteres) y entre moleculas.
Aplica la regla de seleccion escrita en BITACORA.md (V25) antes de ver los resultados. Salidas m12_validacion.csv y m12_decision.txt."""
import os, sys, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from scipy.stats import wilcoxon
VAL = set(pd.read_csv('validacion_halogenados.csv')['g'])
TAB = pd.read_csv('m12_tabulados_f23.csv').set_index('inchikey')
KEY = ['inchikey', 'p', 'fase', 'T_K', 'P_kPa', 'value', 'doi']
BINS = [0.0, 0.5, 0.6, 0.7, 0.8, 0.9]; LBL = ['<0,5', '0,5-0,6', '0,6-0,7', '0,7-0,8', '0,8-0,9']
CAND = [('+Tb', [23, 24, 25], 'tb'), ('M1', [23, 24, 25], 'm1'), ('M2', [23, 24, 25], 'm2'),
        ('M3 +Tb', [70, 71, 72], 'tb'), ('M3 M1', [70, 71, 72], 'm1'), ('M3 M2', [70, 71, 72], 'm2')]
def mol(d, c):
    x = d.groupby('inchikey')[c].median(); x = x[x.index.str[:14].isin(VAL)]; return x.groupby(x.index.str[:14]).median()
def ref_dh(r):
    t = TAB.loc[r['inchikey']] if r['inchikey'] in TAB.index else None
    if t is None: return pd.Series([np.nan, np.nan])
    crc = t['Hvap_Tb_crc'] if r['punto'] == 'Tb_crc' else t.get('Hvap298_crc', np.nan)
    gh = t.get('Hvap298_gh', np.nan) if r['punto'] == '298' else np.nan
    return pd.Series([crc, gh])
def cargar(folds, modo):
    if not all(os.path.exists(f'm12_{modo}_psat_f{F}.csv.gz') for F in folds): return None
    P, D = [], []
    for s, F in enumerate(folds):
        a = pd.read_csv(f'm12_{modo}_psat_f{F}.csv.gz', low_memory=False).assign(p='psat'); b = pd.read_csv(f'm12_{modo}_rcw_f{F}.csv.gz', low_memory=False)
        x = pd.concat([a, b], ignore_index=True); x['doi'] = x['doi'].fillna('-'); x['semilla'] = s; P.append(x)
        h = pd.read_csv(f'm12_{modo}_dhvap_f{F}.csv.gz'); h['semilla'] = s; D.append(h)
    return pd.concat(P, ignore_index=True), pd.concat(D, ignore_index=True)
def metricas(P, D, col='pred'):
    """errores por molecula (Series) por metrica, para una tabla de predicciones (ensamble o semilla)"""
    out = {}
    P = P.copy(); P['e'] = (P[col] / P['value'] - 1).abs() * 100
    ps = P[P['p'] == 'psat']; out['psat'] = mol(ps, 'e')
    ps = ps.assign(r=pd.cut(ps['Tr0'], BINS, labels=LBL, right=False))
    for lb in LBL: out[f'psat Tr {lb}'] = mol(ps[ps['r'] == lb], 'e')
    for p in ('rho', 'cp', 'w'): out[p] = mol(P[P['p'] == p], 'e')
    D = D.copy(); D[['crc', 'gh']] = D.apply(ref_dh, axis=1)
    out['dhvap CRC'] = mol(D.assign(e=(D['dh'] / D['crc'] - 1).abs() * 100).dropna(subset=['e']), 'e')
    out['dhvap Gharagheizi 298'] = mol(D.assign(e=(D['dh'] / D['gh'] - 1).abs() * 100).dropna(subset=['e']), 'e')
    return out
R, MET = {}, {}
for nom, folds, modo in CAND:
    c = cargar(folds, modo)
    if c is None: continue
    P, D = c; ns = P['semilla'].nunique()
    en = P.groupby(KEY + ['Tr0'], dropna=False).agg(pred=('pred', 'mean'), n=('semilla', 'nunique')).reset_index(); en = en[en['n'] == ns]
    de = D.groupby(['inchikey', 'punto', 'T_K']).agg(dh=('dhvap_pred', 'mean'), n=('semilla', 'nunique')).reset_index(); de = de[de['n'] == ns]
    MET[nom] = {'ens': metricas(en, de)}
    for s in range(ns):
        MET[nom][s] = metricas(P[P['semilla'] == s], D[D['semilla'] == s].rename(columns={'dhvap_pred': 'dh'}))
# SPT con los mismos datos
S = pd.read_csv('spt_m12_f23.csv.gz', low_memory=False); S['doi'] = S['doi'].fillna('-')
for modo, nom in (('tb', 'SPT +Tb'), ('m1', 'SPT M1'), ('m2', 'SPT M2')):
    x = S[S['modo'] == modo]; P = x[x['p'] != 'dhvap'].copy(); D = x[x['p'] == 'dhvap'].rename(columns={'dhvap_spt': 'dh'})
    MET[nom] = {'ens': metricas(P, D, col='v_spt')}
# tabla
mets = list(MET['+Tb']['ens'].keys()); filas = []
for nom, M in MET.items():
    for m in mets:
        a = M['ens'][m]; r = dict(candidato=nom, metrica=m, moleculas=len(a), error_ens=a.median() if len(a) else np.nan)
        for s in range(3):
            if s in M: r[f'sem{s}'] = M[s][m].median() if len(M[s][m]) else np.nan
        if nom != '+Tb' and not nom.startswith('SPT'):
            b = MET['+Tb']['ens'][m]; j = a.index.intersection(b.index)
            r['dif_vs_Tb'] = np.median(a[j] - b[j]) if len(j) else np.nan
            r['p_vs_Tb'] = wilcoxon(a[j], b[j]).pvalue if len(j) >= 10 and (a[j] != b[j]).any() else np.nan
            r['signos_semillas'] = ''.join('+' if (M[s][m].median() - MET['+Tb'][s][m].median()) > 0 else '-' for s in range(3) if s in M and s in MET['+Tb'])
        filas.append(r)
T = pd.DataFrame(filas); T.to_csv('m12_validacion.csv', index=False)
pd.set_option('display.width', 250)
print("VALIDACIÓN (halogenados sin fluidos de los casos ni de CoolProp). error_ens = ensamble; sem0..2 = cada semilla; dif y p frente a +Tb (ensamble)")
for m in mets:
    print(f"\n--- {m}"); print(T[T['metrica'] == m].drop(columns='metrica').round(3).to_string(index=False))
# regla de seleccion (V25)
lin = []
def peor(nom, m):
    r = T[(T['candidato'] == nom) & (T['metrica'] == m)].iloc[0]
    return (r['dif_vs_Tb'] > 0) and (r['p_vs_Tb'] < 0.05) and (r['signos_semillas'] == '+++')
ok = []
for nom in [n for n in MET if n != '+Tb' and not n.startswith('SPT')]:
    if peor(nom, 'cp') or peor(nom, 'w'): lin.append(f"{nom}: descartada, empeora Cp o velocidad del sonido"); continue
    r = T[(T['candidato'] == nom) & (T['metrica'] == 'dhvap CRC')].iloc[0]; q = T[(T['candidato'] == nom) & (T['metrica'] == 'psat')].iloc[0]
    baja = r['signos_semillas'] == '---' and r['error_ens'] < T[(T['candidato'] == '+Tb') & (T['metrica'] == 'dhvap CRC')]['error_ens'].iloc[0]
    psat_peor = q['signos_semillas'] == '+++'
    lin.append(f"{nom}: dhvap CRC {r['error_ens']:.2f}% (signos {r['signos_semillas']}), psat {q['error_ens']:.2f}% (signos {q['signos_semillas']}) -> " + ('cumple' if baja and not psat_peor else 'no cumple'))
    if baja and not psat_peor: ok.append((r['error_ens'], nom))
dec = min(ok)[1] if ok else '+Tb (ninguna mejora pasó la validación)'
lin.append(f"ELEGIDA: {dec}")
open('m12_decision.txt', 'w', encoding='utf-8').write('\n'.join(lin) + '\n'); print('\nREGLA DE SELECCIÓN (V25)'); print('\n'.join(lin))
