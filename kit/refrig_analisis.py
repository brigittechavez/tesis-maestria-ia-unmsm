"""REFRIGERACION: nuestro modelo + Tb (ensamble de 3 semillas) y SPT-PC-SAFT + Tb frente a la referencia de CoolProp, con la estadistica
de PREREGISTRO_REFRIGERACION.md. Lee refrig_ciclo_*.csv y refrig_props_*.csv. Uso: python refrig_analisis.py [F1 F2 F3] (por defecto 50 51 52).
Salidas: refrig_comparacion.csv, refrig_resumen.csv (7 pruebas), refrig_orden.csv (mejor fluido), refrig_props_resumen.csv (secundarias)."""
import sys, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from scipy.stats import wilcoxon, kendalltau
SEM = [int(x) for x in sys.argv[1:]] or [50, 51, 52]; SUF = '_prueba' if len(SEM) and SEM[0] < 20 else ''
FL = pd.read_csv('refrig_fluidos.csv'); G14 = dict(zip(FL['fluido'], FL['inchikey'].str[:14]))
PIDE = ['R134a', 'R1234yf', 'R1234ze(E)', 'R32', 'n-Propane', 'IsoButane', 'R152A']
def holm(p):
    p = np.asarray(p, float); o = [i for i in np.argsort(p) if np.isfinite(p[i])]; m = len(o); adj = np.full(len(p), np.nan); run = 0.0
    for r, i in enumerate(o): run = max(run, min(1.0, (m - r) * p[i])); adj[i] = run
    return adj
def stats(a, b):
    d = np.asarray(a) - np.asarray(b); n = len(d)
    if n < 10: return dict(n=n, p=np.nan, biserial=np.nan, dif=np.median(d) if n else np.nan, ic_lo=np.nan, ic_hi=np.nan)
    p = wilcoxon(a, b).pvalue if np.any(d != 0) else 1.0
    rk = pd.Series(np.abs(d)).rank().values; rb = 2 * rk[d > 0].sum() / rk.sum() - 1
    rng = np.random.default_rng(0); bs = [np.median(d[rng.integers(0, n, n)]) for _ in range(2000)]
    return dict(n=n, p=p, biserial=rb, dif=np.median(d), ic_lo=np.percentile(bs, 2.5), ic_hi=np.percentile(bs, 97.5))
def lect(r):
    if r['n'] < 10: return 'descriptivo (n<10)'
    if r['p_holm'] < 0.05 and r['mismo_signo']: return 'gana' if r['dif'] < 0 else 'pierde'
    return 'empate'
V = ['COP', 'VCC_kJ_m3', 'P_evap_kPa', 'P_cond_kPa', 'T_desc_C']
K = ['fluido', 'T_evap_C']
def cic(f, s):
    d = pd.read_csv(f); d.loc[~d['ok'].astype(bool), [v for v in V if v in d]] = np.nan
    return d[K + V].rename(columns={v: f'{v}_{s}' for v in V})
C = cic(f'refrig_ciclo_ref.csv', 'ref').merge(cic('refrig_ciclo_spt.csv', 'spt'), on=K)
mc = [f'm{i}' for i in range(len(SEM))]
for i, F in enumerate(SEM): C = C.merge(cic(f'refrig_ciclo_mod_f{F}{SUF}.csv', f'm{i}'), on=K)
for v in V: C[f'{v}_ens'] = C[[f'{v}_{m}' for m in mc]].mean(axis=1, skipna=False)
for s in ['ens', 'spt'] + mc:
    for v in ('COP', 'VCC_kJ_m3', 'P_evap_kPa', 'P_cond_kPa'): C[f'e_{v}_{s}'] = (C[f'{v}_{s}'] - C[f'{v}_ref']).abs() / C[f'{v}_ref'] * 100
    C[f'e_T_desc_C_{s}'] = (C[f'T_desc_C_{s}'] - C['T_desc_C_ref']).abs()
C['g14'] = C['fluido'].map(G14); C.to_csv('refrig_comparacion.csv', index=False)
NOM = {'COP': 'COP (%)', 'VCC_kJ_m3': 'Capacidad volumétrica (%)', 'P_evap_kPa': 'Presión de evaporación (%)', 'P_cond_kPa': 'Presión de condensación (%)'}
out = []
for v in NOM:
    for Te in ([40.0] if v == 'P_cond_kPa' else [-10.0, 5.0]):
        c = C if v != 'P_cond_kPa' else C[C['T_evap_C'] == -10.0]     # la presion de condensacion no depende de T_evap
        c = c[c['T_evap_C'] == Te] if v != 'P_cond_kPa' else c
        cov = {s: c[f'{v}_{s}'].notna().sum() for s in ['ref', 'ens', 'spt']}
        w = c.dropna(subset=[f'e_{v}_ens', f'e_{v}_spt']); g = w.groupby('g14').median(numeric_only=True)
        st = stats(g[f'e_{v}_ens'].values, g[f'e_{v}_spt'].values)
        sem = [g[f'e_{v}_{m}'].median() - g[f'e_{v}_spt'].median() for m in mc]
        out.append(dict(metrica=NOM[v], T_evap_C=Te if v != 'P_cond_kPa' else np.nan, fluidos=len(w), grupos=len(g), modelo_ens=w[f'e_{v}_ens'].median(), spt=w[f'e_{v}_spt'].median(),
                        modelo_ens_grupos=g[f'e_{v}_ens'].median(), spt_grupos=g[f'e_{v}_spt'].median(), gana_pct=100 * (g[f'e_{v}_ens'] < g[f'e_{v}_spt']).mean(),
                        por_semilla=';'.join(f"{g[f'e_{v}_{m}'].median():.2f}" for m in mc), dif_sem=';'.join(f'{x:+.2f}' for x in sem),
                        mismo_signo=all(x > 0 for x in sem) or all(x < 0 for x in sem), cob_ref=cov['ref'], cob_modelo=cov['ens'], cob_spt=cov['spt'], **st))
R = pd.DataFrame(out); R['p_holm'] = holm(R['p'].values); R['lectura'] = R.apply(lect, axis=1); R.to_csv('refrig_resumen.csv', index=False)
# ---- mejor fluido y orden
rk = []
for Te in (-10.0, 5.0):
    for v in ('COP', 'VCC_kJ_m3'):
        for conj, sel in (('todos', None), ('7 pedidos', PIDE)):
            c = C[C['T_evap_C'] == Te]; c = c if sel is None else c[c['fluido'].isin(sel)]
            c = c.dropna(subset=[f'{v}_ref', f'{v}_ens', f'{v}_spt']); top = set(c.nlargest(3, f'{v}_ref')['fluido'])
            r = dict(T_evap_C=Te, metrica=v, conjunto=conj, fluidos=len(c), mejor_ref=c.loc[c[f'{v}_ref'].idxmax(), 'fluido'], top3_ref=', '.join(c.nlargest(3, f'{v}_ref')['fluido']))
            for s in ['ens', 'spt'] + mc:
                cc = c.dropna(subset=[f'{v}_{s}'])
                r[f'mejor_{s}'] = cc.loc[cc[f'{v}_{s}'].idxmax(), 'fluido']; r[f'acierta_{s}'] = r[f'mejor_{s}'] == r['mejor_ref']
                r[f'tau_{s}'] = kendalltau(cc[f'{v}_ref'], cc[f'{v}_{s}']).statistic; r[f'top3_{s}'] = len(top & set(cc.nlargest(3, f'{v}_{s}')['fluido']))
            rk.append(r)
RK = pd.DataFrame(rk); RK.to_csv('refrig_orden.csv', index=False)
# ---- secundarias: propiedades de saturacion y temperatura de descarga (descriptivas)
KP = ['fluido', 'prop', 'T_K']
P = pd.read_csv('refrig_props_ref.csv').rename(columns={'valor': 'ref'}).merge(pd.read_csv('refrig_props_spt.csv').rename(columns={'valor': 'spt'}), on=KP)
for i, F in enumerate(SEM): P = P.merge(pd.read_csv(f'refrig_props_mod_f{F}{SUF}.csv').rename(columns={'valor': f'm{i}'}), on=KP)
P['ens'] = P[mc].mean(axis=1, skipna=False)
sec = []
for (p, T), d in P.groupby(['prop', 'T_K']):
    w = d.dropna(subset=['ref', 'ens', 'spt'])
    sec.append(dict(prop=p, T_C=round(T - 273.15, 2), fluidos=len(w), modelo_ens=((w['ens'] - w['ref']).abs() / w['ref'].abs() * 100).median(),
                    spt=((w['spt'] - w['ref']).abs() / w['ref'].abs() * 100).median(), cob_modelo=d['ens'].notna().sum(), cob_spt=d['spt'].notna().sum()))
for Te in (-10.0, 5.0):
    w = C[C['T_evap_C'] == Te].dropna(subset=['e_T_desc_C_ens', 'e_T_desc_C_spt'])
    sec.append(dict(prop='T_desc (K)', T_C=Te, fluidos=len(w), modelo_ens=w['e_T_desc_C_ens'].median(), spt=w['e_T_desc_C_spt'].median()))
S = pd.DataFrame(sec); S.to_csv('refrig_props_resumen.csv', index=False)
pd.set_option('display.width', 250)
print(R[['metrica', 'T_evap_C', 'fluidos', 'grupos', 'modelo_ens', 'spt', 'gana_pct', 'dif', 'ic_lo', 'ic_hi', 'p_holm', 'biserial', 'por_semilla', 'dif_sem', 'cob_ref', 'cob_modelo', 'cob_spt', 'lectura']].round(3).to_string(index=False))
print(RK.to_string(index=False)); print(S.round(2).to_string(index=False))
