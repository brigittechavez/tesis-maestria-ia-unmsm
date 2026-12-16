"""Fase R segun PREREGISTRO_R.md (hash en BITACORA V4). Uso: python robustez.py
Prueba: familias_v2_molecula.csv (regla de raiz original) y familias_v2_molecula_raiz.csv (raiz corregida), salidas de analisis_familias.py
(8 familias de la Fase 6 y terpenos, sin fluidos CoolProp, ensamble de 3 semillas, +Tb; por molecula de 14 caracteres: error del ensamble,
error de SPT + Tb y dispersion = mediana por compuesto de la DE relativa entre semillas de cada medicion).
Validacion (solo para el umbral): etapa 5 reentrenada por esqueleto, fold 0, semillas 0, 1 y 2 (carpetas 60, 65 y 66), +Tb, mismas
definiciones y tambien sin fluidos CoolProp (igual que la prueba). Regla original en e5g_regla_vieja/, corregida en la carpeta principal.
1. Tabla familia x propiedad (de familias_v2*.csv). 2. Spearman dispersion-error por propiedad. 3. Umbral = percentil 90 de la dispersion
por molecula en la validacion; aceptado si dispersion <= umbral. % rechazado, mediana del error del ensamble en aceptados y rechazados con
IC 95 % bootstrap (B = 2000, remuestreo de moleculas, semilla 0), y estado de citral y carvona (densidad). Ademas, cola (percentil 90).
Salidas robustez.csv, robustez_umbral.csv, robustez_salida.txt"""
import os, numpy as np, pandas as pd, CoolProp.CoolProp as CP
from scipy.stats import spearmanr
SKIP = {'Helium', 'Hydrogen', 'ParaHydrogen', 'OrthoHydrogen', 'Deuterium', 'ParaDeuterium', 'OrthoDeuterium', 'Neon', 'Air'}
CP14 = {CP.get_fluid_param_string(f, 'INCHIKEY')[:14] for f in CP.FluidsList() if f not in SKIP}
KEY = ['inchikey', 'p', 'fase', 'T_K', 'P_kPa', 'value', 'doi']; PROPS = ('psat', 'rho', 'cp', 'w')
ESPECIALES = {'WTEVQBCEXWBHNA': 'citral', 'ULDHMXUKGWMISQ': 'carvona (l y d agrupadas)'}
def por_molecula(g, col): c = g.groupby('inchikey')[col].median(); return c.groupby(c.index.str[:14]).median()
def boot_med(x, B=2000, seed=0):
    x = np.asarray(x); rng = np.random.default_rng(seed)
    if len(x) < 2: return np.nan, np.nan
    b = [np.median(x[rng.integers(0, len(x), len(x))]) for _ in range(B)]; return np.percentile(b, 2.5), np.percentile(b, 97.5)
def disp_validacion(carpeta):
    ds = []
    for s, F in enumerate((60, 65, 66)):
        for t in ('psat', 'rcw'):
            d = pd.read_csv(os.path.join(carpeta, f'calib_tb_{t}_f{F}.csv.gz'), low_memory=False); d['semilla'] = s; ds.append(d)
    d = pd.concat(ds, ignore_index=True); d['doi'] = d['doi'].fillna('-'); d = d[~d['inchikey'].str[:14].isin(CP14)].dropna(subset=['pred'])
    sp = d.groupby(KEY, dropna=False)['pred'].agg(['mean', 'std', 'count']).reset_index(); sp = sp[sp['count'] == 3]
    sp['disp'] = 100 * sp['std'] / sp['mean'].abs()
    return {p: por_molecula(sp[sp['p'] == p], 'disp') for p in PROPS}
SAL, FILAS, UMB = [], [], []
for regla, suf, carpeta in (('original', '', 'e5g_regla_vieja'), ('corregida', '_raiz', '.')):
    V = disp_validacion(carpeta); M = pd.read_csv(f'familias_v2_molecula{suf}.csv'); T = pd.read_csv(f'familias_v2{suf}.csv'); T = T[T['conjunto'] == 'sin CoolProp']
    SAL.append(f'===== Regla de raiz {regla} =====')
    SAL.append('1. Tabla familia x propiedad (ensamble, media de semillas, SPT + Tb, lectura de la Fase 6)')
    SAL.append(T[['familia', 'propiedad', 'moleculas', 'modelo_ensamble', 'modelo_media_sem', 'spt_tb', 'lectura']].round(2).to_string(index=False))
    SAL.append('2. Spearman entre dispersion y error del ensamble (todas las familias y terpenos, una fila por molecula y familia)')
    for p in PROPS:
        g = M[(M['propiedad'] == p)].dropna(subset=['disp', 'e_ens']); r, pv = spearmanr(g['disp'], g['e_ens'])
        SAL.append(f'  {p:5s} n = {len(g):4d}  rho = {r:+.3f}  p = {pv:.2g}'); FILAS.append(dict(regla=regla, analisis='spearman', propiedad=p, n=len(g), rho=r, p=pv))
    SAL.append('3. Dominio de aplicabilidad (umbral = percentil 90 de la dispersion en la validacion)')
    for p in PROPS:
        u = V[p].quantile(0.9); UMB.append(dict(regla=regla, propiedad=p, moleculas_validacion=len(V[p]), umbral_pct=u))
        g = M[(M['propiedad'] == p)].dropna(subset=['disp', 'e_ens']); ac = g[g['disp'] <= u]; re = g[g['disp'] > u]
        la, ha = boot_med(ac['e_ens']); lr, hr = boot_med(re['e_ens'])
        esp = '; '.join(f"{ESPECIALES[k]} ({r_['familia']}) {'RECHAZADA' if r_['disp'] > u else 'aceptada'} (disp {r_['disp']:.2f} %, error {r_['e_ens']:.1f} %)"
                        for _, r_ in g[g['mol14'].isin(ESPECIALES)].iterrows() for k in [r_['mol14']])
        FILAS.append(dict(regla=regla, analisis='dominio', propiedad=p, n=len(g), umbral_pct=u, rechazadas_pct=100 * len(re) / len(g), n_aceptadas=len(ac), n_rechazadas=len(re),
                          error_aceptadas=ac['e_ens'].median(), ic_aceptadas=f'{la:.2f}; {ha:.2f}', error_rechazadas=re['e_ens'].median(), ic_rechazadas=f'{lr:.2f}; {hr:.2f}',
                          p90_aceptadas=ac['e_ens'].quantile(.9), p90_rechazadas=re['e_ens'].quantile(.9) if len(re) else np.nan, especiales=esp))
        SAL.append(f"  {p:5s} umbral {u:.2f} % (validacion {len(V[p])} moleculas) | rechazadas {len(re)} de {len(g)} ({100*len(re)/len(g):.1f} %) | error mediano aceptadas {ac['e_ens'].median():.2f} % [{la:.2f}; {ha:.2f}] p90 {ac['e_ens'].quantile(.9):.1f} | rechazadas {re['e_ens'].median():.2f} % [{lr:.2f}; {hr:.2f}]" + (f" p90 {re['e_ens'].quantile(.9):.1f}" if len(re) else '') + (f" | {esp}" if esp else ''))
pd.DataFrame(FILAS).to_csv('robustez.csv', index=False); pd.DataFrame(UMB).to_csv('robustez_umbral.csv', index=False)
t = '\n'.join(SAL); print(t); open('robustez_salida.txt', 'w', encoding='utf-8').write(t + '\n')
