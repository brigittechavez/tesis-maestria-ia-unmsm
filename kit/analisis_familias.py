"""Fase 6: familias escondidas SIN fuga (exclusion por 14 caracteres en todas las fuentes), modo +Tb, 3 semillas, frente a SPT-PC-SAFT + Tb.
Lee spt_tb_{F}.csv.gz de las familias que ya terminaron (F = 20 + 3*i + semilla) y, para comparar, terpenos (9, 10, 11).
Metrica: error relativo absoluto por medicion; mediana por compuesto; estereoisomeros agrupados por los 14 primeros caracteres del
InChIKey (mediana de sus compuestos); mediana entre moleculas. Modelo = ENSAMBLE (promedio de las predicciones de las semillas) y, aparte,
media y DE entre semillas del error de cada semilla. Compuestos que son fluidos CoolProp (14 caracteres) se sacan (la red los vio).
Salidas: familias_v2.csv, familias_v2_molecula.csv (por molecula, para la Fase R) y tablas Markdown por pantalla.
REGLA (variable de entorno): 'vieja' (por defecto) = eleccion de raiz liquida original (salidas en fase6_regla_vieja/ o terpenos_antes_raiz/
si existen; si no, la carpeta principal, que todavia es la original); 'mayor' = con RAIZ_LIQ=mayor (carpeta principal, solo semillas ya
reevaluadas). Con REGLA=mayor las salidas llevan el sufijo _raiz."""
import os, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from scipy.stats import wilcoxon
import CoolProp.CoolProp as CP
FAMS = ['HC_alifaticos', 'halogenados', 'HC_aromaticos', 'nitrogenados', 'esteres', 'alcoholes', 'cetonas_aldehidos', 'eteres']
FOLDS = {f: [20 + 3 * i + s for s in range(3)] for i, f in enumerate(FAMS)}; FOLDS['terpenos'] = [9, 10, 11]
LAB = {'psat': 'Presión de vapor', 'rho': 'Densidad', 'cp': 'Cp', 'w': 'Velocidad del sonido'}
# etapa 6 de 03_resultados.md (modelo / SPT+Tb), 1 corrida, sin la correccion de estereoisomeros
VIEJA = {'nitrogenados': [(10.2, 8.0), (6.6, 4.0), (5.2, 11.0), (5.0, 10.6)], 'esteres': [(7.3, 7.1), (2.3, 1.9), (7.0, 2.7), (8.1, 13.4)],
         'halogenados': [(3.7, 5.2), (3.8, 2.9), (4.1, 4.3), (5.3, 12.3)], 'alcoholes': [(8.5, 5.5), (6.6, 2.1), (8.3, 7.2), (10.1, 8.6)],
         'HC_alifaticos': [(1.8, 2.4), (3.6, 2.0), (6.2, 3.4), (5.3, 18.0)], 'cetonas_aldehidos': [(3.7, 1.6), (2.0, 2.3), (4.0, 4.3), (1.9, 8.5)],
         'eteres': [(3.0, 1.9), (1.2, 1.6), (4.7, 3.4), (4.9, 13.4)], 'HC_aromaticos': [(4.2, 4.2), (1.3, 1.9), (5.4, 3.6), (2.0, 15.3)]}
SKIP = {'Helium', 'Hydrogen', 'ParaHydrogen', 'OrthoHydrogen', 'Deuterium', 'ParaDeuterium', 'OrthoDeuterium', 'Neon', 'Air'}
CP14 = {CP.get_fluid_param_string(f, 'INCHIKEY')[:14] for f in CP.FluidsList() if f not in SKIP}
KEY = ['inchikey', 'p', 'fase', 'T_K', 'P_kPa', 'value', 'doi']
def holm(p):
    p = np.asarray(p, float); o = np.argsort(p); m = np.isfinite(p).sum(); adj = np.full(len(p), np.nan); run = 0.0
    for r, i in enumerate([i for i in o if np.isfinite(p[i])]):
        run = max(run, min(1.0, (m - r) * p[i])); adj[i] = run
    return adj
def boot_ci(dif, B=2000, seed=0):
    rng = np.random.default_rng(seed); d = np.asarray(dif); b = [np.median(d[rng.integers(0, len(d), len(d))]) for _ in range(B)]
    return np.percentile(b, 2.5), np.percentile(b, 97.5)
def por_molecula(g, col):
    c = g.groupby('inchikey')[col].median(); return c.groupby(c.index.str[:14]).median()
REGLA = os.environ.get('REGLA', 'vieja'); SUF = '_raiz' if REGLA == 'mayor' else ''
def cargar(fam):
    ds = []
    for s, F in enumerate(FOLDS[fam]):
        vie = ('terpenos_antes_raiz/' if fam == 'terpenos' else 'fase6_regla_vieja/') + f'spt_tb_{F}.csv.gz'
        if REGLA == 'mayor': f = f'spt_tb_{F}.csv.gz' if os.path.exists(vie) else ''
        else: f = vie if os.path.exists(vie) else f'spt_tb_{F}.csv.gz'
        if os.path.exists(f): d = pd.read_csv(f, low_memory=False); d['semilla'] = s; ds.append(d)
    return pd.concat(ds, ignore_index=True) if ds else None
filas, mol = [], []
for fam in FAMS + ['terpenos']:
    d = cargar(fam)
    if d is None: continue
    d['doi'] = d['doi'].fillna('-'); d['coolprop'] = d['inchikey'].str[:14].isin(CP14)
    for conj, dd in [('sin CoolProp', d[~d['coolprop']]), ('todos', d)]:
        for p in ('psat', 'rho', 'cp', 'w'):
            g = dd[(dd['p'] == p)].dropna(subset=['e_ours', 'e_spt_tb'])
            if g.empty: continue
            sem = sorted(g['semilla'].unique())
            if 'pred' in g and g['pred'].notna().all():
                en = g.groupby(KEY, dropna=False).agg(pred=('pred', 'mean'), e_spt_tb=('e_spt_tb', 'first'), e_spt=('e_spt', 'first'), n_sem=('semilla', 'nunique')).reset_index()
                en = en[en['n_sem'] == len(sem)]; en['e_ens'] = (en['pred'] - en['value']).abs() / en['value'] * 100
            else: en = None
            per = []
            for s in sem:
                gs = g[g['semilla'] == s]; per.append((por_molecula(gs, 'e_ours').median(), por_molecula(gs, 'e_spt_tb').median()))
            per = np.array(per); difs = per[:, 0] - per[:, 1]
            m_ens = por_molecula(en, 'e_ens') if en is not None else por_molecula(g[g['semilla'] == sem[0]], 'e_ours')
            m_spt = por_molecula(en if en is not None else g[g['semilla'] == sem[0]], 'e_spt_tb'); m_spt0 = por_molecula(en if en is not None else g[g['semilla'] == sem[0]], 'e_spt')
            j = m_ens.index.intersection(m_spt.index); a, b = m_ens[j], m_spt[j]; n = len(j)
            pv = wilcoxon(a, b).pvalue if n >= 10 and (a != b).any() else np.nan
            dd_ = (a - b).values; rpos = ((np.sign(dd_) > 0) * pd.Series(np.abs(dd_)).rank().values).sum(); tot = pd.Series(np.abs(dd_)).rank().sum()
            rb = (2 * rpos / tot - 1) if tot > 0 else np.nan            # biserial de rangos (positivo = nuestro error mayor)
            lo, hi = boot_ci(dd_) if n >= 10 else (np.nan, np.nan)
            sd = per[:, 0].std(ddof=1) if len(sem) > 1 else np.nan
            supera = (len(sem) > 1) and (abs(difs.mean()) > 2 * np.std(per[:, 0], ddof=1)) and ((difs > 0).all() or (difs < 0).all())
            filas.append(dict(familia=fam, conjunto=conj, propiedad=p, semillas=len(sem), moleculas=n, modelo_ensamble=a.median(), modelo_media_sem=per[:, 0].mean(), modelo_de_sem=sd,
                              spt_solo=m_spt0[j].median(), spt_tb=b.median(), gana_pct=100 * (a < b).mean(), dif_mediana=np.median(dd_), ic_lo=lo, ic_hi=hi, p=pv, biserial=rb,
                              dif_por_semilla=';'.join(f'{x:+.2f}' for x in difs), supera_variabilidad=supera))
            if conj == 'sin CoolProp' and en is not None:
                # dispersion entre semillas por medicion (DE relativa, %) -> mediana por compuesto -> por molecula (Fase R)
                sp = g.groupby(KEY, dropna=False)['pred'].agg(['mean', 'std', 'count']).reset_index(); sp = sp[sp['count'] == len(sem)]
                sp['disp'] = 100 * sp['std'] / sp['mean'].abs(); dm = por_molecula(sp, 'disp')
                for k in j: mol.append(dict(familia=fam, propiedad=p, mol14=k, e_ens=a[k], e_spt_tb=b[k], disp=dm.get(k, np.nan)))
R = pd.DataFrame(filas)
m = R['conjunto'] == 'sin CoolProp'; R['p_holm'] = np.nan; R.loc[m, 'p_holm'] = holm(R.loc[m, 'p'].values)
def lectura(r):
    if r['moleculas'] < 10: return 'solo descriptivo (n<10)'
    if np.isfinite(r['p_holm']) and r['p_holm'] < 0.05 and r['supera_variabilidad']: return 'gana' if r['dif_mediana'] < 0 else 'pierde'
    return 'empate'
R['lectura'] = R.apply(lectura, axis=1); R.to_csv(f'familias_v2{SUF}.csv', index=False); pd.DataFrame(mol).to_csv(f'familias_v2_molecula{SUF}.csv', index=False)
pd.set_option('display.width', 250)
print(R[m][['familia', 'propiedad', 'semillas', 'moleculas', 'modelo_ensamble', 'modelo_media_sem', 'modelo_de_sem', 'spt_tb', 'gana_pct', 'dif_por_semilla', 'p_holm', 'lectura']].round(2).to_string(index=False))
