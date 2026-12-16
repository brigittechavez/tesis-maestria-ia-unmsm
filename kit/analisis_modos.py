"""Fases 3 y 4: tabla por modo (+Tb, +1 densidad, +1 presion de vapor) y propiedad, nuestro modelo (ENSAMBLE = promedio de las predicciones
de las semillas) frente a SPT-PC-SAFT con el mismo dato. Lee spt_modos_f{F}.csv.gz de los folds dados.
Metrica: error relativo absoluto; mediana por compuesto; estereoisomeros agrupados por 14 caracteres del InChIKey (mediana); mediana entre
moleculas. Estadistica: Wilcoxon pareada por molecula, Holm sobre todas las pruebas con n >= 10, biserial de rangos (positivo = nuestro
error mayor), IC 95 % bootstrap (B = 2000, semilla 0) de la mediana de la diferencia. Lectura: gana o pierde si p de Holm < 0,05 y la
diferencia tiene el mismo signo en todas las semillas; si no, empate; con menos de 10 moleculas, solo descriptivo.
Uso: python analisis_modos.py SALIDA F1 F2 F3 ...  -> SALIDA.csv y tabla Markdown por pantalla."""
import sys, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from scipy.stats import wilcoxon
SAL, FOLDS = sys.argv[1], [int(x) for x in sys.argv[2:]]
KEY = ['modo', 'inchikey', 'p', 'fase', 'T_K', 'P_kPa', 'value', 'doi']
LAB = {'psat': 'Presión de vapor', 'rho': 'Densidad', 'cp': 'Cp', 'w': 'Velocidad del sonido'}; MOD = {'tb': '+Tb', 'rho1': '+1 densidad', 'psat1': '+1 presión de vapor'}
d = pd.concat([pd.read_csv(f'spt_modos_f{F}.csv.gz', low_memory=False).assign(semilla=i) for i, F in enumerate(FOLDS)], ignore_index=True)
for c in ('doi', 'fase'): d[c] = d[c].fillna('-')
d['P_kPa'] = d['P_kPa'].fillna(-1)
def holm(p):
    p = np.asarray(p, float); o = [i for i in np.argsort(p) if np.isfinite(p[i])]; m = len(o); adj = np.full(len(p), np.nan); run = 0.0
    for r, i in enumerate(o): run = max(run, min(1.0, (m - r) * p[i])); adj[i] = run
    return adj
def mol(g, col):
    c = g.groupby('inchikey')[col].median(); return c.groupby(c.index.str[:14]).median()
rows = []
for modo in ('tb', 'rho1', 'psat1'):
    for p in ('psat', 'rho', 'cp', 'w'):
        g = d[(d['modo'] == modo) & (d['p'] == p)].dropna(subset=['pred', 'e_spt'])
        if g.empty: continue
        en = g.groupby(KEY).agg(pred=('pred', 'mean'), e_spt=('e_spt', 'first'), n=('semilla', 'nunique')).reset_index(); en = en[en['n'] == len(FOLDS)]
        en['e_ens'] = (en['pred'] - en['value']).abs() / en['value'] * 100
        a, b = mol(en, 'e_ens'), mol(en, 'e_spt'); j = a.index.intersection(b.index); a, b = a[j], b[j]; n = len(j); dd = (a - b).values
        per = [mol(g[g['semilla'] == s].assign(e=lambda x: (x['pred'] - x['value']).abs() / x['value'] * 100), 'e').reindex(j).median() - b.median() for s in range(len(FOLDS))]
        if n >= 10 and np.any(dd != 0):
            pv = wilcoxon(a, b).pvalue; rk = pd.Series(np.abs(dd)).rank().values; rb = 2 * rk[dd > 0].sum() / rk.sum() - 1
            rng = np.random.default_rng(0); bs = [np.median(dd[rng.integers(0, n, n)]) for _ in range(2000)]; lo, hi = np.percentile(bs, [2.5, 97.5])
        else: pv = rb = lo = hi = np.nan
        rows.append(dict(modo=MOD[modo], propiedad=LAB[p], moleculas=n, modelo_ens=a.median(), spt=b.median(), gana_pct=100 * (a < b).mean(), dif_mediana=np.median(dd) if n else np.nan,
                         ic_lo=lo, ic_hi=hi, p=pv, biserial=rb, dif_por_semilla=';'.join(f'{x:+.2f}' for x in per), mismo_signo=all(x > 0 for x in per) or all(x < 0 for x in per)))
T = pd.DataFrame(rows); T['p_holm'] = holm(T['p'].values)
def lect(r):
    if r['moleculas'] < 10: return 'solo descriptivo (n<10)'
    if r['p_holm'] < 0.05 and r['mismo_signo']: return 'gana' if r['dif_mediana'] < 0 else 'pierde'
    return 'empate'
T['lectura'] = T.apply(lect, axis=1); T.to_csv(SAL + '.csv', index=False)
print('| Modo | Propiedad | Moléculas | Nuestro modelo, ensamble (%) | SPT con el mismo dato (%) | Gana nuestra (%) | Diferencia mediana (pp) [IC 95 %] | p Holm | Biserial | Diferencia por semilla (pp) | Lectura |')
print('|---|---|---|---|---|---|---|---|---|---|---|')
for _, r in T.iterrows():
    print(f"| {r['modo']} | {r['propiedad']} | {r['moleculas']} | {r['modelo_ens']:.2f} | {r['spt']:.2f} | {r['gana_pct']:.0f} | {r['dif_mediana']:+.2f} [{r['ic_lo']:+.2f}, {r['ic_hi']:+.2f}] | {r['p_holm']:.3g} | {r['biserial']:+.2f} | {r['dif_por_semilla']} | {r['lectura']} |")
