"""Analisis complementario (solo lectura) de spt_tb_{9,10,11}.csv.gz: detalle por semilla y diferencia frente a SPT-PC-SAFT + Tb.
Misma metrica que correr_terpenos.py: mediana por compuesto del error relativo absoluto (%), luego mediana entre compuestos.
Uso: python analisis_terpenos.py  -> imprime tablas en Markdown (se pegan en RESULTADOS_TERPENOS.md)."""
import os, numpy as np, pandas as pd
from scipy.stats import wilcoxon
LAB = {'psat': 'Presion de vapor', 'rho': 'Densidad', 'cp': 'Cp', 'w': 'Vel. del sonido'}
tabs = []
for s, F in [(0, 9), (1, 10), (2, 11)]:
    f = f'spt_tb_{F}.csv.gz'
    if os.path.exists(f):
        d = pd.read_csv(f, low_memory=False); d['semilla'] = s; tabs.append(d)
d = pd.concat(tabs, ignore_index=True)
terp = set(pd.read_csv('terpenos_inchikeys.csv')['inchikey']); assert set(d['inchikey']) <= terp
print(f"Semillas: {sorted(d['semilla'].unique())}\n")
print("| Propiedad | Semilla | Compuestos | Nuestra + Tb (%) | SPT solo (%) | SPT + Tb (%) | Diferencia nuestra − SPT+Tb (pp) | Gana en (% de compuestos) | p Wilcoxon |")
print("|---|---|---|---|---|---|---|---|---|")
res = []
for p in ('psat', 'rho', 'cp', 'w'):
    for s, g in d[d['p'] == p].dropna(subset=['e_ours', 'e_spt_tb']).groupby('semilla'):
        c = g.groupby('inchikey')[['e_ours', 'e_spt', 'e_spt_tb']].median()
        pv = wilcoxon(c['e_ours'], c['e_spt_tb']).pvalue if len(c) >= 6 else np.nan
        r = dict(p=p, s=s, n=len(c), o=c['e_ours'].median(), sp=c['e_spt'].median(), st=c['e_spt_tb'].median(), g=100 * (c['e_ours'] < c['e_spt_tb']).mean(), pv=pv)
        r['dif'] = r['o'] - r['st']; res.append(r)
        print(f"| {LAB[p]} | {s} | {r['n']} | {r['o']:.2f} | {r['sp']:.2f} | {r['st']:.2f} | {r['dif']:+.2f} | {r['g']:.0f} | {pv:.3g} |")
R = pd.DataFrame(res)
print("\n| Propiedad | Compuestos | Semillas | Nuestra + Tb: media ± DE entre semillas (%) | Rango entre semillas (%) | SPT + Tb (%) | Diferencia media (pp) | ¿Diferencia mayor que la variabilidad entre semillas? |")
print("|---|---|---|---|---|---|---|---|")
for p, g in R.groupby('p', sort=False):
    sd = g['o'].std(ddof=1) if len(g) > 1 else np.nan; rng = (g['o'].max() - g['o'].min()) if len(g) > 1 else np.nan
    dif = g['dif'].mean(); signo = (g['dif'] < 0).all() or (g['dif'] > 0).all()
    supera = 'no se puede evaluar (1 semilla)' if len(g) < 2 else ('sí' if (abs(dif) > 2 * sd and signo) else 'no')
    print(f"| {LAB[p]} | {int(g['n'].iloc[0])} | {len(g)} | {g['o'].mean():.2f} ± {sd:.2f} | {g['o'].min():.2f}–{g['o'].max():.2f} | {g['st'].mean():.2f} | {dif:+.2f} | {supera} |")
print("\nCriterio: la diferencia cuenta como mayor que la variabilidad si |diferencia media| > 2 DE entre semillas y tiene el mismo signo en todas las semillas.")
# compuestos peor predichos (presion de vapor), media entre semillas
names = pd.read_csv('terpenos_lista.csv').set_index('inchikey')['name']
for p in ('psat', 'rho', 'cp', 'w'):
    g = d[d['p'] == p].dropna(subset=['e_ours', 'e_spt_tb']).groupby(['semilla', 'inchikey'])[['e_ours', 'e_spt_tb']].median().groupby('inchikey').mean()
    g['nombre'] = g.index.map(names); g = g.sort_values('e_ours', ascending=False)
    print(f"\n{LAB[p]}: error por compuesto (media entre semillas), de peor a mejor")
    print(g[['nombre', 'e_ours', 'e_spt_tb']].round(2).to_string())
