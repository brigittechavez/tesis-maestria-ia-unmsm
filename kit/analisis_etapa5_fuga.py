"""Fase 1b: cifras de la etapa 5 (modo +Tb frente a SPT + Tb, 5 folds, modelos de octubre SIN reentrenar) con todos los compuestos y
sin los que tienen fuga (auditoria_fuga_detalle.csv). Misma metrica que 03_resultados.md: mediana por compuesto del error relativo
absoluto, luego mediana entre compuestos. Salida: etapa5_fuga.csv y tabla Markdown por pantalla."""
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
D = pd.concat([pd.read_csv(f'spt_tb_{F}.csv.gz', low_memory=False) for F in range(5)], ignore_index=True)
A = pd.read_csv('auditoria_fuga_detalle.csv'); fuga = set(A.loc[A['alguna'], 'inchikey']); exacta = set(A.loc[A['alguna_exacta'], 'inchikey'])
LAB = {'psat': 'Presión de vapor', 'rho': 'Densidad', 'cp': 'Cp', 'w': 'Velocidad del sonido'}
rows = []
for p in ('psat', 'rho', 'cp', 'w'):
    g = D[D['p'] == p].dropna(subset=['e_ours', 'e_spt', 'e_spt_tb'])
    c = g.groupby('inchikey')[['e_ours', 'e_spt', 'e_spt_tb']].median()
    for nom, cc in [('todos (como en 03_resultados)', c), ('sin fuga exacta', c[~c.index.isin(exacta)]), ('sin ninguna fuga', c[~c.index.isin(fuga)]),
                    ('sin ninguna fuga, agrupado por 14 caracteres', c[~c.index.isin(fuga)].groupby(c[~c.index.isin(fuga)].index.str[:14]).median()),
                    ('solo los compuestos con fuga', c[c.index.isin(fuga)])]:
        pv = wilcoxon(cc['e_ours'], cc['e_spt_tb']).pvalue if len(cc) >= 10 else np.nan
        rows.append(dict(propiedad=LAB[p], conjunto=nom, n=len(cc), nuestra_tb=cc['e_ours'].median(), spt=cc['e_spt'].median(), spt_tb=cc['e_spt_tb'].median(),
                         gana_pct=100 * (cc['e_ours'] < cc['e_spt_tb']).mean(), p_wilcoxon=pv))
R = pd.DataFrame(rows); R.to_csv('etapa5_fuga.csv', index=False)
print('| Propiedad | Conjunto | Compuestos | Nuestra + Tb (%) | SPT solo (%) | SPT + Tb (%) | Gana nuestra (%) | p Wilcoxon |')
print('|---|---|---|---|---|---|---|---|')
for _, r in R.iterrows():
    print(f"| {r['propiedad']} | {r['conjunto']} | {r['n']} | {r['nuestra_tb']:.2f} | {r['spt']:.2f} | {r['spt_tb']:.2f} | {r['gana_pct']:.0f} | {r['p_wilcoxon']:.2g} |")
