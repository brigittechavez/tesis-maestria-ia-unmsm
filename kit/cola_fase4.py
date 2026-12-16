"""Cola de errores de la Fase 4 (terpenos, modos con un dato), para el modelo y para SPT con el mismo dato. Reutiliza stats(), fila_stats(),
por_mol(), explicar() y peores() de colas_error.py (se leen como texto, sin correr el resto). Mismo ensamble que analisis_modos.py (promedio
de las predicciones de las semillas en cada medicion, solo mediciones con prediccion en todas). Uso: python cola_fase4.py SALIDA F1 F2 ...
Salidas SALIDA.md y SALIDA.csv"""
import sys, numpy as np, pandas as pd
_t = open('colas_error.py', encoding='utf-8').read(); exec(_t.split('def ensamble')[0].split('"""', 2)[2])
SAL, FOLDS = sys.argv[1], [int(x) for x in sys.argv[2:]]
K = ['modo', 'inchikey', 'p', 'fase', 'T_K', 'P_kPa', 'value', 'doi']; MOD = {'tb': '+Tb', 'rho1': '+1 densidad', 'psat1': '+1 presión de vapor'}
d = pd.concat([pd.read_csv(f'spt_modos_f{F}.csv.gz', low_memory=False).assign(semilla=i) for i, F in enumerate(FOLDS)], ignore_index=True)
for col in ('doi', 'fase'): d[col] = d[col].fillna('-')
d['P_kPa'] = d['P_kPa'].fillna(-1); ns = d['semilla'].nunique()
en = d.groupby(K, dropna=False).agg(pred=('pred', 'mean'), v_spt=('v_spt', 'first'), name=('name', 'first'), n=('semilla', 'nunique')).reset_index()
en = en[en['n'] == ns].dropna(subset=['pred', 'v_spt']); en['e_mod'] = (en['pred'] - en['value']).abs() / en['value'] * 100; en['e_spt'] = (en['v_spt'] - en['value']).abs() / en['value'] * 100
L, R = [f'Semillas (folds) {FOLDS}. Ensamble, raíz corregida, por molécula de 14 caracteres.', ''] + CAB[:1] + CAB[1:], []
L[2] = L[2].replace('| Conjunto |', '| Modo y propiedad |')
P = []
for m in MOD:
    for p in NOMP:
        g = en[(en['modo'] == m) & (en['p'] == p)]
        if g.empty: continue
        mm = por_mol(g); sm, ss = stats(mm['e_mod']), stats(mm['e_spt'])
        L.append(fila_stats(f'{MOD[m]}, {NOMP[p]}', sm, ss)); R.append(dict(modo=m, propiedad=p, **{f'mod_{k}': v for k, v in sm.items()}, **{f'spt_{k}': v for k, v in ss.items()}))
        P += ['', f'### {MOD[m]}, {NOMP[p]}', '', 'Peores del modelo.', ''] + peores(mm, 'modelo') + ['', 'Peores de SPT con el mismo criterio.', ''] + peores(mm, 'SPT')
open(f'{SAL}.md', 'w', encoding='utf-8').write('\n'.join(L + P) + '\n'); pd.DataFrame(R).to_csv(f'{SAL}.csv', index=False); print('\n'.join(L))
