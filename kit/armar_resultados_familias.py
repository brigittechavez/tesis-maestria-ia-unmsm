"""Arma RESULTADOS_FAMILIAS_V2.md sin copiar cifras a mano:
familias_metodo.md + familias_estado.md (texto) + familias_tablas.md (informe_familias.py) + tablas de familias sin SPT
(modelo_sin_spt_{familia}.csv, modelo_sin_spt.py) + familias_lectura.md (texto)."""
import os, numpy as np, pandas as pd
c = lambda x, d=2: '' if not np.isfinite(x) else f'{x:.{d}f}'.replace('.', ',')
NOMF = {'cetonas_aldehidos': 'Cetonas y aldehídos', 'eteres': 'Éteres', 'alcoholes': 'Alcoholes'}
NOMP = {'psat': 'Presión de vapor', 'rho': 'Densidad', 'cp': 'Cp', 'w': 'Velocidad del sonido'}
leer = lambda f: open(f, encoding='utf-8').read().strip() + '\n'
P = [leer('familias_metodo.md'), '\n## Estado\n\n' + leer('familias_estado.md'), '\n## Resultados frente a SPT‑PC‑SAFT + Tb\n\n' + leer('familias_tablas.md')]
FOLDS = {'cetonas_aldehidos': (38, 39, 40), 'eteres': (41, 42, 43)}   # solo si a la familia le falta SPT en alguna semilla
sin = [f for f in FOLDS if os.path.exists(f'modelo_sin_spt_{f}.csv') and not all(os.path.exists(f'spt_tb_{F}.csv.gz') for F in FOLDS[f])]
if sin:
    L = ['\n## Familias todavía sin SPT (solo el modelo, descriptivo)\n',
         'Estas cifras incluyen también moléculas sin parámetros de SPT, así que no se pueden comparar con las tablas de arriba. Se completan cuando se calcule SPT con spt_pendiente/.\n',
         '| Familia | Propiedad | Semillas | Moléculas | Modelo, regla original (%) | Modelo, raíz corregida (%) | Por semilla, raíz corregida (%) |', '|---|---|---|---|---|---|---|']
    for f in sin:
        d = pd.read_csv(f'modelo_sin_spt_{f}.csv'); o = d[d['regla'] == 'original'].set_index('propiedad'); r = d[d['regla'] == 'corregida'].set_index('propiedad')
        for p in ('psat', 'rho', 'cp', 'w'):
            if p not in r.index: continue
            L.append(f"| {NOMF[f]} | {NOMP[p]} | {int(r.loc[p, 'semillas'])} | {int(r.loc[p, 'moleculas'])} | {c(o.loc[p, 'modelo_ensamble']) if p in o.index else ''} | {c(r.loc[p, 'modelo_ensamble'])} | {str(r.loc[p, 'por_semilla']).replace('.', ',').replace(';', ' / ')} |")
    P.append('\n'.join(L) + '\n')
if os.path.exists('colas_error_resumen.csv'):   # cola de errores (pedido 04/12): sale de colas_error.py
    q = pd.read_csv('colas_error_resumen.csv'); q = q[q['informe'] == 'Fase 6']
    L = ['\n## Cola de errores (modelo / SPT + Tb)\n', 'Raíz corregida, sin CoolProp, ensamble. Los 10 peores casos de cada propiedad, con una explicación breve, están en COLAS_ERROR.md (colas_error.py).\n',
         '| Propiedad | Familia | Moléculas | Mediana (%) | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |', '|---|---|---|---|---|---|---|---|']
    for _, r in q.iterrows():
        L.append(f"| {NOMP[r['propiedad']]} | {r['conjunto'].replace('_', ' ')} | {int(r['mod_n'])} | {c(r['mod_mediana'], 1)} / {c(r['spt_mediana'], 1)} | {c(r['mod_p90'], 1)} / {c(r['spt_p90'], 1)} | {c(r['mod_maximo'], 1)} / {c(r['spt_maximo'], 1)} | {c(r['mod_mas5'], 0)} / {c(r['spt_mas5'], 0)} | {c(r['mod_mas10'], 0)} / {c(r['spt_mas10'], 0)} |")
    P.append('\n'.join(L) + '\n')
P.append('\n## Lectura\n\n' + leer('familias_lectura.md'))
open('RESULTADOS_FAMILIAS_V2.md', 'w', encoding='utf-8').write('\n'.join(P)); print('RESULTADOS_FAMILIAS_V2.md listo')
