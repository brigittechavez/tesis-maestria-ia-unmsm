"""Arma las tablas de RESULTADOS_FAMILIAS_V2.md desde familias_v2.csv (regla de raiz original) y familias_v2_raiz.csv (raiz corregida),
sin copiar cifras a mano. Solo el conjunto 'sin CoolProp' (el de la lectura). Salida familias_tablas.md (fragmento Markdown)."""
import numpy as np, pandas as pd
_s = open('analisis_familias.py', encoding='utf-8').read(); exec('VIEJA = ' + _s.split('VIEJA = ', 1)[1].split('SKIP = ')[0])   # etapa 6 antigua, tal cual en analisis_familias.py
NOMF = {'HC_alifaticos': 'HC alifáticos', 'halogenados': 'Halogenados', 'HC_aromaticos': 'HC aromáticos', 'nitrogenados': 'Nitrogenados',
        'esteres': 'Ésteres', 'alcoholes': 'Alcoholes', 'cetonas_aldehidos': 'Cetonas y aldehídos', 'eteres': 'Éteres', 'terpenos': 'Terpenos (folds 9 a 11)'}
NOMP = {'psat': 'Presión de vapor', 'rho': 'Densidad', 'cp': 'Cp', 'w': 'Velocidad del sonido'}; IP = {'psat': 0, 'rho': 1, 'cp': 2, 'w': 3}
c = lambda x, d=2: '' if not np.isfinite(x) else f'{x:.{d}f}'.replace('.', ',')
A = pd.read_csv('familias_v2.csv'); B = pd.read_csv('familias_v2_raiz.csv')
A = A[A['conjunto'] == 'sin CoolProp']; B = B[B['conjunto'] == 'sin CoolProp']
M = A.merge(B, on=['familia', 'propiedad'], how='left', suffixes=('', '_r'))
import os, glob
_FAMS = ['HC_alifaticos', 'halogenados', 'HC_aromaticos', 'nitrogenados', 'esteres', 'alcoholes', 'cetonas_aldehidos', 'eteres']
def _copiado(f):   # SPT tomado de otra semilla (spt_desde_semilla.py): por confirmar fuera de la laptop
    if f not in _FAMS: return False
    F0 = 20 + 3 * _FAMS.index(f)
    for F in range(F0, F0 + 3):
        x = f'spt_tb_{F}.csv.gz'
        if os.path.exists(x) and 'spt_origen' in pd.read_csv(x, nrows=1).columns: return True
    return False
_COP = {f: _copiado(f) for f in M['familia'].unique()}
L = ['| Familia | Propiedad | Moléculas | Modelo, regla original (%) | Modelo, raíz corregida (%) | SPT + Tb (%) | DE entre semillas (%) | Diferencia mediana, raíz corregida [IC 95 %] | Diferencia por semilla, raíz corregida | p Holm original / corregida | Lectura original / corregida | Etapa 6 antigua, modelo / SPT (%) |',
     '|---|---|---|---|---|---|---|---|---|---|---|---|']
for _, r in M.iterrows():
    v = VIEJA.get(r['familia']); vv = f"{c(v[IP[r['propiedad']]][0], 1)} / {c(v[IP[r['propiedad']]][1], 1)}" if v else '—'
    lr = r['lectura_r'] if isinstance(r.get('lectura_r'), str) else 'sin reevaluar'
    L.append(f"| {NOMF[r['familia']]}{' (SPT de las semillas 1 y 2 por confirmar fuera de la laptop)' if _COP.get(r['familia']) else ''} | {NOMP[r['propiedad']]} | {int(r['moleculas'])} | {c(r['modelo_ensamble'])} | {c(r.get('modelo_ensamble_r', np.nan))} | {c(r['spt_tb'])} | "
             f"{c(r.get('modelo_de_sem_r', np.nan))} | {c(r.get('dif_mediana_r', np.nan))} [{c(r.get('ic_lo_r', np.nan))}; {c(r.get('ic_hi_r', np.nan))}] | "
             f"{str(r.get('dif_por_semilla_r', '')).replace('.', ',')} | {c(r['p_holm'], 3)} / {c(r.get('p_holm_r', np.nan), 3)} | {r['lectura'].replace('solo descriptivo (n<10)', 'descriptivo')} / {lr.replace('solo descriptivo (n<10)', 'descriptivo')} | {vv} |")
S = ['', '| Propiedad | Gana (original / corregida) | Empate | Pierde | Solo descriptivo |', '|---|---|---|---|---|']
F8 = M[M['familia'] != 'terpenos']
for p in ('psat', 'rho', 'cp', 'w'):
    g = F8[F8['propiedad'] == p]; k = lambda col, x: int((g[col].fillna('') .str.startswith(x)).sum())
    S.append(f"| {NOMP[p]} | {k('lectura', 'gana')} / {k('lectura_r', 'gana')} | {k('lectura', 'empate')} / {k('lectura_r', 'empate')} | {k('lectura', 'pierde')} / {k('lectura_r', 'pierde')} | {k('lectura', 'solo')} / {k('lectura_r', 'solo')} |")
fams = [NOMF[f] for f in F8['familia'].unique()]
open('familias_tablas.md', 'w', encoding='utf-8').write('\n'.join(L + S) + f"\n\nFamilias incluidas ({len(fams)}) " + ', '.join(fams) + '.\n')
print('\n'.join(L + S))
