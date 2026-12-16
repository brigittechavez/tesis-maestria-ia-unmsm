"""Error del modelo (ensamble de las semillas disponibles) en una familia de la Fase 6 cuyo SPT todavia no se pudo calcular
(bloqueo de Windows, BITACORA V28/V29). Mismo procedimiento que analisis_familias.py para el ensamble: promedio de las predicciones
por medicion, error relativo absoluto, mediana por compuesto, por molecula (14 caracteres) y entre moleculas, sin fluidos CoolProp.
NO es comparable con la columna SPT: incluye tambien moleculas sin parametros de SPT. Solo descriptivo hasta tener SPT.
Uso: python modelo_sin_spt.py familia   -> imprime y guarda modelo_sin_spt_{familia}.csv"""
import sys, os, numpy as np, pandas as pd, CoolProp.CoolProp as CP
fam = sys.argv[1]
FAMS = ['HC_alifaticos', 'halogenados', 'HC_aromaticos', 'nitrogenados', 'esteres', 'alcoholes', 'cetonas_aldehidos', 'eteres']
FOLDS = [20 + 3 * FAMS.index(fam) + s for s in range(3)]
SKIP = {'Helium', 'Hydrogen', 'ParaHydrogen', 'OrthoHydrogen', 'Deuterium', 'ParaDeuterium', 'OrthoDeuterium', 'Neon', 'Air'}
CP14 = {CP.get_fluid_param_string(f, 'INCHIKEY')[:14] for f in CP.FluidsList() if f not in SKIP}
KEY = ['inchikey', 'p', 'fase', 'T_K', 'P_kPa', 'value', 'doi']
def mol(g, col): c = g.groupby('inchikey')[col].median(); return c.groupby(c.index.str[:14]).median()
filas = []
for regla, carp in (('original', 'fase6_regla_vieja'), ('corregida', '')):
    ds = []
    for s, F in enumerate(FOLDS):
        fs = [os.path.join(carp, f'calib_tb_{k}_f{F}.csv.gz') for k in ('psat', 'rcw')]
        if not all(os.path.exists(x) for x in fs): continue
        ps = pd.read_csv(fs[0], low_memory=False); ps['p'] = 'psat'; d = pd.concat([ps, pd.read_csv(fs[1], low_memory=False)], ignore_index=True)
        d['semilla'] = s; ds.append(d)
    if not ds: continue
    d = pd.concat(ds, ignore_index=True); d['doi'] = d['doi'].fillna('-'); d = d[~d['inchikey'].str[:14].isin(CP14)]; ns = d['semilla'].nunique()
    for p in ('psat', 'rho', 'cp', 'w'):
        g = d[(d['p'] == p) & d['pred'].notna()]
        en = g.groupby(KEY, dropna=False).agg(pred=('pred', 'mean'), n=('semilla', 'nunique')).reset_index(); en = en[en['n'] == ns]
        en['e'] = (en['pred'] - en['value']).abs() / en['value'] * 100; m = mol(en, 'e')
        per = [mol(g[g['semilla'] == s].assign(e=lambda x: x['e']), 'e').median() for s in sorted(g['semilla'].unique())]
        filas.append(dict(familia=fam, regla=regla, propiedad=p, semillas=ns, moleculas=len(m), modelo_ensamble=m.median(), por_semilla=';'.join(f'{x:.2f}' for x in per)))
r = pd.DataFrame(filas); r.to_csv(f'modelo_sin_spt_{fam}.csv', index=False); print(r.to_string(index=False))
