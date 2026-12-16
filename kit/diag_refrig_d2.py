"""DSRM iteracion 2, diagnostico D2 (no entrena ni recalcula el modelo): error de la presion de vapor en funcion de la temperatura
reducida Tr = T/Tc en el CONJUNTO DE VALIDACION de halogenados.
Conjunto de validacion: moleculas de la familia halogenados de ThermoML (las de la Fase 6, folds 23, 24 y 25, entrenados SIN ningun
halogenado en ninguna fuente), sin los fluidos de CoolProp (la red de Helmholtz los vio) y sin ningun fluido de los casos de refrigeracion
y ORC (casos_fluidos.csv), todo por los 14 primeros caracteres del InChIKey. Lista en validacion_halogenados.csv.
Modelo + Tb = ensamble de las 3 semillas (promedio de predicciones). SPT-PC-SAFT + Tb con la misma Tb. Tc de thermoml_support.pkl (Tr0).
Error por medicion -> mediana por compuesto en cada rango -> mediana por molecula (14 caracteres) -> mediana entre moleculas; tambien el
sesgo (error con signo, prediccion/medicion - 1). Salidas diag_d2_psat_tr.csv y diag_d2_salida.txt."""
import numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
import CoolProp.CoolProp as CP
SKIP = {'Helium', 'Hydrogen', 'ParaHydrogen', 'OrthoHydrogen', 'Deuterium', 'ParaDeuterium', 'OrthoDeuterium', 'Neon', 'Air'}
CP14 = {CP.get_fluid_param_string(f, 'INCHIKEY')[:14] for f in CP.FluidsList() if f not in SKIP}
CASO14 = set(pd.read_csv('casos_fluidos.csv')['inchikey'].str[:14])
KEY = ['inchikey', 'p', 'fase', 'T_K', 'P_kPa', 'value', 'doi']
ds = []
for s, F in enumerate([23, 24, 25]):
    d = pd.read_csv(f'spt_tb_{F}.csv.gz', low_memory=False); d['semilla'] = s; ds.append(d)
d = pd.concat(ds, ignore_index=True); d['doi'] = d['doi'].fillna('-'); d['g'] = d['inchikey'].str[:14]
d = d[~d['g'].isin(CP14 | CASO14)]
val = d.drop_duplicates('inchikey')[['inchikey', 'g', 'name', 'smiles']]; val.to_csv('validacion_halogenados.csv', index=False)
print(f"Conjunto de validación de halogenados: {val['g'].nunique()} moléculas ({len(val)} compuestos); casos excluidos {len(CASO14)}, CoolProp {len(CP14)}")
ps = d[d['p'] == 'psat'].dropna(subset=['pred', 'v_spt_tb'])
en = ps.groupby(KEY, dropna=False).agg(pred=('pred', 'mean'), spt=('v_spt_tb', 'first'), Tr=('Tr0', 'first'), n=('semilla', 'nunique')).reset_index()
en = en[en['n'] == 3]
for c, s in (('pred', 'mod'), ('spt', 'spt')):
    en[f'b_{s}'] = (en[c] / en['value'] - 1) * 100; en[f'e_{s}'] = en[f'b_{s}'].abs()
en['g'] = en['inchikey'].str[:14]
BINS = [0.0, 0.5, 0.6, 0.7, 0.8, 0.9]; LBL = ['<0,5', '0,5-0,6', '0,6-0,7', '0,7-0,8', '0,8-0,9']
en['rango'] = pd.cut(en['Tr'], BINS, labels=LBL, right=False)
print(f"Mediciones de presión de vapor con predicción de las 3 semillas: {len(en)} ({en['inchikey'].nunique()} compuestos); sin Tc (sin rango): {en['Tr'].isna().sum()}")
def mol(g, c): x = g.groupby('inchikey')[c].median(); return x.groupby(x.index.str[:14]).median()
rows = []
for lb in LBL + ['todos']:
    g = en if lb == 'todos' else en[en['rango'] == lb]
    if g.empty: continue
    r = dict(rango_Tr=lb, moleculas=g['g'].nunique(), mediciones=len(g))
    for s in ('mod', 'spt'): r[f'error_{s}'] = mol(g, f'e_{s}').median(); r[f'sesgo_{s}'] = mol(g, f'b_{s}').median()
    a, b = mol(g, 'e_mod'), mol(g, 'e_spt'); r['modelo_mejor_pct'] = 100 * (a < b).mean(); rows.append(r)
T = pd.DataFrame(rows); T.to_csv('diag_d2_psat_tr.csv', index=False)
print("\nPresión de vapor por rango de Tr, validación de halogenados (error = mediana de |error| en %, sesgo = mediana de pred/med - 1 en %)")
print(T.round(2).to_string(index=False))
# misma tabla por semilla (para ver si la tendencia es estable)
print("\nError del modelo por semilla y rango (%)")
ps = ps.copy(); ps['rango'] = pd.cut(ps['Tr0'], BINS, labels=LBL, right=False); ps['b'] = (ps['pred'] / ps['value'] - 1) * 100; ps['e'] = ps['b'].abs()
print(pd.DataFrame({f'semilla {s}': {lb: mol(ps[(ps['semilla'] == s) & (ps['rango'] == lb)], 'e').median() for lb in LBL} for s in range(3)}).round(2).to_string())
