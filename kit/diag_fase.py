"""D4 (pedido 04/12 hacia las 19:40). Error separado por fase (liquido, gas o vapor, fluido supercritico) para cada propiedad, modelo y SPT + Tb,
con los resultados ya calculados (sin reentrenar). Mismo criterio que el resto: ensamble de las 3 semillas (promedio de predicciones
por medicion), error relativo absoluto, mediana por compuesto, por molecula (14 caracteres) y entre moleculas.
A. Fase 6 (familias con SPT, raiz corregida, sin fluidos CoolProp).  B. Validacion de halogenados de M1 a M3 (127 moleculas, +Tb).
C. Caso de refrigeracion V1 (propiedades de liquido saturado frente a vapor saturado; descriptivo, no se usa para desarrollar).
Salidas diag_fase.csv y diag_fase_salida.txt"""
import os, numpy as np, pandas as pd, CoolProp.CoolProp as CP
SKIP = {'Helium', 'Hydrogen', 'ParaHydrogen', 'OrthoHydrogen', 'Deuterium', 'ParaDeuterium', 'OrthoDeuterium', 'Neon', 'Air'}
CP14 = {CP.get_fluid_param_string(f, 'INCHIKEY')[:14] for f in CP.FluidsList() if f not in SKIP}
FAMS = ['HC_alifaticos', 'halogenados', 'HC_aromaticos', 'nitrogenados', 'esteres', 'alcoholes', 'cetonas_aldehidos', 'eteres']
KEY = ['inchikey', 'p', 'fase', 'T_K', 'P_kPa', 'value', 'doi']
def mol(g, col): c = g.groupby('inchikey')[col].median(); return c.groupby(c.index.str[:14]).median()
def ensamble(ds, spt_col):
    d = pd.concat(ds, ignore_index=True); d['doi'] = d['doi'].fillna('-'); ns = d['semilla'].nunique()
    en = d.groupby(KEY, dropna=False).agg(pred=('pred', 'mean'), v_spt=(spt_col, 'first'), n=('semilla', 'nunique')).reset_index()
    en = en[en['n'] == ns].dropna(subset=['pred', 'v_spt'])
    en['e_mod'] = (en['pred'] - en['value']).abs() / en['value'] * 100; en['e_spt'] = (en['v_spt'] - en['value']).abs() / en['value'] * 100
    return en
filas = []
def resumir(origen, grupo, en):
    for (p, f), g in en.groupby(['p', 'fase']):
        a, b = mol(g, 'e_mod'), mol(g, 'e_spt')
        filas.append(dict(origen=origen, grupo=grupo, propiedad=p, fase=f, moleculas=len(a), mediciones=len(g), modelo=a.median(), spt=b.median(),
                          modelo_p90=a.quantile(0.9), spt_p90=b.quantile(0.9)))
# A. Fase 6
todas = []
for i, fam in enumerate(FAMS):
    ds = []
    for s in range(3):
        F = 20 + 3 * i + s; x = f'spt_tb_{F}.csv.gz'
        if os.path.exists(x): d = pd.read_csv(x, low_memory=False); d['semilla'] = s; ds.append(d)
    if len(ds) < 3: continue
    en = ensamble(ds, 'v_spt_tb'); en = en[~en['inchikey'].str[:14].isin(CP14)]; en['familia'] = fam; todas.append(en); resumir('Fase 6', fam, en)
if todas: resumir('Fase 6', 'todas las familias con SPT', pd.concat(todas, ignore_index=True))
# B. Validacion de halogenados (M1 a M3), modo +Tb, SPT + Tb de spt_m12_f23 (no depende de la semilla)
val = set(pd.read_csv('validacion_halogenados.csv')['inchikey'])
s0 = pd.read_csv('spt_m12_f23.csv.gz', low_memory=False); s0 = s0[s0['modo'] == 'tb']
ds = []
for s, F in enumerate((23, 24, 25)):
    ps = pd.read_csv(f'm12_tb_psat_f{F}.csv.gz', low_memory=False); ps['p'] = 'psat'; rc = pd.read_csv(f'm12_tb_rcw_f{F}.csv.gz', low_memory=False)
    d = pd.concat([ps, rc], ignore_index=True); d['doi'] = d['doi'].fillna('-'); d['semilla'] = s
    s0k = s0.copy(); s0k['doi'] = s0k['doi'].fillna('-')
    d = d.merge(s0k[KEY + ['v_spt']].drop_duplicates(KEY), on=KEY, how='left'); ds.append(d)
en = ensamble(ds, 'v_spt'); en = en[en['inchikey'].isin(val)]; resumir('Validación M1 a M3', 'halogenados (127)', en)
R = pd.DataFrame(filas)
# C. Refrigeracion V1 (por fluido; ensamble = promedio de las 3 semillas)
ref = pd.read_csv('refrig_props_ref.csv'); spt = pd.read_csv('refrig_props_spt.csv')
mod = pd.concat([pd.read_csv(f'refrig_props_mod_f{F}.csv') for F in (50, 51, 52)]).groupby(['fluido', 'prop', 'T_K'], as_index=False)['valor'].mean()
k = ['fluido', 'prop', 'T_K']; c = ref.merge(mod, on=k, suffixes=('_ref', '_mod')).merge(spt.rename(columns={'valor': 'valor_spt'}), on=k)
c['e_mod'] = (c['valor_mod'] - c['valor_ref']).abs() / c['valor_ref'].abs() * 100; c['e_spt'] = (c['valor_spt'] - c['valor_ref']).abs() / c['valor_ref'].abs() * 100
FASE = {'rhoL': 'líquido saturado', 'cpL': 'líquido saturado', 'rhoV': 'vapor saturado', 'cpV': 'vapor saturado', 'wV': 'vapor saturado', 'psat': 'saturación', 'dhvap': 'saturación'}
C = c.dropna(subset=['e_mod', 'e_spt']).groupby('prop').apply(lambda g: pd.Series(dict(fase=FASE.get(g.name, ''), fluidos=g['fluido'].nunique(),
      modelo=g.groupby('fluido')['e_mod'].median().median(), spt=g.groupby('fluido')['e_spt'].median().median(),
      modelo_p90=g.groupby('fluido')['e_mod'].median().quantile(0.9), spt_p90=g.groupby('fluido')['e_spt'].median().quantile(0.9)))).reset_index()
C.insert(0, 'origen', 'Refrigeración V1 (descriptivo)')
R.to_csv('diag_fase.csv', index=False); C.to_csv('diag_fase_refrig.csv', index=False)
with open('diag_fase_salida.txt', 'w', encoding='utf-8') as o:
    for t in (R.round(2).to_string(index=False), C.round(2).to_string(index=False)): print(t); o.write(t + '\n\n')
