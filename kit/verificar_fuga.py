"""Verificacion de fuga (solo lectura): comprueba por InChIKey (completo y por los primeros 14 caracteres = mismo esqueleto,
que la GNN no distingue porque ignora la estereoquimica) que los 54 terpenos no entren al entrenamiento por ninguna via:
densidad/Cp/w (realft5: tr), presion de vapor (modeB_tb: tr_ps), puntos de ebullicion de Yaws (tr_tb),
pool de constantes criticas de la GNN (mols_cache.pkl, filtrado por CAS en modeB.py) y fluidos CoolProp.
Reproduce los mismos filtros de los scripts, sin entrenar nada."""
import pickle, numpy as np, pandas as pd
from rdkit import Chem, RDLogger; RDLogger.DisableLog('rdApp.*')
terp = set(pd.read_csv('terpenos_inchikeys.csv')['inchikey']); t14 = {k[:14] for k in terp}
sup = pickle.load(open('thermoml_support.pkl', 'rb'))
fam = pd.read_csv('families.csv'); test_k = set(fam[fam['family'] == 'terpenos']['inchikey'])
print(f"terpenos en la lista: {len(terp)} | en families.csv como 'terpenos': {len(test_k)} | iguales: {test_k == terp}")
falta = [k for k in test_k if k not in sup]; print(f"terpenos sin entrada en thermoml_support.pkl: {len(falta)} {falta}")
sin_cas = [k for k in test_k if k in sup and not isinstance(sup[k].get('CAS'), str)]; print(f"terpenos sin CAS en sup: {len(sin_cas)} {sin_cas}")
# otros compuestos del corpus con el mismo esqueleto (estereoisomeros) que NO estan en la lista
otros14 = sorted(k for k in sup if k[:14] in t14 and k not in terp)
print(f"compuestos del corpus con mismo esqueleto que un terpeno pero fuera de la lista: {len(otros14)} {otros14}")
# 1) densidad/Cp/w (mismo filtro que realft5.py)
ex = pd.read_csv('thermoml_clean.csv.gz', low_memory=False)
ex1 = ex[ex['p'].isin(['rho', 'cp', 'w']) & ex['fase'].isin(['liquido', 'gas', 'fluido'])]
ok_k = {k for k, r in sup.items() if not r['en_coolprop'] and 'rhoc_mol' in r and 'cp0_v' in r and np.isfinite(r.get('M', np.nan))
        and all(np.isfinite([r['Tc'], r['Pc'], r['Vc'], r['omega']]))}
ex1 = ex1[ex1['inchikey'].isin(ok_k)]; ex1 = ex1[ex1['T_K'] / ex1['inchikey'].map(lambda k: sup[k]['Tc']) < 0.9]
keys = set(ex1['inchikey']); train_k = keys - test_k
print(f"[rho/Cp/w] entrenamiento: terpenos (InChIKey) {len(train_k & terp)} | mismo esqueleto {len({k for k in train_k if k[:14] in t14})}")
print(f"[rho/Cp/w] terpenos de prueba con datos: {len(keys & terp)}")
# 2) presion de vapor (mismo filtro que modeB_tb.py)
ps = ex[(ex['p'] == 'psat') & (ex['fase'] == 'liquido') & ex['inchikey'].isin(sup.keys())]
trps = set(ps['inchikey']) - test_k
print(f"[Psat] entrenamiento: terpenos {len(trps & terp)} | mismo esqueleto {len({k for k in trps if k[:14] in t14})}")
# 3) Yaws Tb (filtro de modeB_tb.py: excluye test_k y los de te_ps)
tb = pd.read_csv('tb_yaws.csv'); trtb = tb[~tb['inchikey'].isin(test_k)]
m14 = trtb[trtb['inchikey'].str[:14].isin(t14)]
print(f"[Yaws Tb] entrenamiento: terpenos {trtb['inchikey'].isin(terp).sum()} | mismo esqueleto {len(m14)}")
if len(m14): print(m14.to_string())
# 4) pool de constantes criticas (filtro de modeB.py por CAS)
pool = pickle.load(open('mols_cache.pkl', 'rb'))
test_cas = {sup[k]['CAS'] for k in test_k if k in sup}
trainG = [m for m in pool.values() if m['cas'] not in test_cas]
def ik(smi):
    try: mm = Chem.MolFromSmiles(smi); return Chem.MolToInchiKey(mm) if mm is not None else ''
    except Exception: return ''
pk = [(m['cas'], m.get('smi'), ik(m.get('smi') or '')) for m in trainG]
full = [x for x in pk if x[2] in terp]; sk = [x for x in pk if x[2][:14] in t14]
print(f"[pool GNN] {len(trainG)} de {len(pool)} quedan para entrenar | terpenos por InChIKey: {len(full)} | mismo esqueleto: {len(sk)}")
for x in sk: print('   ', x)
# 5) CoolProp (ancla de la red de Helmholtz)
import CoolProp.CoolProp as CP
cp = []
for f in CP.FluidsList():
    try: cp.append((f, CP.get_fluid_param_string(f, 'INCHIKEY')))
    except Exception: pass
print(f"[CoolProp] fluidos que son terpenos: {[x for x in cp if x[1] in terp or x[1][:14] in t14]}")

# ===== Con la correccion [FUGA] aplicada (mismos filtros que ahora usan realft5.py, modeB.py y modeB_tb.py) =====
print("\n--- DESPUES de la correccion (exclusion tambien por esqueleto, InChIKey[:14]) ---")
T14 = {k[:14] for k in test_k}
train2 = {k for k in keys if k[:14] not in T14}
print(f"[rho/Cp/w] entrenamiento con esqueleto de terpeno: {len({k for k in train2 if k[:14] in t14})}")
ps2 = ps[~ps['inchikey'].isin(test_k) & ~ps['inchikey'].str[:14].isin(T14)]
print(f"[Psat] entrenamiento con esqueleto de terpeno: {ps2['inchikey'].str[:14].isin(t14).sum()} filas")
tb2 = tb[~tb['inchikey'].isin(test_k) & ~tb['inchikey'].astype(str).str[:14].isin(T14)]
print(f"[Yaws Tb] entrenamiento con esqueleto de terpeno: {tb2['inchikey'].astype(str).str[:14].isin(t14).sum()}")
trainG2 = [m for m in trainG if ik(m.get('smi') or '')[:14] not in T14]
print(f"[pool GNN] quedan {len(trainG2)} | con esqueleto de terpeno: {sum(ik(m.get('smi') or '')[:14] in t14 for m in trainG2)}")
# Informativo: otros posibles terpenoides (formulas tipicas) que NO estan en la lista de 54 y siguen en Yaws/pool
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
FORM = {'C10H16', 'C10H18', 'C10H18O', 'C10H16O', 'C10H20O', 'C10H14O', 'C15H24', 'C15H26O', 'C12H20O2'}
def form(smi):
    try: mm = Chem.MolFromSmiles(smi); return CalcMolFormula(mm) if mm is not None else ''
    except Exception: return ''
print(f"[informativo] Yaws (entrenamiento) con formula tipica de terpenoide: {sum(form(s) in FORM for s in tb2['smiles'].astype(str))} de {len(tb2)}")
print(f"[informativo] pool GNN con formula tipica de terpenoide: {sum(form(m.get('smi') or '') in FORM for m in trainG2)} de {len(trainG2)}")
