"""FASE ORC-1 (solo lectura): fluidos ORC con ecuacion de referencia en CoolProp, SMILES valido y datos de apoyo, y verificacion de
que ninguno (ni otro con sus mismos 14 caracteres de InChIKey) entra al entrenamiento del modelo ORC, ANTES (tuberia normal) y
DESPUES (con FAMCSV=orc_fluidos.csv FAM=orc y CP_EXCL = fluidos CoolProp con esos 14 caracteres).
Fuentes revisadas: tablas CoolProp (preentrenamiento realtest y ancla de Helmholtz), densidad/Cp/w (tr), presion de vapor (tr_ps),
Tb de Yaws (tr_tb) y pool de constantes criticas de la GNN.
Salidas: orc_fluidos.csv (inchikey, family='orc', datos del fluido), orc_cp_excluir.txt (nombres CoolProp a sacar), orc_fuga.csv."""
import pickle, json, numpy as np, pandas as pd, CoolProp.CoolProp as CP
from rdkit import Chem, RDLogger; RDLogger.DisableLog('rdApp.*')
FLUIDOS = ['n-Propane', 'IsoButane', 'n-Butane', 'Isopentane', 'n-Pentane', 'Cyclopentane', 'n-Hexane', 'Isohexane', 'Toluene',
           '1-Butene', 'IsoButene', 'trans-2-Butene', 'cis-2-Butene',
           'R134a', 'R152A', 'R227EA', 'R236FA', 'R236EA', 'R245fa', 'R365MFC', 'R1234yf', 'R1234ze(E)', 'R1234ze(Z)', 'R1233zd(E)',
           'R1336mzz(Z)', 'R1336mzz(E)', 'R1224YDZ', 'RC318', 'Novec649', 'MM']
sup = pickle.load(open('thermoml_support.pkl', 'rb'))
spt = {r['identifier']['cas']: r for r in json.load(open('spt/spt_params.json'))}; spt14 = {k[:14] for k in spt}   # el campo 'cas' guarda el InChIKey
tb = pd.read_csv('tb_yaws.csv'); tb['inchikey'] = tb['inchikey'].astype(str); tbd = tb.drop_duplicates('inchikey').set_index('inchikey')['T_K']
rows = []
for f in FLUIDOS:
    ik = CP.get_fluid_param_string(f, 'INCHIKEY'); m = Chem.MolFromInchi(CP.get_fluid_param_string(f, 'INCHI')); smi = Chem.MolToSmiles(m) if m else None
    s = sup.get(ik, {})
    rows.append(dict(inchikey=ik, family='orc', fluido=f, cas=CP.get_fluid_param_string(f, 'CAS'), smiles=smi, en_sup=ik in sup, cp0=('cp0_v' in s),
                     sup_en_coolprop=s.get('en_coolprop'), spt=ik in spt, spt14=ik[:14] in spt14, Tc_C=CP.PropsSI('Tcrit', f) - 273.15,
                     Tb_yaws=tbd.get(ik, np.nan), Tb_coolprop=CP.PropsSI('T', 'P', 101325, 'Q', 0, f), M=CP.PropsSI('molar_mass', f)))
F = pd.DataFrame(rows)
ok = F['en_sup'] & F['cp0'] & F['smiles'].notna() & F['spt14']
print(F[['fluido', 'inchikey', 'smiles', 'en_sup', 'cp0', 'sup_en_coolprop', 'spt', 'spt14', 'Tc_C', 'Tb_yaws', 'Tb_coolprop']].to_string(index=False))
print(f"\nfluidos que cumplen (CoolProp + SMILES + datos de apoyo + SPT): {ok.sum()} de {len(F)}; fuera: {list(F.loc[~ok, 'fluido'])}")
F = F[ok].reset_index(drop=True); F.to_csv('orc_fluidos.csv', index=False)
T14 = {k[:14] for k in F['inchikey']}
# fluidos CoolProp a sacar del preentrenamiento (mismos 14 caracteres que un fluido ORC)
cpk = {}
for f in CP.FluidsList():
    try: cpk[f] = CP.get_fluid_param_string(f, 'INCHIKEY')
    except Exception: pass
excl = sorted(f for f, k in cpk.items() if k[:14] in T14)
open('orc_cp_excluir.txt', 'w').write(','.join(excl)); print(f"\nCoolProp a excluir ({len(excl)}): {excl}")
# ---- fuentes de entrenamiento: antes y despues
ex0 = pd.read_csv('thermoml_clean.csv.gz', low_memory=False)
ex = ex0[ex0['p'].isin(['rho', 'cp', 'w']) & ex0['fase'].isin(['liquido', 'gas', 'fluido'])]
ok_k = {k for k, r in sup.items() if not r['en_coolprop'] and 'rhoc_mol' in r and 'cp0_v' in r and np.isfinite(r.get('M', np.nan)) and all(np.isfinite([r['Tc'], r['Pc'], r['Vc'], r['omega']]))}
ex = ex[ex['inchikey'].isin(ok_k)].copy(); ex = ex[ex['T_K'] / ex['inchikey'].map(lambda k: sup[k]['Tc']) < 0.9]; keys = set(ex['inchikey'])
ps = ex0[(ex0['p'] == 'psat') & (ex0['fase'] == 'liquido') & ex0['inchikey'].isin(sup.keys())]
ps = ps[ps['inchikey'].map(lambda k: isinstance(sup[k].get('smiles'), str))]; ps['Tr0'] = ps['T_K'] / ps['inchikey'].map(lambda k: sup[k].get('Tc', np.nan))
ps = ps[((ps['Tr0'] < 0.9) | ps['Tr0'].isna()) & (ps['value'] > 0.05) & (ps['value'] < 5000)]; psk = set(ps['inchikey'])
pool = pickle.load(open('mols_cache.pkl', 'rb'))
def ik(smi):
    try: mm = Chem.MolFromSmiles(smi or ''); return Chem.MolToInchiKey(mm) if mm is not None else ''
    except Exception: return ''
poolk = [(m['cas'], ik(m.get('smi'))) for m in pool.values()]
SKIP = {'Helium', 'Hydrogen', 'ParaHydrogen', 'OrthoHydrogen', 'Deuterium', 'ParaDeuterium', 'OrthoDeuterium', 'Neon', 'Air'}
test_k = set(F['inchikey']); test_cas = {sup[k]['CAS'] for k in test_k}
te_ps_k = psk & test_k
fu = []
for nombre, filtro in [('antes (tuberia sin exclusion)', False), ('despues (FAM=orc, 14 caracteres, CP_EXCL)', True)]:
    if filtro:
        src = {'CoolProp': {k for f, k in cpk.items() if f not in SKIP and f not in excl}, 'rho_cp_w': {k for k in keys if k[:14] not in T14},
               'psat': {k for k in psk if k not in test_k and k[:14] not in T14},
               'Tb_Yaws': {k for k in tb['inchikey'] if k not in (test_k | te_ps_k) and k[:14] not in T14},
               'pool_GNN': {i for c, i in poolk if c not in test_cas and i[:14] not in T14}}
    else:   # lo que veria el modelo si se entrenara con la tuberia normal (p. ej. los folds de la etapa 5) sin sacar estos fluidos
        src = {'CoolProp': {k for f, k in cpk.items() if f not in SKIP}, 'rho_cp_w': keys, 'psat': psk, 'Tb_Yaws': set(tb['inchikey']), 'pool_GNN': {i for c, i in poolk if i}}
    for s, ks in src.items():
        k14 = {k[:14] for k in ks}
        fu.append(dict(momento=nombre, fuente=s, fluidos_mismo_inchikey=sum(k in ks for k in test_k), fluidos_mismo_esqueleto=sum(k[:14] in k14 for k in test_k)))
FU = pd.DataFrame(fu); FU.to_csv('orc_fuga.csv', index=False); print('\n' + FU.to_string(index=False))
