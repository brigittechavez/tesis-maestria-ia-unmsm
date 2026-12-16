"""FASE 1 (solo conteo, no entrena nada): auditoria de fuga por estereoisomeros en la etapa 5 (5 folds, compuestos nuevos).
Reproduce los mismos filtros que realft5.py / modeB.py / modeB_tb.py (modo +Tb: TB=1 PSAT=1 EMB=1) para cada fold 0-4 y cuenta
cuantos compuestos de prueba tienen en el ENTRENAMIENTO el mismo InChIKey (fuga exacta) o el mismo bloque de 14 caracteres
(estereoisomero: la GNN no ve estereoquimica, asi que para ella es la misma molecula), por fuente:
densidad/Cp/w (tr), presion de vapor (tr_ps), Tb de Yaws (tr_tb), pool de constantes criticas de la GNN (mols_cache.pkl) y
fluidos CoolProp (tablas de la etapa 1 y ancla de Helmholtz en todos los afinados).
Salida: auditoria_fuga.csv (por fold y fuente) y auditoria_fuga_detalle.csv (compuesto a compuesto)."""
import pickle, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from rdkit import Chem, RDLogger; RDLogger.DisableLog('rdApp.*')
import CoolProp.CoolProp as CP
sup = pickle.load(open('thermoml_support.pkl', 'rb'))
ex0 = pd.read_csv('thermoml_clean.csv.gz', low_memory=False)
# --- particion de realft5.py (identica)
ex = ex0[ex0['p'].isin(['rho', 'cp', 'w']) & ex0['fase'].isin(['liquido', 'gas', 'fluido'])]
ok_k = sorted(k for k, r in sup.items() if not r['en_coolprop'] and 'rhoc_mol' in r and 'cp0_v' in r and np.isfinite(r.get('M', np.nan))
              and all(np.isfinite([r['Tc'], r['Pc'], r['Vc'], r['omega']])))
ex = ex[ex['inchikey'].isin(ok_k)].copy(); ex['Tr'] = ex['T_K'] / ex['inchikey'].map(lambda k: sup[k]['Tc']); ex = ex[ex['Tr'] < 0.9]
keys = sorted(ex['inchikey'].unique()); rs = np.random.default_rng(42); rs.shuffle(keys)
# --- presion de vapor (filtro de modeB_tb.py)
ps = ex0[(ex0['p'] == 'psat') & (ex0['fase'] == 'liquido') & ex0['inchikey'].isin(sup.keys())]
ps = ps[ps['inchikey'].map(lambda k: isinstance(sup[k].get('smiles'), str))]
ps['Tr0'] = ps['T_K'] / ps['inchikey'].map(lambda k: sup[k].get('Tc', np.nan)); ps = ps[(ps['Tr0'] < 0.9) | ps['Tr0'].isna()]
ps = ps[(ps['value'] > 0.05) & (ps['value'] < 5000)]
ps_keys = set(ps['inchikey'])
tb = pd.read_csv('tb_yaws.csv'); tb['inchikey'] = tb['inchikey'].astype(str)
# --- pool de la GNN con InChIKey calculado desde el SMILES
pool = pickle.load(open('mols_cache.pkl', 'rb'))
def ik(smi):
    try: m = Chem.MolFromSmiles(smi or ''); return Chem.MolToInchiKey(m) if m is not None else ''
    except Exception: return ''
pool_l = [(m['cas'], ik(m.get('smi'))) for m in pool.values()]
# --- fluidos CoolProp usados en la etapa 1 (todos los de FluidsList salvo SKIP de realtest)
SKIP = {'Helium', 'Hydrogen', 'ParaHydrogen', 'OrthoHydrogen', 'Deuterium', 'ParaDeuterium', 'OrthoDeuterium', 'Neon', 'Air'}
cp_keys = set()
for f in CP.FluidsList():
    if f in SKIP: continue
    try: cp_keys.add(CP.get_fluid_param_string(f, 'INCHIKEY'))
    except Exception: pass
cp_keys.discard('')
filas, det = [], []
for FOLD in range(5):
    test_k = set(keys[FOLD::5]); train_k = set(keys) - test_k
    te_ps_k = ps_keys & test_k
    test_all = test_k | te_ps_k                       # te_ps sale de test_k, asi que es lo mismo
    test_cas = {sup[k]['CAS'] for k in test_k}
    src = {'rho_cp_w': train_k, 'psat': ps_keys - test_k,
           'Tb_Yaws': set(tb.loc[~tb['inchikey'].isin(test_k | te_ps_k), 'inchikey']),
           'pool_GNN': {i for c, i in pool_l if c not in test_cas and i},
           'CoolProp': cp_keys}
    s14 = {s: {} for s in src}
    for s, ks in src.items():
        for k in ks: s14[s].setdefault(k[:14], set()).add(k)
    tb_eval = set(tb['inchikey']) & test_k        # calib.py evalua solo los que tienen Tb en Yaws
    for k in sorted(test_k):
        r = dict(fold=FOLD, inchikey=k, smiles=sup[k].get('smiles'), evaluado=k in tb_eval)
        for s in src:
            r[s + '_exacto'] = k in src[s]
            r[s + '_estereo'] = len(s14[s].get(k[:14], set()) - {k}) > 0
        r['alguna_exacta'] = any(r[s + '_exacto'] for s in src); r['algun_estereo'] = any(r[s + '_estereo'] for s in src)
        r['alguna'] = r['alguna_exacta'] or r['algun_estereo']; det.append(r)
D = pd.DataFrame(det); D.to_csv('auditoria_fuga_detalle.csv', index=False)
for FOLD, g in D.groupby('fold'):
    for sub, gg in [('todos', g), ('evaluados (con Tb)', g[g['evaluado']])]:
        r = dict(fold=FOLD, conjunto=sub, compuestos_prueba=len(gg))
        for s in ['rho_cp_w', 'psat', 'Tb_Yaws', 'pool_GNN', 'CoolProp']:
            r[s + '_exacto'] = int(gg[s + '_exacto'].sum()); r[s + '_estereo'] = int(gg[s + '_estereo'].sum())
        r['con_alguna_fuga'] = int(gg['alguna'].sum()); r['pct'] = round(100 * gg['alguna'].mean(), 1); filas.append(r)
T = pd.DataFrame(filas); T.to_csv('auditoria_fuga.csv', index=False)
pd.set_option('display.width', 250); print(T.to_string(index=False))
print('\nCompuestos con fuga (evaluados):')
print(D[D['alguna'] & D['evaluado']][['fold', 'inchikey', 'smiles'] + [c for c in D.columns if c.endswith(('_exacto', '_estereo')) and D.loc[D['alguna'] & D['evaluado'], c].any()]].to_string(index=False))
