"""REFRIGERACION-1 (solo lectura): fluidos de refrigeracion por compresion de vapor y verificacion de fuga del modelo COMUN a los dos
casos de aplicacion (refrigeracion y ORC), que se entrena sin la UNION de sus fluidos.
Regla de seleccion (objetiva, sin mirar ningun resultado):
  1) fluido puro de CoolProp (ecuacion de referencia) con designacion de refrigerante ASHRAE en su nombre o en sus alias
     (R..., RC..., RE..., p. ej. R290 = propano, R600a = isobutano, R1270 = propileno, RE170 = dimetil eter);
  2) condensacion subcritica a 40 C con el mismo margen que el ORC: Tc >= 40 + 5 C;
  3) la ecuacion de referencia vale a -10 C: Tmin de CoolProp < -10 C;
  4) SMILES valido, datos de apoyo con Cp de gas ideal (thermoml_support.pkl) y parametros SPT (por 14 caracteres), igual que ORC-1.
Salidas: refrig_fluidos.csv, casos_fluidos.csv (union ORC + refrigeracion, family='casos'), casos_cp_excluir.txt, refrig_fuga.csv."""
import re, pickle, json, numpy as np, pandas as pd, CoolProp.CoolProp as CP
from rdkit import Chem, RDLogger; RDLogger.DisableLog('rdApp.*')
PIDE = ['R134a', 'R1234yf', 'R1234ze(E)', 'R32', 'n-Propane', 'IsoButane', 'R152A']   # pedidos explicitamente (R290 = n-Propane, R600a = IsoButane)
PAT = re.compile(r'^R-?(C|E)?\d{2,4}[A-Za-z]{0,3}(\([EZez]\))?$')
sup = pickle.load(open('thermoml_support.pkl', 'rb'))
spt14 = {r['identifier']['cas'][:14] for r in json.load(open('spt/spt_params.json'))}
tb = pd.read_csv('tb_yaws.csv'); tb['inchikey'] = tb['inchikey'].astype(str); tbd = tb.drop_duplicates('inchikey').set_index('inchikey')['T_K']
rows = []
for f in sorted(CP.FluidsList()):
    try: al = [f] + [a.strip() for a in CP.get_fluid_param_string(f, 'aliases').split(',')]
    except Exception: al = [f]
    ash = [a for a in al if PAT.match(a)]
    if not ash: continue
    ik = CP.get_fluid_param_string(f, 'INCHIKEY'); m = Chem.MolFromInchi(CP.get_fluid_param_string(f, 'INCHI')) if CP.get_fluid_param_string(f, 'INCHI') else None
    smi = Chem.MolToSmiles(m) if m else None; s = sup.get(ik, {})
    try: Tc = CP.PropsSI('Tcrit', f); Tmin = CP.PropsSI('Tmin', f); Tbc = CP.PropsSI('T', 'P', 101325, 'Q', 0, f) if Tc > 300 else np.nan
    except Exception: Tc = Tmin = Tbc = np.nan
    rows.append(dict(inchikey=ik, family='refrig', fluido=f, ashrae=ash[0] if ash[0] != f else (ash[1] if len(ash) > 1 else f), cas=CP.get_fluid_param_string(f, 'CAS'),
                     smiles=smi, en_sup=ik in sup, cp0=('cp0_v' in s), sup_en_coolprop=s.get('en_coolprop'), spt14=ik[:14] in spt14,
                     Tc_C=Tc - 273.15, Tmin_C=Tmin - 273.15, Tb_yaws=tbd.get(ik, np.nan), Tb_coolprop=Tbc, M=CP.PropsSI('molar_mass', f)))
F = pd.DataFrame(rows)
F['c_Tc'] = F['Tc_C'] >= 45.0; F['c_Tmin'] = F['Tmin_C'] < -10.0; F['c_datos'] = F['en_sup'] & F['cp0'] & F['smiles'].notna() & F['spt14']
ok = F['c_Tc'] & F['c_Tmin'] & F['c_datos']
pd.set_option('display.width', 250)
print(F[['fluido', 'ashrae', 'Tc_C', 'Tmin_C', 'en_sup', 'cp0', 'spt14', 'c_Tc', 'c_Tmin', 'c_datos']].round(1).to_string(index=False))
print(f"\ncon designacion ASHRAE: {len(F)} | cumplen: {ok.sum()} | fuera: " + '; '.join(f"{r.fluido} ({'Tc<45C ' if not r.c_Tc else ''}{'Tmin>-10C ' if not r.c_Tmin else ''}{'sin datos/SPT' if not r.c_datos else ''})" for r in F[~ok].itertuples()))
falta = [p for p in PIDE if p not in set(F.loc[ok, 'fluido'])]; assert not falta, f'faltan fluidos pedidos: {falta}'
F = F[ok].drop(columns=['c_Tc', 'c_Tmin', 'c_datos']).reset_index(drop=True); F.to_csv('refrig_fluidos.csv', index=False)
O = pd.read_csv('orc_fluidos.csv')
U = pd.concat([O[['inchikey', 'fluido']].assign(caso='orc'), F[['inchikey', 'fluido']].assign(caso='refrig')]).groupby(['inchikey', 'fluido'])['caso'].agg('+'.join).reset_index()
U['family'] = 'casos'; U.to_csv('casos_fluidos.csv', index=False)
print(f"\nrefrigeracion {len(F)} | ORC {len(O)} | en los dos {(U['caso'] == 'orc+refrig').sum()} | union {len(U)}")
T14 = {k[:14] for k in U['inchikey']}
cpk = {}
for f in CP.FluidsList():
    try: cpk[f] = CP.get_fluid_param_string(f, 'INCHIKEY')
    except Exception: pass
excl = sorted(f for f, k in cpk.items() if k[:14] in T14)
open('casos_cp_excluir.txt', 'w').write(','.join(excl)); print(f"CoolProp a excluir ({len(excl)}): {excl}")
# ---- fuentes de entrenamiento: antes y despues (misma logica que orc_fluidos.py)
ex0 = pd.read_csv('thermoml_clean.csv.gz', low_memory=False)
ex = ex0[ex0['p'].isin(['rho', 'cp', 'w']) & ex0['fase'].isin(['liquido', 'gas', 'fluido'])]
ok_k = {k for k, r in sup.items() if not r['en_coolprop'] and 'rhoc_mol' in r and 'cp0_v' in r and np.isfinite(r.get('M', np.nan)) and all(np.isfinite([r['Tc'], r['Pc'], r['Vc'], r['omega']]))}
ex = ex[ex['inchikey'].isin(ok_k)].copy(); ex = ex[ex['T_K'] / ex['inchikey'].map(lambda k: sup[k]['Tc']) < 0.9]; keys = set(ex['inchikey'])
ps = ex0[(ex0['p'] == 'psat') & (ex0['fase'] == 'liquido') & ex0['inchikey'].isin(sup.keys())]
ps = ps[ps['inchikey'].map(lambda k: isinstance(sup[k].get('smiles'), str))]; ps['Tr0'] = ps['T_K'] / ps['inchikey'].map(lambda k: sup[k].get('Tc', np.nan))
ps = ps[((ps['Tr0'] < 0.9) | ps['Tr0'].isna()) & (ps['value'] > 0.05) & (ps['value'] < 5000)]; psk = set(ps['inchikey'])
pool = pickle.load(open('mols_cache.pkl', 'rb'))
def ikf(smi):
    try: mm = Chem.MolFromSmiles(smi or ''); return Chem.MolToInchiKey(mm) if mm is not None else ''
    except Exception: return ''
poolk = [(m['cas'], ikf(m.get('smi'))) for m in pool.values()]
SKIP = {'Helium', 'Hydrogen', 'ParaHydrogen', 'OrthoHydrogen', 'Deuterium', 'ParaDeuterium', 'OrthoDeuterium', 'Neon', 'Air'}
test_k = set(U['inchikey']); test_cas = {sup[k]['CAS'] for k in test_k}; te_ps_k = psk & test_k
fu = []
for nombre, filtro in [('antes (tuberia sin exclusion)', False), ('despues (FAM=casos, 14 caracteres, CP_EXCL)', True)]:
    if filtro:
        src = {'CoolProp': {k for f, k in cpk.items() if f not in SKIP and f not in excl}, 'rho_cp_w': {k for k in keys if k[:14] not in T14},
               'psat': {k for k in psk if k not in test_k and k[:14] not in T14},
               'Tb_Yaws': {k for k in tb['inchikey'] if k not in (test_k | te_ps_k) and k[:14] not in T14},
               'pool_GNN': {i for c, i in poolk if c not in test_cas and i[:14] not in T14}}
    else:
        src = {'CoolProp': {k for f, k in cpk.items() if f not in SKIP}, 'rho_cp_w': keys, 'psat': psk, 'Tb_Yaws': set(tb['inchikey']), 'pool_GNN': {i for c, i in poolk if i}}
    for s, ks in src.items():
        k14 = {k[:14] for k in ks}
        for grupo, kk in (('refrigeracion', set(F['inchikey'])), ('union', test_k)):
            fu.append(dict(momento=nombre, fuente=s, fluidos=grupo, n=len(kk), mismo_inchikey=sum(k in ks for k in kk), mismo_esqueleto=sum(k[:14] in k14 for k in kk)))
FU = pd.DataFrame(fu); FU.to_csv('refrig_fuga.csv', index=False); print('\n' + FU.to_string(index=False))
n_cp = sum(1 for f in cpk if f not in SKIP); print(f"\nfluidos CoolProp en el preentrenamiento: {n_cp} -> {n_cp - len([f for f in excl if f not in SKIP])}")
