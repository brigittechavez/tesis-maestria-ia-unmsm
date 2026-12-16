"""M4 (DSRM iteracion 2, opcion B). Prepara, ANTES de entrenar y sin mirar resultados:
1. Conjunto de validacion de CoolProp. De los 22 halogenados de CoolProp que no son fluidos de los casos se sortean 11 por esqueleto
   (14 caracteres), con numpy default_rng(0) sobre la lista ordenada por InChIKey. Salida m4_validacion_coolprop.csv.
2. m4_fluidos.csv (family = 'm4'): fluidos de los casos (casos_fluidos.csv) + los 11 de validacion + la familia halogenados de
   families.csv (ThermoML, las 127 moleculas de M1 a M3 y el resto de la familia). Es el FAMCSV del control y de M4.
3. m4_cp_excl.txt: nombres CoolProp a excluir del preentrenamiento y del ancla (casos + 11 de validacion).
4. m4val_fluidos.csv (formato de orc_termo.fluidos) y m4_sup_extra.pkl: datos de entrada para EVALUAR los 11 fluidos que no estan en
   thermoml_support.pkl (SMILES desde el InChI de CoolProp, M, Cp de gas ideal de CoolProp). Solo evaluacion, nunca entrenamiento."""
import json, pickle, numpy as np, pandas as pd, CoolProp, CoolProp.CoolProp as CP
from rdkit import Chem
CAND = ['R11', 'R113', 'R114', 'R116', 'R12', 'R123', 'R13', 'R13I1', 'R14', 'R141b', 'R142b', 'R21', 'R23', 'R245ca', 'R41', 'R1132(E)', 'R1132a',
        'n-Perfluorobutane', 'n-Perfluoropentane', 'n-Perfluorohexane', 'Dichloroethane', 'VinylChloride']
ik = {f: CP.get_fluid_param_string(f, 'INCHIKEY') for f in CAND}
cas_ = pd.read_csv('casos_fluidos.csv'); assert not ({v[:14] for v in ik.values()} & set(cas_['inchikey'].str[:14])), 'un candidato es fluido de los casos'
assert len({v[:14] for v in ik.values()}) == len(CAND), 'esqueletos repetidos'
orden = sorted(CAND, key=lambda f: ik[f]); sel = [orden[i] for i in np.random.default_rng(0).permutation(len(orden))[:11]]
sup = pickle.load(open('thermoml_support.pkl', 'rb')); s14 = {k[:14]: k for k in sup}; tb = pd.read_csv('tb_yaws.csv').drop_duplicates('inchikey'); tb14 = dict(zip(tb['inchikey'].str[:14], tb['T_K']))
V = pd.DataFrame(dict(fluido=sorted(sel))); V['inchikey'] = V['fluido'].map(lambda f: s14.get(ik[f][:14], ik[f])); V['en_sup'] = V['inchikey'].isin(sup.keys())
V['Tc_K'] = V['fluido'].map(lambda f: CP.PropsSI('Tcrit', f)); V['Tb_yaws'] = V['inchikey'].str[:14].map(tb14); V['Tb_coolprop'] = V['fluido'].map(lambda f: CP.PropsSI('T', 'P', 101325, 'Q', 0, f))
V.to_csv('m4_validacion_coolprop.csv', index=False)
fam = pd.read_csv('families.csv'); hal = fam[fam['family'] == 'halogenados']['inchikey']
F = pd.DataFrame(dict(inchikey=pd.concat([cas_['inchikey'], V['inchikey'], hal]).drop_duplicates().values)); F['family'] = 'm4'; F.to_csv('m4_fluidos.csv', index=False)
c = json.load(open('cola.json', encoding='utf-8')); excl_casos = [j for j in c if j['id'] == 'casos_preentreno'][0]['env']['CP_EXCL'].split(',')
open('m4_cp_excl.txt', 'w').write(','.join(sorted(set(excl_casos) | set(V['fluido']))))
extra = {}
for _, r in V.iterrows():
    if r['en_sup']: continue
    f = r['fluido']; a = CP.AbstractState('HEOS', f); Ts = np.arange(150.0, 801.0, 10.0); cp0 = []
    for T in Ts:
        try: a.update(CoolProp.DmolarT_INPUTS, 1e-6, T); cp0.append(a.cp0molar())
        except Exception: cp0.append(np.nan)
    m = Chem.MolFromInchi(CP.get_fluid_param_string(f, 'INCHI'))
    extra[r['inchikey']] = dict(smiles=Chem.MolToSmiles(m), en_coolprop=True, M=a.molar_mass(), CAS=CP.get_fluid_param_string(f, 'CAS'), Tc=a.T_critical(), Pc=a.p_critical(),
                                Vc=1 / a.rhomolar_critical(), omega=a.acentric_factor(), rhoc_mol=a.rhomolar_critical(), cp0_T=Ts, cp0_v=np.array(cp0), fuente='CoolProp (solo evaluacion M4)')
pickle.dump(extra, open('m4_sup_extra.pkl', 'wb'))
VF = V.rename(columns={})[['inchikey', 'fluido', 'Tb_yaws', 'Tb_coolprop']].copy(); VF['family'] = 'm4val'; VF.to_csv('m4val_fluidos.csv', index=False)
print('validacion (11):', ', '.join(V['fluido'])); print('entrenamiento (11):', ', '.join(sorted(set(CAND) - set(sel))))
print(f"m4_fluidos.csv: {len(F)} compuestos excluidos (casos {len(cas_)}, validacion CoolProp {len(V)}, halogenados ThermoML {len(hal)}); CP_EXCL {len(open('m4_cp_excl.txt').read().split(','))} nombres; extra {len(extra)}")
