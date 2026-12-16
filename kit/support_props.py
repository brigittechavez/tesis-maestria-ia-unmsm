"""Etapa 2: datos de apoyo por compuesto: CAS, Tc, Pc, Vc (-> rho_c), omega, M, y Cp de gas ideal (cp0) como funcion de T.
Fuentes: paquetes `chemicals` (bases IUPAC/Yaws/CRC/DIPPR publicas) y `thermo` (correlaciones de Cp gas ideal)."""
import pandas as pd, numpy as np, pickle, warnings; warnings.filterwarnings('ignore')
from chemicals.identifiers import search_chemical
import chemicals.critical as cc
from chemicals.acentric import omega as omega_lookup
from thermo import HeatCapacityGas
from rdkit import Chem, RDLogger; RDLogger.DisableLog('rdApp.*')
from rdkit.Chem import Descriptors
import CoolProp.CoolProp as CP
d = pd.read_csv('thermoml_clean.csv.gz', usecols=['inchikey', 'smiles'], low_memory=False).drop_duplicates('inchikey')
cp_ik = set()
for f in CP.FluidsList():
    try: cp_ik.add(CP.get_fluid_param_string(f, 'INCHIKEY').replace('InChIKey=', ''))
    except Exception: pass
out = {}; stats = dict(total=len(d), cas=0, crit=0, cp0=0)
for k, smi in d.values:
    rec = dict(smiles=smi, en_coolprop=k in cp_ik)
    try: rec['M'] = Descriptors.MolWt(Chem.MolFromSmiles(smi)) / 1000
    except Exception: rec['M'] = np.nan
    cas = None
    for q in ('InChIKey=' + k, smi):
        try: cas = search_chemical(q).CASs; break
        except Exception: pass
    rec['CAS'] = cas
    if cas:
        stats['cas'] += 1
        try: rec['Tc'], rec['Pc'], rec['Vc'], rec['omega'] = cc.Tc(cas), cc.Pc(cas), cc.Vc(cas), omega_lookup(cas)
        except Exception: pass
        if all(rec.get(x) not in (None, np.nan) for x in ('Tc', 'Pc', 'Vc', 'omega')):
            stats['crit'] += 1; rec['rhoc_mol'] = 1 / rec['Vc']
        try:
            hc = HeatCapacityGas(CASRN=cas)
            if hc.method is not None:
                Ts = np.linspace(100, 1500, 57); vals = [hc.T_dependent_property(t) for t in Ts]
                rec['cp0_T'], rec['cp0_v'] = Ts, np.array([v if v is not None else np.nan for v in vals], float)
                if np.isfinite(rec['cp0_v']).sum() > 5: stats['cp0'] += 1
        except Exception: pass
    out[k] = rec
pickle.dump(out, open('thermoml_support.pkl', 'wb'))
print("=== DATOS DE APOYO ===")
print(f"  compuestos: {stats['total']} | con CAS: {stats['cas']} | con Tc, Pc, Vc, omega: {stats['crit']} | con Cp gas ideal: {stats['cp0']}")
full = [k for k, r in out.items() if 'rhoc_mol' in r and 'cp0_v' in r]
print(f"  listos para el Modo A (todo lo necesario): {len(full)}  | de ellos SIN tablas CoolProp: {sum(not out[k]['en_coolprop'] for k in full)}")
print("FIN APOYO")
