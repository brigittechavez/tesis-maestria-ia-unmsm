"""ORC-2 y ORC-3 para la referencia (CoolProp) y para SPT-PC-SAFT + Tb. Salidas orc_props_ref.csv, orc_props_spt.csv,
orc_ciclo_ref.csv, orc_ciclo_spt.csv. Uso: python orc_ref_spt.py [nombre_fluido ...] (sin argumentos = los 30)."""
import sys, pickle, time, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from orc_termo import *
sup = pickle.load(open('thermoml_support.pkl', 'rb')); F = fluidos()
if len(sys.argv) > 1: F = F[F['fluido'].isin(sys.argv[1:])]
P, C = {'ref': [], 'spt': []}, {'ref': [], 'spt': []}; esc = []; t0 = time.time()
for _, fl in F.iterrows():
    ref = RefEOS(fl['fluido']); gi = GasIdeal(sup[fl['inchikey']])
    spt = SptEOS(fl['inchikey'], fl['Tb'], gi, ref.M); esc.append(dict(fluido=fl['fluido'], escala_eps=spt.escala, clave_spt=spt.key))
    for nom, e in (('ref', ref), ('spt', spt)):
        P[nom].append(propiedades(e, fl, ref)); C[nom].append(ciclo(e, fl, ref))
    print(f"{fl['fluido']:14s} listo ({time.time()-t0:.0f}s) | escala eps/k SPT {spt.escala:.4f}", flush=True)
suf = '' if len(sys.argv) == 1 else '_prueba'
for nom in ('ref', 'spt'):
    pd.concat(P[nom]).to_csv(f'orc_props_{nom}{suf}.csv', index=False); pd.concat(C[nom]).to_csv(f'orc_ciclo_{nom}{suf}.csv', index=False)
pd.DataFrame(esc).to_csv(f'orc_spt_escala{suf}.csv', index=False)
