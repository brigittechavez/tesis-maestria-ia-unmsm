"""REFRIGERACION: ciclo y propiedades para la referencia (CoolProp) y SPT-PC-SAFT + Tb. Salidas refrig_ciclo_{ref,spt}.csv,
refrig_props_{ref,spt}.csv, refrig_spt_escala.csv. Uso: python refrig_ref_spt.py [fluido ...] (sin argumentos = los de refrig_fluidos.csv; con
argumentos = prueba, sufijo _prueba)."""
import sys, pickle, time, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from orc_termo import *
sup = pickle.load(open('thermoml_support.pkl', 'rb')); F = fluidos('refrig_fluidos.csv')
if len(sys.argv) > 1: F = F[F['fluido'].isin(sys.argv[1:])]
P, C = {'ref': [], 'spt': []}, {'ref': [], 'spt': []}; esc = []; t0 = time.time()
for _, fl in F.iterrows():
    ref = RefEOS(fl['fluido']); gi = GasIdeal(sup[fl['inchikey']])
    spt = SptEOS(fl['inchikey'], fl['Tb'], gi, ref.M); esc.append(dict(fluido=fl['fluido'], escala_eps=spt.escala, clave_spt=spt.key))
    for nom, e in (('ref', ref), ('spt', spt)):
        P[nom].append(propiedades_refrig(e, fl)); C[nom].append(ciclo_refrig(e, fl, ref))
    print(f"{fl['fluido']:14s} listo ({time.time()-t0:.0f}s) | escala eps/k SPT {spt.escala:.4f}", flush=True)
suf = '' if len(sys.argv) == 1 else '_prueba'
for nom in ('ref', 'spt'):
    pd.concat(P[nom]).to_csv(f'refrig_props_{nom}{suf}.csv', index=False); pd.concat(C[nom]).to_csv(f'refrig_ciclo_{nom}{suf}.csv', index=False)
pd.DataFrame(esc).to_csv(f'refrig_spt_escala{suf}.csv', index=False)
