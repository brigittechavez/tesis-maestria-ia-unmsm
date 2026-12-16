"""REFRIGERACION V2 (DSRM iteracion 2): SPT-PC-SAFT con LOS MISMOS datos que el modelo en el modo elegido (MODO_CAL).
  tb : escala de eps/k con Tb (identico a refrig_ref_spt.py)
  m1, m2 : escalas de eps/k y de m con Tb y el segundo punto que uso el modelo (refrig_segundo_dato_f{FOLD}{SUFIJO}.csv, el de la semilla FOLD;
           el punto no depende de la semilla). Mismo ajuste que spt_m12.py. Fluidos sin segundo dato quedan en +Tb.
Ciclo y propiedades con orc_termo.py (sin cambios). Uso: MODO_CAL=m1 SUFIJO=_v2 python refrig_spt_v2.py FOLD
Salidas refrig_props_spt{SUFIJO}.csv, refrig_ciclo_spt{SUFIJO}.csv, refrig_spt_escala{SUFIJO}.csv"""
import os, sys, json, pickle, time, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from scipy.optimize import least_squares
from orc_termo import *
MODO_CAL = os.environ.get('MODO_CAL', 'tb'); SUFIJO = os.environ.get('SUFIJO', '_v2'); FOLD = sys.argv[1]
sup = pickle.load(open('thermoml_support.pkl', 'rb')); F = fluidos('refrig_fluidos.csv')
P2 = pd.read_csv(f'refrig_segundo_dato_f{FOLD}{SUFIJO}.csv').set_index('inchikey') if MODO_CAL != 'tb' else pd.DataFrame()
class SptEOS2(SptEOS):
    def __init__(s, inchikey, Tb, gi, M):
        super().__init__(inchikey, Tb, gi, M); s.escala_m = 1.0; s.residuo = np.nan
        if inchikey in P2.index:
            si = s.si; T2, Pv = float(P2.loc[inchikey, 'T_K']), float(P2.loc[inchikey, 'value'])
            def eos2(se, sm):
                r = dict(s.rec); r['epsilon_k'] = r['epsilon_k'] * se; r['m'] = r['m'] * sm; p = os.path.join(s.tmp, 'p2.json'); json.dump([r], open(p, 'w'))
                from feos import Parameters, IdentifierOption, EquationOfState
                return EquationOfState.pcsaft(Parameters.from_json([s.key], p, identifier_option=IdentifierOption.Cas))
            ps = lambda e, T: s.PE.pure(e, T * si.KELVIN).liquid.pressure() / (1000 * si.PASCAL)
            def res(x):
                try: e = eos2(np.exp(x[0]), np.exp(x[1])); return [np.log(ps(e, Tb) / 101.325), np.log(ps(e, T2) / Pv)]
                except Exception: return [10.0, 10.0]
            o = least_squares(res, [np.log(s.escala), 0.0], bounds=([-1, -1], [1, 1]), xtol=1e-12, ftol=1e-12)
            s.escala, s.escala_m, s.residuo = float(np.exp(o.x[0])), float(np.exp(o.x[1])), float(np.max(np.abs(o.fun)))
            s.e = eos2(s.escala, s.escala_m)
P, C, esc = [], [], []; t0 = time.time()
for _, fl in F.iterrows():
    ref = RefEOS(fl['fluido']); gi = GasIdeal(sup[fl['inchikey']]); spt = SptEOS2(fl['inchikey'], fl['Tb'], gi, ref.M)
    esc.append(dict(fluido=fl['fluido'], escala_eps=spt.escala, escala_m=spt.escala_m, residuo=spt.residuo, clave_spt=spt.key))
    P.append(propiedades_refrig(spt, fl)); C.append(ciclo_refrig(spt, fl, ref))
    print(f"{fl['fluido']:14s} listo ({time.time()-t0:.0f}s) | eps/k {spt.escala:.4f} m {spt.escala_m:.4f}", flush=True)
pd.concat(P).to_csv(f'refrig_props_spt{SUFIJO}.csv', index=False); pd.concat(C).to_csv(f'refrig_ciclo_spt{SUFIJO}.csv', index=False)
pd.DataFrame(esc).to_csv(f'refrig_spt_escala{SUFIJO}.csv', index=False); print('FIN')
