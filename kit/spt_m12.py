"""DSRM iteracion 2: SPT-PC-SAFT recibe LOS MISMOS datos que el modelo en cada modo de calib_m12.py.
  tb : escala de eps/k con Tb (igual que spt_tb.py)
  m1 : escalas de eps/k y de m con Tb y el punto del factor acentrico (T = 0,7 Tc_tab, P = Pc_tab 10^(-1-omega))
  m2 : escalas de eps/k y de m con Tb y la misma medicion de presion de vapor (la mas cercana a Tr = 0,8)
Compuestos con un solo dato quedan con la escala de eps/k (igual que el modelo). Se evalua en las MISMAS filas que el modelo
(m12_{modo}_{psat|rcw|dhvap}_f{F}.csv.gz) y la entalpia de vaporizacion (residual del vapor menos la del liquido en la saturacion).
Uso: python spt_m12.py FOLD. Salidas spt_m12_f{F}.csv.gz (fila a fila) y spt_m12_escala_f{F}.csv"""
import sys, os, json, tempfile, numpy as np, pandas as pd, pickle, warnings; warnings.filterwarnings('ignore')
import si_units as si
from feos import Parameters, IdentifierOption, EquationOfState, State, Contributions, PhaseEquilibrium
from scipy.optimize import least_squares
R = 8.314462618; F = int(sys.argv[1])
recs = {r['identifier']['cas']: r for r in json.load(open('spt/spt_params.json'))}; ik14 = {k[:14]: k for k in recs}
sup = pickle.load(open('thermoml_support.pkl', 'rb')); tbd = pd.read_csv('tb_yaws.csv').drop_duplicates('inchikey').set_index('inchikey')['T_K']
def cp0_at(r, T): m = np.isfinite(r['cp0_v']); return np.interp(T, r['cp0_T'][m], r['cp0_v'][m])
tmp = tempfile.mkdtemp()
def eos_for(key, se=1.0, sm=1.0):
    r = dict(recs[key]); r['epsilon_k'] = r['epsilon_k'] * se; r['m'] = r['m'] * sm; p = os.path.join(tmp, 'p.json'); json.dump([r], open(p, 'w'))
    return EquationOfState.pcsaft(Parameters.from_json([key], p, identifier_option=IdentifierOption.Cas))
def psat(e, T): return PhaseEquilibrium.pure(e, T * si.KELVIN).liquid.pressure() / (1000 * si.PASCAL)
def props(e, x, r):      # igual que spt_tb.py
    if x['p'] == 'psat': return psat(e, x['T_K'])
    st = State(e, temperature=x['T_K'] * si.KELVIN, pressure=x['P_kPa'] * 1000 * si.PASCAL, density_initialization='liquid')
    if x['p'] == 'rho': return st.mass_density() / (si.KILOGRAM / si.METER ** 3)
    c0 = cp0_at(r, x['T_K']); U = si.JOULE / si.MOL / si.KELVIN
    Cp = c0 + st.molar_isobaric_heat_capacity(Contributions.Residual) / U; Cv = c0 - R + st.molar_isochoric_heat_capacity(Contributions.Residual) / U
    return Cp if x['p'] == 'cp' else np.sqrt(Cp / Cv * (st.dp_drho() / (si.JOULE / si.MOL)) / r['M'])
def dhvap(e, T):
    pe = PhaseEquilibrium.pure(e, T * si.KELVIN); U = si.JOULE / si.MOL
    return (pe.vapor.molar_enthalpy(Contributions.Residual) - pe.liquid.molar_enthalpy(Contributions.Residual)) / U
def cal_tb(key, Tb):
    s = 1.0
    for _ in range(6): s = s * Tb / (PhaseEquilibrium.pure(eos_for(key, s), 101325 * si.PASCAL).liquid.temperature / si.KELVIN)
    return s
def cal_dos(key, Tb, T2, P2, se0):
    def res(x):
        try: e = eos_for(key, np.exp(x[0]), np.exp(x[1])); return [np.log(psat(e, Tb) / 101.325), np.log(psat(e, T2) / P2)]
        except Exception: return [10.0, 10.0]
    s = least_squares(res, [np.log(se0), 0.0], bounds=([-1, -1], [1, 1]), xtol=1e-12, ftol=1e-12)
    return float(np.exp(s.x[0])), float(np.exp(s.x[1])), float(np.max(np.abs(s.fun)))
P1 = pd.read_csv(f'm12_punto_m1_f{F}.csv').set_index('inchikey'); P2 = pd.read_csv(f'm12_punto_m2_f{F}.csv').set_index('inchikey')
out, esc = [], []
for modo in ('tb', 'm1', 'm2'):
    d = pd.concat([pd.read_csv(f'm12_{modo}_psat_f{F}.csv.gz', low_memory=False).assign(p='psat'), pd.read_csv(f'm12_{modo}_rcw_f{F}.csv.gz', low_memory=False)], ignore_index=True)
    dh = pd.read_csv(f'm12_{modo}_dhvap_f{F}.csv.gz') if os.path.getsize(f'm12_{modo}_dhvap_f{F}.csv.gz') > 5 else pd.DataFrame(columns=['inchikey', 'punto', 'T_K'])
    E = {}
    for k in sorted(set(d['inchikey']) | set(dh['inchikey'])):
        key = k if k in recs else ik14.get(str(k)[:14])
        if key is None or k not in tbd.index: continue
        try:
            se = cal_tb(key, float(tbd[k])); sm = 1.0; err = np.nan; P = P1 if modo == 'm1' else (P2 if modo == 'm2' else None)
            if P is not None and k in P.index: se, sm, err = cal_dos(key, float(tbd[k]), float(P.loc[k, 'T_K']), float(P.loc[k, 'value']), se)
            E[k] = eos_for(key, se, sm); esc.append(dict(modo=modo, inchikey=k, escala_eps=se, escala_m=sm, residuo_ajuste=err))
        except Exception: pass
    v = []
    for _, x in d.iterrows():
        try: v.append(float(props(E[x['inchikey']], x, sup.get(x['inchikey'], {'M': np.nan}))) if x['inchikey'] in E else np.nan)
        except Exception: v.append(np.nan)
    d['v_spt'] = v; d['e_spt'] = (d['v_spt'] - d['value']).abs() / d['value'] * 100; d = d.rename(columns={'e': 'e_ours'}); d['modo'] = modo
    hv = []
    for _, x in dh.iterrows():
        try: hv.append(float(dhvap(E[x['inchikey']], x['T_K'])) if x['inchikey'] in E else np.nan)
        except Exception: hv.append(np.nan)
    dh = dh.assign(dhvap_spt=hv, modo=modo, p='dhvap'); out += [d, dh]
    g = d.dropna(subset=['e_ours', 'e_spt'])
    print(f"modo {modo}: " + ' | '.join(f"{p} n={g[g['p']==p]['inchikey'].nunique()} modelo {g[g['p']==p].groupby('inchikey')['e_ours'].median().median():.2f}% SPT {g[g['p']==p].groupby('inchikey')['e_spt'].median().median():.2f}%" for p in ('psat', 'rho', 'cp', 'w')), flush=True)
pd.concat(out, ignore_index=True).to_csv(f'spt_m12_f{F}.csv.gz', index=False); pd.DataFrame(esc).to_csv(f'spt_m12_escala_f{F}.csv', index=False)
print('FIN')
