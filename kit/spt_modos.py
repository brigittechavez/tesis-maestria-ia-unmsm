"""FASE 3: SPT-PC-SAFT recibe EL MISMO dato que nuestro modelo en cada modo de calib_modos.py y se calibra con UN numero por compuesto:
  tb    : escala de eps/k con el punto de ebullicion (igual que spt_tb.py)
  rho1  : escala de sigma con la misma medicion de densidad
  psat1 : escala de eps/k con la misma medicion de presion de vapor
Se evalua en las MISMAS filas que nuestro modelo (modos_{modo}_{psat|rcw}_f{F}.csv.gz). Salidas: spt_modos_f{F}.csv.gz (fila a fila, con
e_ours y e_spt) y spt_modos_curva_f{F}.csv.gz (presion de vapor de 50 a 80 C). Uso: python spt_modos.py FOLD"""
import sys, os, json, tempfile, numpy as np, pandas as pd, pickle, warnings; warnings.filterwarnings('ignore')
import si_units as si
from feos import Parameters, IdentifierOption, EquationOfState, State, Contributions, PhaseEquilibrium
R = 8.314462618; F = int(sys.argv[1])
recs = {r['identifier']['cas']: r for r in json.load(open('spt/spt_params.json'))}; ik14 = {k[:14]: k for k in recs}
sup = pickle.load(open('thermoml_support.pkl', 'rb')); tbd = pd.read_csv('tb_yaws.csv').drop_duplicates('inchikey').set_index('inchikey')['T_K']
def cp0_at(r, T): m = np.isfinite(r['cp0_v']); return np.interp(T, r['cp0_T'][m], r['cp0_v'][m])
tmp = tempfile.mkdtemp()
def eos_for(key, se=1.0, ss=1.0):
    r = dict(recs[key]); r['epsilon_k'] = r['epsilon_k'] * se; r['sigma'] = r['sigma'] * ss; p = os.path.join(tmp, 'p.json'); json.dump([r], open(p, 'w'))
    return EquationOfState.pcsaft(Parameters.from_json([key], p, identifier_option=IdentifierOption.Cas))
def psat(e, T): return PhaseEquilibrium.pure(e, T * si.KELVIN).liquid.pressure() / (1000 * si.PASCAL)
def rho_tp(e, T, P): return State(e, temperature=T * si.KELVIN, pressure=P * 1000 * si.PASCAL, density_initialization='liquid').mass_density() / (si.KILOGRAM / si.METER ** 3)
def props(e, x, r):      # igual que spt_tb.py
    if x['p'] == 'psat': return psat(e, x['T_K'])
    st = State(e, temperature=x['T_K'] * si.KELVIN, pressure=x['P_kPa'] * 1000 * si.PASCAL, density_initialization='liquid')
    if x['p'] == 'rho': return st.mass_density() / (si.KILOGRAM / si.METER ** 3)
    c0 = cp0_at(r, x['T_K']); U = si.JOULE / si.MOL / si.KELVIN
    Cp = c0 + st.molar_isobaric_heat_capacity(Contributions.Residual) / U; Cv = c0 - R + st.molar_isochoric_heat_capacity(Contributions.Residual) / U
    return Cp if x['p'] == 'cp' else np.sqrt(Cp / Cv * (st.dp_drho() / (si.JOULE / si.MOL)) / r['M'])
def cal_tb(key, Tb):
    s = 1.0
    for _ in range(6): s = s * Tb / (PhaseEquilibrium.pure(eos_for(key, s), 101325 * si.PASCAL).liquid.temperature / si.KELVIN)
    return dict(se=s)
def cal_rho(key, T, P, rho):
    s = 1.0
    for _ in range(10): s = s * (rho_tp(eos_for(key, 1.0, s), T, P) / rho) ** (1 / 3)
    return dict(ss=s)
def cal_psat(key, T, P):
    s0, s1 = 1.0, 1.01; f0 = np.log(psat(eos_for(key, s0), T) / P); f1 = np.log(psat(eos_for(key, s1), T) / P)
    for _ in range(12):
        if abs(f1) < 1e-10 or f1 == f0: break
        s0, s1, f0 = s1, s1 - f1 * (s1 - s0) / (f1 - f0), f1; f1 = np.log(psat(eos_for(key, s1), T) / P)
    return dict(se=s1)
cal = pd.read_csv(f'modos_calib_f{F}.csv'); out, cur, esc = [], [], []
for modo in ('tb', 'rho1', 'psat1'):
    d = pd.concat([pd.read_csv(f'modos_{modo}_psat_f{F}.csv.gz', low_memory=False).assign(p='psat'), pd.read_csv(f'modos_{modo}_rcw_f{F}.csv.gz', low_memory=False)], ignore_index=True)
    cu = pd.read_csv(f'modos_{modo}_curva_f{F}.csv.gz'); cm = cal[cal['modo'] == modo].set_index('inchikey'); E = {}
    for k in sorted(set(d['inchikey']) | set(cu['inchikey'])):
        key = k if k in recs else ik14.get(str(k)[:14])
        if key is None or k not in cm.index: continue
        try:
            c = cm.loc[k]
            par = cal_tb(key, float(tbd[k])) if modo == 'tb' else (cal_rho(key, c['T_K'], c['P_kPa'], c['valor']) if modo == 'rho1' else cal_psat(key, c['T_K'], c['valor']))
            E[k] = eos_for(key, par.get('se', 1.0), par.get('ss', 1.0)); esc.append(dict(modo=modo, inchikey=k, **par))
        except Exception: pass
    v = []
    for _, x in d.iterrows():
        try: v.append(float(props(E[x['inchikey']], x, sup.get(x['inchikey'], {'M': np.nan}))) if x['inchikey'] in E else np.nan)
        except Exception: v.append(np.nan)
    d['v_spt'] = v; d['e_spt'] = (d['v_spt'] - d['value']).abs() / d['value'] * 100; d = d.rename(columns={'e': 'e_ours'}); d['modo'] = modo; out.append(d)
    cv = []
    for _, x in cu.iterrows():
        try: cv.append(psat(E[x['inchikey']], x['T_K']) if x['inchikey'] in E else np.nan)
        except Exception: cv.append(np.nan)
    cu['spt'] = cv; cu['modo'] = modo; cur.append(cu)
    g = d.dropna(subset=['e_ours', 'e_spt'])
    print(f"modo {modo}: " + ' | '.join(f"{p} n={g[g['p']==p]['inchikey'].nunique()} nuestra {g[g['p']==p].groupby('inchikey')['e_ours'].median().median():.2f}% SPT {g[g['p']==p].groupby('inchikey')['e_spt'].median().median():.2f}%" for p in ('psat', 'rho', 'cp', 'w')), flush=True)
pd.concat(out, ignore_index=True).to_csv(f'spt_modos_f{F}.csv.gz', index=False); pd.concat(cur, ignore_index=True).to_csv(f'spt_modos_curva_f{F}.csv.gz', index=False)
pd.DataFrame(esc).to_csv(f'spt_modos_escala_f{F}.csv', index=False)
