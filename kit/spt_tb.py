"""CONTROL JUSTO del 'modo un dato': SPT-PC-SAFT recibe EL MISMO dato (punto de ebullicion normal, Yaws) y se calibra
con UN numero por compuesto (escala de energia eps/k, el equivalente de nuestra escala de temperatura).
Mismas moleculas, mismas mediciones que calib_tb_*_f{F}.csv.gz."""
import sys, os, json, tempfile, numpy as np, pandas as pd, pickle, warnings; warnings.filterwarnings('ignore')
try:
    import si_units as si
    from feos import Parameters, IdentifierOption, EquationOfState, State, Contributions, PhaseEquilibrium
except ImportError as _ex:   # [SAC] Windows (Smart App Control) bloquea la DLL de si_units: no se calcula SPT, se deja constancia y se sale sin error
    if 'DLL load failed' not in str(_ex): raise
    _f = '_'.join(sys.argv[1:]) or '0'; open(f'spt_pendiente_{_f}.txt', 'w', encoding='utf-8').write(f'SPT sin calcular (bloqueo de Windows): {_ex}' + chr(10))
    print(f'SPT SIN CALCULAR para {_f}: {_ex}', flush=True); sys.exit(0)
R = 8.314462618
folds = [int(f) for f in sys.argv[1:]] or [0]
recs = {r['identifier']['cas']: r for r in json.load(open('spt/spt_params.json'))}; ik14 = {k[:14]: k for k in recs}
sup = pickle.load(open('thermoml_support.pkl', 'rb')); tb = pd.read_csv('tb_yaws.csv').drop_duplicates('inchikey').set_index('inchikey')['T_K']
def cp0_at(r, T): m = np.isfinite(r['cp0_v']); return np.interp(T, r['cp0_T'][m], r['cp0_v'][m])
tmp = tempfile.mkdtemp()
def eos_for(key, s=1.0):
    r = dict(recs[key]); r['epsilon_k'] = r['epsilon_k'] * s; p = os.path.join(tmp, 'p.json'); json.dump([r], open(p, 'w'))
    return EquationOfState.pcsaft(Parameters.from_json([key], p, identifier_option=IdentifierOption.Cas))
def tboil(e):
    return PhaseEquilibrium.pure(e, 101325 * si.PASCAL).liquid.temperature / si.KELVIN
def calib(key, Tb):
    s = 1.0
    for _ in range(6):
        s = s * Tb / tboil(eos_for(key, s))
    return s
def props(e, x, r):
    if x['p'] == 'psat': return PhaseEquilibrium.pure(e, x['T_K'] * si.KELVIN).liquid.pressure() / (1000 * si.PASCAL)
    st = State(e, temperature=x['T_K'] * si.KELVIN, pressure=x['P_kPa'] * 1000 * si.PASCAL, density_initialization='liquid')
    if x['p'] == 'rho': return st.mass_density() / (si.KILOGRAM / si.METER ** 3)
    c0 = cp0_at(r, x['T_K']); U = si.JOULE / si.MOL / si.KELVIN
    Cp = c0 + st.molar_isobaric_heat_capacity(Contributions.Residual) / U; Cv = c0 - R + st.molar_isochoric_heat_capacity(Contributions.Residual) / U
    return Cp if x['p'] == 'cp' else np.sqrt(Cp / Cv * (st.dp_drho() / (si.JOULE / si.MOL)) / r['M'])
rows = []
for F in folds:
    ps = pd.read_csv(f'calib_tb_psat_f{F}.csv.gz', low_memory=False); ps['p'] = 'psat'; ps = ps.rename(columns={'e': 'e_ours'})
    rc = pd.read_csv(f'calib_tb_rcw_f{F}.csv.gz', low_memory=False).rename(columns={'e': 'e_ours'})
    d = pd.concat([ps, rc], ignore_index=True); d['fold'] = F; rows.append(d)
d = pd.concat(rows, ignore_index=True)
d['key'] = d['inchikey'].map(lambda k: k if k in recs else ik14.get(str(k)[:14]))
E0, E1, S = {}, {}, {}
out0, out1 = [], []
for _, x in d.iterrows():
    k = x['key']; ik = x['inchikey']
    if not isinstance(k, str) or ik not in tb.index: out0.append(np.nan); out1.append(np.nan); continue
    try:
        if k not in E0:
            E0[k] = eos_for(k, 1.0); S[k] = calib(k, float(tb[ik])); E1[k] = eos_for(k, S[k])
        r = sup.get(ik, {'M': np.nan})
        out0.append(float(props(E0[k], x, r))); out1.append(float(props(E1[k], x, r)))
    except Exception: out0.append(np.nan); out1.append(np.nan)
d['v_spt'] = out0; d['v_spt_tb'] = out1
for c in ('v_spt', 'v_spt_tb'): d['e_' + c[2:]] = (d[c] - d['value']).abs() / d['value'] * 100
d.to_csv(f'spt_tb_{"_".join(map(str, folds))}.csv.gz', index=False)
print(f"folds {folds} | correccion mediana de eps/k en SPT: {np.median(np.abs(np.array(list(S.values())) - 1)) * 100:.2f}%")
lab = {'psat': 'Presion de vapor', 'rho': 'Densidad', 'cp': 'Cp', 'w': 'Vel. del sonido'}
print(f"{'':18s} {'n':>4s} | {'NUESTRA +Tb':>11s} | {'SPT solo':>9s} | {'SPT +Tb':>8s} | gana a SPT+Tb")
for p in ('psat', 'rho', 'cp', 'w'):
    g = d[(d['p'] == p)].dropna(subset=['e_ours', 'e_spt', 'e_spt_tb']); c = g.groupby('inchikey')[['e_ours', 'e_spt', 'e_spt_tb']].median()
    print(f"{lab[p]:18s} {len(c):4d} | {c['e_ours'].median():10.1f}% | {c['e_spt'].median():8.1f}% | {c['e_spt_tb'].median():7.1f}% | {100*(c['e_ours']<c['e_spt_tb']).mean():4.0f}%")
