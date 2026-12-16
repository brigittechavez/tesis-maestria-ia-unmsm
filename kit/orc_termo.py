"""ORC: termodinamica comun para las tres ecuaciones (referencia CoolProp, SPT-PC-SAFT + Tb y nuestro modelo + Tb).
Todo en unidades SI molares (J/mol, J/mol/K, mol/m3, Pa). Las condiciones son las de PREREGISTRO_ORC.md.
Cada ecuacion ofrece:
  sat(T[])          -> dict de arreglos P, rhoL, rhoV, hL, hV, sL, sV, cpL, cpV, wL, wV (NaN si no converge)
  vap(T[], P[])     -> dict rho, h, s, cp, w del vapor (raiz de menor densidad)
  expand(P2, s1[])  -> entalpia del vapor sobrecalentado a P2 con entropia s1 (solo se llama si s1 > sV a la condensacion)
Modelo y SPT usan la MISMA Cp de gas ideal (thermoml_support.pkl, la que usa la tuberia); la referencia usa la suya."""
import os, json, tempfile, numpy as np, pandas as pd
R = 8.314462618; T0 = 298.15; P0 = 101325.0
TSAT_C = np.arange(30, 181, 10.0)                       # saturacion
SOBRE_TSAT_C = [30.0, 60.0, 90.0, 120.0, 150.0]; SOBRE_DT = [10.0, 30.0]; TMAX_K = 453.15   # vapor sobrecalentado
TCOND_C = 35.0; TSRC_C = [120.0, 150.0, 180.0]; ETA_T = 0.80; ETA_P = 0.70; PINCH = 5.0; CPB = 4200.0; TEVAP_MIN_C = 45.0; DTC = 5.0

def fluidos(archivo='orc_fluidos.csv'):
    F = pd.read_csv(archivo)
    F['Tb'] = F['Tb_yaws'].fillna(F['Tb_coolprop']); F['Tb_fuente'] = np.where(F['Tb_yaws'].notna(), 'Yaws', 'CoolProp')
    return F

class GasIdeal:
    """Cp de gas ideal de thermoml_support.pkl (misma interpolacion que cp0_at de la tuberia); h0 y s0 con referencia en T0, P0."""
    def __init__(s, r):
        m = np.isfinite(r['cp0_v']); s.Tg = np.linspace(150.0, 800.0, 13001); cp = np.interp(s.Tg, r['cp0_T'][m], r['cp0_v'][m])
        dT = np.diff(s.Tg); H = np.concatenate([[0], np.cumsum(0.5 * (cp[1:] + cp[:-1]) * dT)]); S = np.concatenate([[0], np.cumsum(0.5 * (cp[1:] / s.Tg[1:] + cp[:-1] / s.Tg[:-1]) * dT)])
        s.cpg, s.H, s.S = cp, H - np.interp(T0, s.Tg, H), S - np.interp(T0, s.Tg, S)
    def cp0(s, T): return np.interp(T, s.Tg, s.cpg)
    def h0(s, T): return np.interp(T, s.Tg, s.H)
    def s0(s, T, rho): return np.interp(T, s.Tg, s.S) - R * np.log(np.asarray(rho) * R * np.asarray(T) / P0)

def _bisect_T(f, target, lo, hi, n=50):
    """busca T en [lo, hi] con f(T) = target (f creciente en T), vectorizado"""
    lo = np.array(lo, float) * np.ones_like(target); hi = np.array(hi, float) * np.ones_like(target)
    for _ in range(n):
        mid = 0.5 * (lo + hi); v = f(mid); up = v < target
        lo = np.where(up, mid, lo); hi = np.where(up, hi, mid)
    return 0.5 * (lo + hi)

class EOSBase:
    def expand(s, P2, s1, Tlo, Thi):
        T = _bisect_T(lambda T: s.vap(T, np.full(len(T), P2))['s'], s1, Tlo, Thi)
        return s.vap(T, np.full(len(T), P2))['h']

# ---------------- referencia (CoolProp HEOS, con su propio gas ideal)
class RefEOS(EOSBase):
    def __init__(s, nombre):
        import CoolProp, CoolProp.CoolProp as CP
        s.CP, s.CoolProp = CP, CoolProp; s.AS = CP.AbstractState('HEOS', nombre); s.nombre = nombre
        s.Tc = s.AS.T_critical(); s.M = s.AS.molar_mass()
    def _fase(s, ph, rho, T):
        A, C = s.AS, s.CoolProp
        A.specify_phase(C.iphase_liquid if ph == 'L' else C.iphase_gas); A.update(C.DmolarT_INPUTS, rho, T)
        out = (A.hmolar(), A.smolar(), A.cpmolar(), A.speed_sound()); A.unspecify_phase(); return out
    def sat(s, Ts):
        C = s.CoolProp; o = {k: np.full(len(Ts), np.nan) for k in ['P', 'rhoL', 'rhoV', 'hL', 'hV', 'sL', 'sV', 'cpL', 'cpV', 'wL', 'wV']}
        for i, T in enumerate(Ts):
            try:
                s.AS.update(C.QT_INPUTS, 0, T); o['P'][i] = s.AS.p(); o['rhoL'][i] = s.AS.rhomolar()
                s.AS.update(C.QT_INPUTS, 1, T); o['rhoV'][i] = s.AS.rhomolar()
                o['hL'][i], o['sL'][i], o['cpL'][i], o['wL'][i] = s._fase('L', o['rhoL'][i], T)
                o['hV'][i], o['sV'][i], o['cpV'][i], o['wV'][i] = s._fase('V', o['rhoV'][i], T)
            except Exception: pass
        return o
    def psat(s, T):
        s.AS.update(s.CoolProp.QT_INPUTS, 0, T); return s.AS.p()
    def vap(s, Ts, Ps):
        C = s.CoolProp; o = {k: np.full(len(Ts), np.nan) for k in ['rho', 'h', 's', 'cp', 'w']}
        for i, (T, P) in enumerate(zip(Ts, Ps)):
            try:
                s.AS.specify_phase(C.iphase_gas); s.AS.update(C.PT_INPUTS, P, T)
                o['rho'][i], o['h'][i], o['s'][i], o['cp'][i], o['w'][i] = s.AS.rhomolar(), s.AS.hmolar(), s.AS.smolar(), s.AS.cpmolar(), s.AS.speed_sound()
            except Exception: pass
            finally: s.AS.unspecify_phase()
        return o
    def expand(s, P2, s1, Tlo, Thi):
        C = s.CoolProp; h = np.full(len(s1), np.nan)
        for i, x in enumerate(s1):
            try: s.AS.update(C.PSmolar_INPUTS, P2, x); h[i] = s.AS.hmolar()
            except Exception: pass
        return h

# ---------------- SPT-PC-SAFT + Tb (FeOs), misma calibracion que spt_tb.py (un numero: escala de eps/k con Tb)
class SptEOS(EOSBase):
    def __init__(s, inchikey, Tb, gi, M):
        import si_units as si
        from feos import Parameters, IdentifierOption, EquationOfState, State, Contributions, PhaseEquilibrium
        s.si, s.State, s.Con, s.PE = si, State, Contributions, PhaseEquilibrium
        recs = {r['identifier']['cas']: r for r in json.load(open('spt/spt_params.json'))}; ik14 = {k[:14]: k for k in recs}
        s.key = inchikey if inchikey in recs else ik14[inchikey[:14]]; s.rec = recs[s.key]; s.gi, s.M = gi, M; s.tmp = tempfile.mkdtemp()
        def eos_for(sc):
            r = dict(s.rec); r['epsilon_k'] = r['epsilon_k'] * sc; p = os.path.join(s.tmp, 'p.json'); json.dump([r], open(p, 'w'))
            return EquationOfState.pcsaft(Parameters.from_json([s.key], p, identifier_option=IdentifierOption.Cas))
        sc = 1.0
        for _ in range(6): sc = sc * Tb / (PhaseEquilibrium.pure(eos_for(sc), 101325 * si.PASCAL).liquid.temperature / si.KELVIN)
        s.escala = sc; s.e = eos_for(sc)
    def _props(s, st, T):
        si, C = s.si, s.Con; U = si.JOULE / si.MOL; UK = U / si.KELVIN
        rho = st.density / (si.MOL / si.METER ** 3); c0 = s.gi.cp0(T)
        h = s.gi.h0(T) + st.molar_enthalpy(C.Residual) / U; S = s.gi.s0(T, rho) + st.molar_entropy(C.Residual) / UK
        Cp = c0 + st.molar_isobaric_heat_capacity(C.Residual) / UK; Cv = c0 - R + st.molar_isochoric_heat_capacity(C.Residual) / UK
        w = np.sqrt(Cp / Cv * (st.dp_drho() / (si.JOULE / si.MOL)) / s.M)
        return rho, h, S, Cp, w
    def sat(s, Ts):
        si = s.si; o = {k: np.full(len(Ts), np.nan) for k in ['P', 'rhoL', 'rhoV', 'hL', 'hV', 'sL', 'sV', 'cpL', 'cpV', 'wL', 'wV']}
        for i, T in enumerate(Ts):
            try:
                pe = s.PE.pure(s.e, T * si.KELVIN); o['P'][i] = pe.liquid.pressure() / si.PASCAL
                o['rhoL'][i], o['hL'][i], o['sL'][i], o['cpL'][i], o['wL'][i] = s._props(pe.liquid, T)
                o['rhoV'][i], o['hV'][i], o['sV'][i], o['cpV'][i], o['wV'][i] = s._props(pe.vapor, T)
            except Exception: pass
        return o
    def vap(s, Ts, Ps):
        si = s.si; o = {k: np.full(len(Ts), np.nan) for k in ['rho', 'h', 's', 'cp', 'w']}
        for i, (T, P) in enumerate(zip(Ts, Ps)):
            try:
                st = s.State(s.e, temperature=T * si.KELVIN, pressure=P * si.PASCAL, density_initialization='vapor')
                o['rho'][i], o['h'][i], o['s'][i], o['cp'][i], o['w'][i] = s._props(st, T)
            except Exception: pass
        return o

# ---------------- ORC-2: propiedades en la region del ciclo
def propiedades(eos, fl, ref):
    """fl: fila de orc_fluidos.csv; ref: RefEOS (solo para Tc y para fijar la P de los estados sobrecalentados, que son CONDICIONES de entrada)"""
    Ts = TSAT_C[TSAT_C + 273.15 <= ref.Tc - DTC] + 273.15; o = eos.sat(Ts); rows = []
    for i, T in enumerate(Ts):
        for p, v in [('psat', o['P'][i]), ('rhoL', o['rhoL'][i]), ('rhoV', o['rhoV'][i]), ('cpL', o['cpL'][i]), ('cpV', o['cpV'][i]),
                     ('wL', o['wL'][i]), ('wV', o['wV'][i]), ('dhvap', o['hV'][i] - o['hL'][i])]:
            rows.append(dict(fluido=fl['fluido'], prop=p, estado='saturado', T_K=T, P_Pa=np.nan, valor=v))
    TT, PP = [], []
    for tsat in SOBRE_TSAT_C:
        if tsat + 273.15 > ref.Tc - DTC: continue
        P = ref.psat(tsat + 273.15)
        for dT in SOBRE_DT:
            if tsat + 273.15 + dT <= TMAX_K: TT.append(tsat + 273.15 + dT); PP.append(P)
    if TT:
        v = eos.vap(np.array(TT), np.array(PP))
        for i in range(len(TT)):
            for p in ('rho', 'cp', 'w'): rows.append(dict(fluido=fl['fluido'], prop=p + 'V_sobre', estado='sobrecalentado', T_K=TT[i], P_Pa=PP[i], valor=v[p][i]))
    return pd.DataFrame(rows)

# ---------------- ORC-3: ciclo subcritico simple
def ciclo(eos, fl, ref):
    M = ref.M; Tc_ = TCOND_C + 273.15
    c = eos.sat(np.array([Tc_])); Pc_, rLc, hLc, hVc, sLc, sVc = [c[k][0] for k in ('P', 'rhoL', 'hL', 'hV', 'sL', 'sV')]
    Tmax = min(max(TSRC_C) + 273.15 - PINCH - 1.0, ref.Tc - DTC)
    Tev = np.arange(TEVAP_MIN_C + 273.15, Tmax + 1e-9, 1.0)
    out = []
    if not np.isfinite([Pc_, rLc, hLc, hVc, sLc, sVc]).all() or len(Tev) == 0:
        return pd.DataFrame([dict(fluido=fl['fluido'], T_src_C=t, ok=False) for t in TSRC_C])
    e = eos.sat(Tev); h1, s1, hLe, Pe = e['hV'], e['sV'], e['hL'], e['P']
    ok = np.isfinite(h1) & np.isfinite(s1) & np.isfinite(hLe) & np.isfinite(Pe) & (Pe > Pc_)
    h2s = np.full(len(Tev), np.nan); x2 = np.full(len(Tev), np.nan)
    hum = ok & (s1 <= sVc); x2[hum] = (s1[hum] - sLc) / (sVc - sLc); h2s[hum] = hLc + x2[hum] * (hVc - hLc)
    sec = ok & (s1 > sVc)
    if sec.any(): h2s[sec] = eos.expand(Pc_, s1[sec], Tc_, Tev[sec] + 150.0); x2[sec] = 1.0
    wt = ETA_T * (h1 - h2s); wp = (Pe - Pc_) / rLc / ETA_P; h2 = hLc + wp; wn = wt - wp
    for Ts in TSRC_C:
        Ts_K = Ts + 273.15; m = ok & np.isfinite(wn) & (Tev <= Ts_K - PINCH - 1.0)
        n1 = CPB * (Ts_K - (Tev + PINCH)) / (h1 - hLe)                      # mol de fluido por kg de salmuera (pinch en el punto de burbuja)
        Tout = (Tev + PINCH) - n1 * (hLe - h2) / CPB                          # salida de la salmuera
        n2 = CPB * (Ts_K - (Tc_ + PINCH)) / (h1 - h2)                         # pinch en el extremo frio
        n = np.where(Tout >= Tc_ + PINCH, n1, np.minimum(n1, n2)); W = n * wn / 1000.0   # kJ por kg de salmuera
        W = np.where(m, W, np.nan)
        if not np.isfinite(W).any(): out.append(dict(fluido=fl['fluido'], T_src_C=Ts, ok=False)); continue
        j = int(np.nanargmax(W))
        out.append(dict(fluido=fl['fluido'], T_src_C=Ts, ok=True, T_evap_C=Tev[j] - 273.15, P_evap_kPa=Pe[j] / 1000, P_cond_kPa=Pc_ / 1000,
                        eta_pct=100 * wn[j] / (h1[j] - h2[j]), W_kJ_kg_salmuera=W[j], m_wf_kg_por_kg=n[j] * M, x_salida_turbina=x2[j],
                        frac_Tevap_validas=float(m.sum()) / max(1, int((Tev <= Ts_K - PINCH - 1.0).sum()))))
    return pd.DataFrame(out)

# ---------------- REFRIGERACION por compresion de vapor (condiciones de PREREGISTRO_REFRIGERACION.md)
TEVAP_R_C = [-10.0, 5.0]; TCOND_R_C = 40.0; ETA_C = 0.75; TSAT_R_C = [-10.0, 5.0, 40.0]

def T_de_h(eos, P, h, Tlo, Thi):
    """temperatura del vapor a P con entalpia h (biseccion sobre vap de la misma ecuacion; la referencia usa su propio flash)"""
    if isinstance(eos, RefEOS):
        try: eos.AS.update(eos.CoolProp.HmolarP_INPUTS, h, P); return eos.AS.T()
        except Exception: return np.nan
    return float(_bisect_T(lambda T: eos.vap(T, np.full(len(T), P))['h'], np.array([h]), Tlo, Thi)[0])

def propiedades_refrig(eos, fl):
    """propiedades de saturacion en las temperaturas del ciclo (-10, 5 y 40 C): secundarias, solo descriptivas"""
    Ts = np.array(TSAT_R_C) + 273.15; o = eos.sat(Ts); rows = []
    for i, T in enumerate(Ts):
        for p, v in [('psat', o['P'][i]), ('rhoL', o['rhoL'][i]), ('rhoV', o['rhoV'][i]), ('dhvap', o['hV'][i] - o['hL'][i]),
                     ('cpL', o['cpL'][i]), ('cpV', o['cpV'][i]), ('wV', o['wV'][i])]:
            rows.append(dict(fluido=fl['fluido'], prop=p, T_K=T, valor=v))
    return pd.DataFrame(rows)

def ciclo_refrig(eos, fl, ref):
    """ciclo simple: 1 vapor saturado a T_evap -> 2 compresor (eta isentropica ETA_C) -> 3 liquido saturado a T_cond -> 4 valvula (h4 = h3).
    Cada ecuacion usa sus propias presiones de saturacion. COP = (h1 - h4) / (h2 - h1); capacidad volumetrica = rho_vapor,1 * (h1 - h4)."""
    M = ref.M; Tk = TCOND_R_C + 273.15; c = eos.sat(np.array([Tk]))
    Pc_, h3, hVc, sLc, sVc = [c[k][0] for k in ('P', 'hL', 'hV', 'sL', 'sV')]
    e = eos.sat(np.array(TEVAP_R_C) + 273.15); out = []
    for i, Te in enumerate(TEVAP_R_C):
        r = dict(fluido=fl['fluido'], T_evap_C=Te, ok=False)
        h1, s1, rho1, Pe = e['hV'][i], e['sV'][i], e['rhoV'][i], e['P'][i]
        if np.isfinite([Pc_, h3, hVc, sLc, sVc, h1, s1, rho1, Pe]).all() and Pc_ > Pe:
            if s1 >= sVc: h2s = eos.expand(Pc_, np.array([s1]), Tk, Tk + 160.0)[0]; x2s = 1.0     # descarga isentropica sobrecalentada
            else: x2s = (s1 - sLc) / (sVc - sLc); h2s = h3 + x2s * (hVc - h3)                      # fluido "seco": descarga isentropica humeda
            h2 = h1 + (h2s - h1) / ETA_C; q = h1 - h3; w = h2 - h1
            if np.isfinite(h2s) and w > 0:
                T2 = T_de_h(eos, Pc_, h2, Tk, Tk + 200.0) if h2 >= hVc else Tk
                r.update(ok=True, P_evap_kPa=Pe / 1000, P_cond_kPa=Pc_ / 1000, razon_P=Pc_ / Pe, COP=q / w, q_kJ_kg=q / M / 1000,
                         VCC_kJ_m3=rho1 * q / 1000, T_desc_C=T2 - 273.15, x_desc_isentropica=x2s)
        out.append(r)
    return pd.DataFrame(out)
