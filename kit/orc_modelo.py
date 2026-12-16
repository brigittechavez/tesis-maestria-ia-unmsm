"""ORC-2 y ORC-3 con NUESTRO modelo + Tb, una semilla. Uso: python orc_modelo.py FOLD  (FOLD 50, 51 o 52; mismas variables de
entorno que el entrenamiento ORC: FAM=orc FAMCSV=orc_fluidos.csv CP_EXCL=... NET0=realtest_net_orc.pt TB=1 WTB=10 EMB=1 PSAT=1 ASSOC=1 WPS=25 SEED).
Carga el modelo entrenado (decomp_dec_f{FOLD}.pt), lo congela, calibra con Tb exactamente como calib.py (un numero por fluido, escala de
temperatura) y calcula propiedades y ciclo con orc_termo.py. Las raices de densidad se refinan por biseccion sobre la MISMA ecuacion del
modelo (la tuberia usa interpolacion lineal en una malla de 400 puntos); no cambia el modelo, solo la precision numerica de la evaluacion.
Salidas: orc_props_mod_f{FOLD}.csv, orc_ciclo_mod_f{FOLD}.csv, orc_calib_mod_f{FOLD}.csv."""
import os, sys
_src = open('modeB_tb.py').read()
exec(_src.split("for it in range(ITER):")[0])
ck = torch.load(f'decomp_dec_f{FOLD}.pt', weights_only=False); gnn.load_state_dict(ck['gnn']); net.load_state_dict(ck['net'])
for p_ in list(gnn.parameters()) + list(net.parameters()): p_.requires_grad_(False)
exec("def psat_eval" + _src.split("def psat_eval")[1].split("te_ps['pred_E2E']")[0])
_c = open('calib.py').read(); exec("_gf = gnn_full" + _c.split("_gf = gnn_full", 1)[1].split("def eval_all")[0])   # consts con correccion + fit_one, igual que calib.py
import orc_termo as OT
CASO = os.environ.get('CASO', 'orc')   # [REFRIG] 'orc' (por defecto, igual que antes) o 'refrig'
FL = OT.fluidos('refrig_fluidos.csv' if CASO == 'refrig' else 'orc_fluidos.csv'); PRUEBA = os.environ.get('ORC_PRUEBA') == '1'   # PRUEBA: solo para probar el codigo con otro modelo (resultados sin valor)
if PRUEBA: FL = FL[FL['fluido'].isin(os.environ.get('ORC_FLUIDOS', 'R245fa,IsoButane,Toluene').split(','))].reset_index(drop=True)
else: assert set(FL['inchikey']) <= set(test_k), 'los fluidos del caso deben ser compuestos de prueba (FAM=orc o FAM=casos)'
for k in FL['inchikey']:
    if G.get(k) is None: gr = graph(sup[k]['smiles']); G[k] = dict(X=gr[0], E=gr[1])
with torch.no_grad(): Tc0 = consts(list(FL['inchikey']))[0].numpy()
rows_tb = pd.DataFrame(dict(inchikey=FL['inchikey'].values, T_K=FL['Tb'].values, value=101.325, fase='liquido', p='psat'))
print(f"  calibrando {len(rows_tb)} fluidos ORC con su Tb (Yaws {int((FL['Tb_fuente'] == 'Yaws').sum())}, CoolProp {int((FL['Tb_fuente'] == 'CoolProp').sum())})", flush=True)
fit_one(rows_tb)
with torch.no_grad(): Tc1 = consts(list(FL['inchikey']))[0].numpy()
GRID = torch.tensor(10 ** np.linspace(-6, np.log10(3.9), 400), dtype=torch.float32)
f32 = lambda v: torch.tensor(np.asarray(v, dtype=np.float64), dtype=torch.float32)

class ModelEOS(OT.EOSBase):
    def __init__(s, k, gi, M):
        with torch.no_grad(): Tc, Pc, Vc, w, e = consts([k], True)
        s.Tc, s.Vc = float(Tc[0]), float(Vc[0]); s.d = make_d(w, Pc * Vc / (R * Tc), e).detach(); s.gi, s.M = gi, M
    def _A(s, T, dl, full=False):
        n = len(T); tau = f32(s.Tc / np.asarray(T)).requires_grad_(True); de = f32(dl).requires_grad_(True)
        A = net.alphar(tau, de, s.d.expand(n, -1)); g = lambda y, x, c: torch.autograd.grad(y.sum(), x, create_graph=c, retain_graph=True)[0]
        if not full:
            Ad = g(A, de, False); return A.detach().double().numpy(), Ad.detach().double().numpy()
        Ad = g(A, de, True); At = g(A, tau, True); Att = g(At, tau, False); Add = g(Ad, de, True); Adt = g(Ad, tau, False)
        return [v.detach().double().numpy() for v in (A, Ad, At, Att, Add, Adt)]
    def _P(s, T, dl):
        _, Ad = s._A(T, dl); return dl / s.Vc * R * T * (1 + dl * Ad)
    def _roots(s, T, P, cual):
        """raices delta de P(delta)=P a cada T; cual='V' (menor), 'L' (mayor) o 'LV' (las dos, si hay al menos 2 y la mayor > 1)"""
        T = np.asarray(T, float); P = np.asarray(P, float); n = len(T); m = len(GRID); g = GRID.numpy().astype(float)
        Pg = s._P(np.repeat(T, m), np.tile(g, n)).reshape(n, m) - P[:, None]
        sc = np.diff(np.sign(Pg), axis=1) != 0
        out = {}
        for lado in (['L', 'V'] if cual == 'LV' else [cual]):
            idx = np.full(n, -1)
            for i in range(n):
                w_ = np.where(sc[i])[0]
                if len(w_) == 0 or (cual == 'LV' and len(w_) < 2): continue
                idx[i] = w_[-1] if lado == 'L' else w_[0]
            ok = idx >= 0; lo = np.where(ok, g[np.maximum(idx, 0)], np.nan); hi = np.where(ok, g[np.minimum(np.maximum(idx, 0) + 1, m - 1)], np.nan)
            if ok.any():
                flo = np.where(ok, Pg[np.arange(n), np.maximum(idx, 0)], 0.0)
                for _ in range(40):
                    mid = np.sqrt(lo * hi); fm = np.full(n, np.nan); fm[ok] = s._P(T[ok], mid[ok]) - P[ok]
                    same = np.sign(fm) == np.sign(flo); lo = np.where(ok & same, mid, lo); flo = np.where(ok & same, fm, flo); hi = np.where(ok & ~same, mid, hi)
            out[lado] = np.where(ok, np.sqrt(lo * hi), np.nan)
        if cual == 'LV':
            bad = ~(out['L'] >= 1.0); out['L'][bad] = np.nan; out['V'][bad] = np.nan
        return out
    def _estado(s, T, dl):
        A, Ad, At, Att, Add, Adt = s._A(T, dl, full=True); tau = s.Tc / T; rho = dl / s.Vc; c0 = s.gi.cp0(T)
        h = s.gi.h0(T) + R * T * (tau * At + dl * Ad); S = s.gi.s0(T, rho) + R * (tau * At - A)
        cv = c0 / R - 1 - tau ** 2 * Att; num = (1 + dl * Ad - dl * tau * Adt) ** 2; K = 1 + 2 * dl * Ad + dl ** 2 * Add
        cp = (cv + num / K) * R; w = np.sqrt(np.clip(R * T / s.M * (K + num / cv), 1.0, None))
        return rho, h, S, cp, w
    def sat(s, Ts):
        Ts = np.asarray(Ts, float); n = len(Ts); conv = np.zeros(n, bool); dlast = np.full(n, np.inf)
        # [SAT] banda de presiones con par liquido-vapor en la malla: desde el minimo del lazo (o la P del primer punto de la malla, si el minimo
        # es menor) hasta el primer maximo local (espinodal del vapor). Se arranca en 1 kPa si cabe y cada paso queda dentro de la banda.
        g = GRID.numpy().astype(float); m = len(g); Pg = s._P(np.repeat(Ts, m), np.tile(g, n)).reshape(n, m)
        lo = np.full(n, np.nan); hi = np.full(n, np.nan)
        for i in range(n):
            d_ = np.diff(Pg[i]); km = np.where((d_[:-1] > 0) & (d_[1:] <= 0))[0]
            if len(km) == 0: continue                                    # P(delta) monotona: por encima de la Tc del modelo, sin saturacion
            k = km[0] + 1; pmax = Pg[i, k]; pmin = max(Pg[i, k:].min(), Pg[i, 0]) * (1 + 1e-6)
            if pmin > 0 and pmax > pmin * (1 + 1e-5): lo[i], hi[i] = np.log(pmin), np.log(pmax)
        band = np.isfinite(lo); eps = 1e-7
        lnP = np.where(band, np.clip(np.log(1000.0), lo + eps, hi - eps), np.log(1000.0))
        for it in range(80):
            P = np.exp(lnP); r = s._roots(Ts, P, 'LV'); ok = np.isfinite(r['L'])
            if ok.any():
                A_L, _ = s._A(Ts[ok], r['L'][ok]); A_V, _ = s._A(Ts[ok], r['V'][ok])
                rL, rV = r['L'][ok] / s.Vc, r['V'][ok] / s.Vc; Pk, Tk = P[ok], Ts[ok]
                dg = (A_L + np.log(rL) + Pk / (rL * R * Tk)) - (A_V + np.log(rV) + Pk / (rV * R * Tk))
                ZL, ZV = Pk / (rL * R * Tk), Pk / (rV * R * Tk); step = np.clip(dg / (ZV - ZL), -2, 2)
                dlast[ok] = np.abs(dg); dlast[~ok] = np.inf; lnP[ok] += step; conv = dlast < 2e-6   # precision float32 de la red
            mid = 0.5 * (lo + hi); lnP[~ok] = np.where(band[~ok], 0.5 * (lnP[~ok] + mid[~ok]), lnP[~ok])   # sin par: hacia el centro de la banda
            lnP = np.where(band, np.clip(lnP, lo + eps, hi - eps), lnP)
            if (conv | ~band).all(): break
        P = np.exp(lnP); r = s._roots(Ts, P, 'LV'); ok = np.isfinite(r['L']) & (dlast < 1e-4) & band
        o = {k: np.full(n, np.nan) for k in ['P', 'rhoL', 'rhoV', 'hL', 'hV', 'sL', 'sV', 'cpL', 'cpV', 'wL', 'wV']}
        if ok.any():
            o['P'][ok] = P[ok]
            o['rhoL'][ok], o['hL'][ok], o['sL'][ok], o['cpL'][ok], o['wL'][ok] = s._estado(Ts[ok], r['L'][ok])
            o['rhoV'][ok], o['hV'][ok], o['sV'][ok], o['cpV'][ok], o['wV'][ok] = s._estado(Ts[ok], r['V'][ok])
        return o
    def vap(s, Ts, Ps):
        Ts = np.asarray(Ts, float); Ps = np.asarray(Ps, float); r = s._roots(Ts, Ps, 'V')['V']; ok = np.isfinite(r)
        o = {k: np.full(len(Ts), np.nan) for k in ['rho', 'h', 's', 'cp', 'w']}
        if ok.any(): o['rho'][ok], o['h'][ok], o['s'][ok], o['cp'][ok], o['w'][ok] = s._estado(Ts[ok], r[ok])
        return o
# control: la presion de vapor de este solucionador frente a psat_eval de la tuberia (misma ecuacion, raices sin refinar)
_nc = min(5, len(FL)); _ctl = pd.DataFrame(dict(inchikey=np.repeat(FL['inchikey'].values[:_nc], 2), T_K=np.tile([310.0, 340.0], _nc), value=1.0, fase='liquido', p='psat'))
_pp, _ = psat_eval(_ctl)
PR_, CI_, CA_ = [], [], []
for i, fl in FL.iterrows():
    k = fl['inchikey']; ref = OT.RefEOS(fl['fluido']); gi = OT.GasIdeal(sup[k]); eos = ModelEOS(k, gi, ref.M)
    if i < _nc:
        mine = eos.sat(np.array([310.0, 340.0]))['P'] / 1000
        print(f"  control {fl['fluido']}: psat tuberia {_pp[2*i:2*i+2]} kPa | refinado {mine} kPa", flush=True)
    if CASO == 'refrig': PR_.append(OT.propiedades_refrig(eos, fl)); CI_.append(OT.ciclo_refrig(eos, fl, ref))
    else: PR_.append(OT.propiedades(eos, fl, ref)); CI_.append(OT.ciclo(eos, fl, ref))
    CA_.append(dict(fluido=fl['fluido'], inchikey=k, Tb=fl['Tb'], Tb_fuente=fl['Tb_fuente'], Tc_gnn=Tc0[i], Tc_calibrada=Tc1[i], Tc_ref=ref.Tc))
    print(f"  {fl['fluido']:14s} listo ({time.time()-t0:.0f}s)", flush=True)
_suf = '_prueba' if PRUEBA else ''
pd.concat(PR_).to_csv(f'{CASO}_props_mod_f{FOLD}{_suf}.csv', index=False); pd.concat(CI_).to_csv(f'{CASO}_ciclo_mod_f{FOLD}{_suf}.csv', index=False)
pd.DataFrame(CA_).to_csv(f'{CASO}_calib_mod_f{FOLD}{_suf}.csv', index=False); print("FIN")
