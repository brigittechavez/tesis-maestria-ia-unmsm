"""PILOTO: Helmholtz neuronal para fluidos NUNCA vistos.
   alpha_r(tau, delta; fluido) = delta * f_NN(tau, delta, z),   z = codificador(omega, Zc)
   - el factor delta garantiza gas ideal a baja densidad (fisica por construccion)
   - TODAS las propiedades salen por derivadas automaticas (autograd) -> consistencia termodinamica
Entrenamiento (Sobolev): alpha_r y sus derivadas de 1er y 2do orden de ~100 fluidos CoolProp, liquido + vapor + supercritico.
Evaluacion: 5 particiones por fluido. En fluidos no vistos: Cp y densidad en isobaras SUPERCRITICAS (pico pseudo-critico), vs Peng-Robinson."""
import numpy as np, torch, torch.nn as nn, json, pickle, warnings, time; warnings.filterwarnings('ignore')
import CoolProp, CoolProp.CoolProp as CP
from thermo import PR
import sys; DENSE = 'dense' in sys.argv[1]; CRIT = 'crit' in sys.argv[1]; LOGK = 'logk' in sys.argv[1]; BETA_C = float(sys.argv[2]); TAG = sys.argv[1]; torch.set_num_threads(1); R = 8.314462618; t0 = time.time()
SKIP = {'Helium', 'Hydrogen', 'ParaHydrogen', 'OrthoHydrogen', 'Deuterium', 'ParaDeuterium', 'OrthoDeuterium', 'Neon', 'Air'}
def gen(f):
    a = CP.AbstractState('HEOS', f); Tc, rc, pc = a.T_critical(), a.rhomolar_critical(), a.p_critical()
    Ttr = max(a.Ttriple(), 0.5 * Tc); w = a.acentric_factor(); Zc = pc / (rc * R * Tc); X, Yd = [], []
    grids = [(np.linspace(max(Ttr / Tc, 0.55), 2.0, 36), 10 ** np.linspace(np.log10(0.005), np.log10(3.2), 40))]
    if DENSE: grids.append((np.linspace(0.93, 1.25, 30), np.linspace(0.35, 2.1, 30)))
    for Trs_, ds_ in grids:
     for Tr in Trs_:
        T = Tr * Tc; lo, hi = None, None
        if T < Tc * 0.999:
            try: a.update(CoolProp.QT_INPUTS, 0, T); hi = a.rhomolar() / rc; a.update(CoolProp.QT_INPUTS, 1, T); lo = a.rhomolar() / rc
            except Exception: continue
        for d in ds_:
            if lo is not None and lo * 1.02 < d < hi * 0.98: continue
            try:
                a.update(CoolProp.DmolarT_INPUTS, d * rc, T)
                if a.p() <= 0 or a.p() > 40 * pc: continue
                v = [a.alphar(), a.dalphar_dDelta(), a.d2alphar_dTau2(), a.d2alphar_dDelta2(), a.d2alphar_dDelta_dTau()]
                if np.all(np.isfinite(v)): X.append([Tc / T, d]); Yd.append(v)
            except Exception: pass
    return dict(f=f, Tc=Tc, rc=rc, pc=pc, w=w, Zc=Zc, M=a.molar_mass(), X=np.array(X, np.float32), Y=np.array(Yd, np.float32))
fl = [f for f in CP.FluidsList() if f not in SKIP]; data = []
for f in fl:
    try:
        g = gen(f)
        if len(g['X']) > 300: data.append(g)
    except Exception: pass
print(f"fluidos con datos: {len(data)}  ({time.time()-t0:.0f}s)", flush=True)
D = np.array([[g['w'], g['Zc']] for g in data]); Dm, Ds = D.mean(0), D.std(0)

class HelmNet(nn.Module):
    def __init__(s, h=96):
        super().__init__(); s.enc = nn.Sequential(nn.Linear(2, 32), nn.Tanh(), nn.Linear(32, 16))
        s.f = nn.Sequential(nn.Linear(3 + 16, h), nn.Tanh(), nn.Linear(h, h), nn.Tanh(), nn.Linear(h, h), nn.Tanh(), nn.Linear(h, 1))
        s.K = 2; s.crit = nn.Linear(16, 5 * s.K); s.register_buffer('bexp', torch.tensor([0.85, 0.95]))
        with torch.no_grad(): s.crit.weight.mul_(0.05); s.crit.bias.zero_()
    def alphar(s, tau, delta, d):
        z = s.enc(d); A = delta * s.f(torch.cat([tau[:, None], delta[:, None], torch.log(delta)[:, None], z], 1)).squeeze(1)
        if not CRIT: return A
        # Termino NO ANALITICO tipo Span-Wagner (CO2, 1996) / IAPWS-95, con el exponente critico UNIVERSAL beta fijo.
        # theta = (1 - tau) + A_k [(delta-1)^2]^(1/(2 beta));  Delta = theta^2 + B_k [(delta-1)^2]^a
        # psi = exp(-C_k (delta-1)^2 - D_k (tau-1)^2);       alpha_sing = sum_k n_k Delta^b_k delta psi
        c = s.crit(z).view(-1, 5, s.K)
        n = 0.5 * torch.tanh(c[:, 0]); Ak = 0.5 * torch.exp(c[:, 1]); Bk = 0.5 * torch.exp(c[:, 2])
        Ck = 15 * torch.exp(c[:, 3]); Dk = 400 * torch.exp(c[:, 4])
        dd2 = (delta[:, None] - 1) ** 2 + 1e-10
        theta = (1 - tau[:, None]) + Ak * dd2 ** (1 / (2 * BETA_C)); Dl = theta ** 2 + Bk * dd2 ** 3.5 + 1e-10
        psi = torch.exp(-Ck * dd2 - Dk * (tau[:, None] - 1) ** 2)
        return A + (n * Dl ** s.bexp * delta[:, None] * psi).sum(1)
    def derivs(s, tau, delta, d, graph=True):
        tau = tau.clone().requires_grad_(True); delta = delta.clone().requires_grad_(True)
        A = s.alphar(tau, delta, d); g = lambda y, x: torch.autograd.grad(y.sum(), x, create_graph=True)[0]
        Ad, At = g(A, delta), g(A, tau); Att, Add, Adt = g(At, tau), g(Ad, delta), g(Ad, tau)
        return A, Ad, Att, Add, Adt
T_ = lambda v: torch.tensor(np.asarray(v), dtype=torch.float32)
def train(tr, iters=4000, seed=0):
    torch.manual_seed(seed); rng = np.random.default_rng(seed)
    X = np.concatenate([g['X'] for g in tr]); Y = np.concatenate([g['Y'] for g in tr])
    Dd = np.concatenate([np.tile((np.array([g['w'], g['Zc']]) - Dm) / Ds, (len(g['X']), 1)) for g in tr]).astype(np.float32)
    # objetivos escalados: alpha_r, delta*Ad (=Z-1), tau^2*Att (Cv residual), delta^2*Add, delta*tau*Adt
    tau, de = X[:, 0], X[:, 1]
    S = np.stack([Y[:, 0], de * Y[:, 1], tau ** 2 * Y[:, 2], de ** 2 * Y[:, 3], de * tau * Y[:, 4]], 1); sc = S.std(0)
    net = HelmNet(); opt = torch.optim.Adam(net.parameters(), lr=2e-3); sch = torch.optim.lr_scheduler.CosineAnnealingLR(opt, iters)
    for it in range(iters):
        b = rng.integers(0, len(X), 4096); t, d, dd = T_(tau[b]), T_(de[b]), T_(Dd[b])
        A, Ad, Att, Add, Adt = net.derivs(t, d, dd)
        P = torch.stack([A, d * Ad, t ** 2 * Att, d ** 2 * Add, d * t * Adt], 1)
        loss = (((P - T_(S[b])) / T_(sc)) ** 2).mean()
        if LOGK:  # rigidez reducida K = 1 + 2 d Ad + d^2 Add -> 0 en el punto critico: se exige precision RELATIVA (log)
            Kt = torch.clamp(1 + 2 * T_(S[b][:, 1]) + T_(S[b][:, 3]), min=1e-4); Kp = torch.clamp(1 + 2 * d * Ad + d ** 2 * Add, min=1e-4)
            loss = loss + 0.1 * ((torch.log(Kp) - torch.log(Kt)) ** 2).mean()
        opt.zero_grad(); loss.backward(); torch.nn.utils.clip_grad_norm_(net.parameters(), 1.0); opt.step(); sch.step()
    return net
def cp0_of(f, T):
    a = CP.AbstractState('HEOS', f); out = []
    for x in T: a.update(CoolProp.DmolarT_INPUTS, 1e-6, x); out.append(a.cp0molar())
    return np.array(out)
def predict_TP(net, g, T, P):
    """Densidad y Cp de la red a (T, P): se resuelve P_red(delta) = P y se elige la raiz de menor energia de Gibbs."""
    dd = T_((np.array([g['w'], g['Zc']]) - Dm) / Ds)[None]; grid = 10 ** np.linspace(-3, np.log10(3.5), 500); rho, cps = [], []
    cp0 = cp0_of(g['f'], T)
    for x, p, c0 in zip(T, P, cp0):
        tau = T_(np.full(len(grid), g['Tc'] / x)); de = T_(grid)
        A, Ad, Att, Add, Adt = [v.detach().numpy() for v in net.derivs(tau, de, dd.expand(len(grid), 2))]
        pr = grid * g['rc'] * R * x * (1 + grid * Ad); sgn = np.sign(pr - p); idx = np.where(np.diff(sgn) != 0)[0]
        if len(idx) == 0: rho.append(np.nan); cps.append(np.nan); continue
        roots = [grid[i] + (grid[i + 1] - grid[i]) * (p - pr[i]) / (pr[i + 1] - pr[i]) for i in idx]
        gib = [np.log(r) + np.interp(r, grid, A) + r * np.interp(r, grid, Ad) for r in roots]; r = roots[int(np.argmin(gib))]
        t1 = T_([g['Tc'] / x]); A, Ad, Att, Add, Adt = [v.item() for v in net.derivs(t1, T_([r]), dd)]
        tau = g['Tc'] / x; cv = c0 / R - 1 - tau ** 2 * Att
        cp = cv + (1 + r * Ad - r * tau * Adt) ** 2 / (1 + 2 * r * Ad + r ** 2 * Add)
        rho.append(r * g['rc']); cps.append(cp * R)
    return np.array(rho), np.array(cps)
def pr_TP(g, T, P):
    rho, cps = [], []; cp0 = cp0_of(g['f'], T)
    for x, p, c0 in zip(T, P, cp0):
        try:
            e = PR(Tc=g['Tc'], Pc=g['pc'], omega=g['w'], T=x, P=p); opts = []
            for ph in ['l', 'g']:
                if getattr(e, 'V_' + ph, None) is not None and getattr(e, 'Cp_dep_' + ph, None) is not None: opts.append((getattr(e, 'G_dep_' + ph), getattr(e, 'V_' + ph), getattr(e, 'Cp_dep_' + ph)))
            G, V, cd = min(opts); rho.append(1 / V); cps.append(c0 + cd)
        except Exception: rho.append(np.nan); cps.append(np.nan)
    return np.array(rho), np.array(cps)
Trs = np.linspace(0.8, 1.4, 601); PRATIOS = [1.05, 1.2, 1.5]
def truth_TP(g, T, P):
    rho, cps = [], []
    for x, p in zip(T, P):
        try: rho.append(CP.PropsSI('Dmolar', 'T', x, 'P', p, g['f'])); cps.append(CP.PropsSI('Cpmolar', 'T', x, 'P', p, g['f']))
        except Exception: rho.append(np.nan); cps.append(np.nan)
    return np.array(rho), np.array(cps)
rng = np.random.default_rng(0); folds = np.array_split(rng.permutation(len(data)), 5); res = []; curves = {}
for fi, f in enumerate(folds):
    tr = [data[i] for i in range(len(data)) if i not in set(f)]; net = train(tr)
    print(f"partición {fi} entrenada ({time.time()-t0:.0f}s)", flush=True)
    for i in f:
        g = data[i]; row = dict(f=g['f'])
        for pr_ in PRATIOS:
            T = Trs * g['Tc']; P = np.full_like(T, pr_ * g['pc'])
            rt, ct = truth_TP(g, T, P); rn, cn = predict_TP(net, g, T, P); rp, cpp = pr_TP(g, T, P)
            ok = np.isfinite(rt) & np.isfinite(ct); near = ok & (np.abs(Trs - 1) <= 0.1); far = ok & (np.abs(Trs - 1) > 0.1)
            for nm, (rr, cc) in {"red": (rn, cn), "PR": (rp, cpp)}.items():
                ec = np.abs(cc - ct) / ct * 100; er = np.abs(rr - rt) / rt * 100
                row[f"{nm}_cp_near_{pr_}"] = float(np.nanmedian(ec[near])); row[f"{nm}_cp_far_{pr_}"] = float(np.nanmedian(ec[far]))
                row[f"{nm}_rho_near_{pr_}"] = float(np.nanmedian(er[near])); row[f"{nm}_rho_far_{pr_}"] = float(np.nanmedian(er[far]))
                k = np.nanargmax(np.where(ok, ct, np.nan)); kp = np.nanargmax(np.where(ok, cc, np.nan)) if np.any(np.isfinite(cc[ok])) else k
                row[f"{nm}_peak_{pr_}"] = float(abs(np.nanmax(cc[ok]) - ct[k]) / ct[k] * 100); row[f"{nm}_peakT_{pr_}"] = float(abs(Trs[kp] - Trs[k]) * g['Tc'])
            if g['f'] in ('CarbonDioxide', 'CO2', 'Water', 'Propane', 'R134a', 'Ammonia', 'n-Pentane'): curves[(g['f'], pr_)] = dict(T=T, ct=ct, cn=cn, cp=cpp, rt=rt, rn=rn, rp=rp)
        res.append(row)
    print(f"partición {fi} evaluada ({time.time()-t0:.0f}s)", flush=True)
pickle.dump(dict(res=res, curves=curves, fluids=[g['f'] for g in data]), open(f'helm_fine_{BETA_C}.pkl', 'wb'))
print("\n=== Fluidos NUNCA vistos (%d). Mediana del error, isobaras supercríticas ===" % len(res))
for pr_ in PRATIOS:
    print(f"\nP = {pr_} Pc")
    for q, lab in [("cp_near", "Cp cerca (|T/Tc-1|<=0.1)"), ("cp_far", "Cp lejos"), ("peak", "altura del pico de Cp"), ("rho_near", "densidad cerca"), ("rho_far", "densidad lejos")]:
        print(f"   {lab:28s} red: {np.nanmedian([r[f'red_{q}_{pr_}'] for r in res]):6.1f}%   Peng-Robinson: {np.nanmedian([r[f'PR_{q}_{pr_}'] for r in res]):6.1f}%")
    print(f"   {'posición del pico (K)':28s} red: {np.nanmedian([r[f'red_peakT_{pr_}'] for r in res]):6.1f}    Peng-Robinson: {np.nanmedian([r[f'PR_peakT_{pr_}'] for r in res]):6.1f}")
NONCL = ['Water', 'CarbonDioxide', 'Methane', 'Ethylene']
sub = [r for r in res if r['f'] in NONCL]
print("\n=== Solo fluidos con referencia NO clasica:", [r['f'] for r in sub])
for pr_ in PRATIOS:
    print(f"P = {pr_} Pc  altura pico  red: {np.nanmedian([r[f'red_peak_{pr_}'] for r in sub]):6.1f}%  PR: {np.nanmedian([r[f'PR_peak_{pr_}'] for r in sub]):6.1f}%   | Cp cerca red: {np.nanmedian([r[f'red_cp_near_{pr_}'] for r in sub]):5.1f}%  PR: {np.nanmedian([r[f'PR_cp_near_{pr_}'] for r in sub]):5.1f}%")
print("FIN")
