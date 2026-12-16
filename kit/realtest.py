"""PRIMERA PRUEBA REAL: Helmholtz neuronal (entrenada SOLO con fluidos CoolProp) vs mediciones experimentales ThermoML
de compuestos SIN tablas CoolProp (Modo A: Tc, Pc, Vc, omega de bases publicas). Linea base: Peng-Robinson con los mismos datos.
Propiedades: densidad, Cp, velocidad del sonido (liquido, gas, supercritico)."""
import numpy as np, pandas as pd, torch, torch.nn as nn, pickle, time, warnings, sys; warnings.filterwarnings('ignore')
import CoolProp, CoolProp.CoolProp as CP
from thermo import PR
torch.set_num_threads(2); R = 8.314462618; t0 = time.time(); BETA_C = 0.326
SKIP = {'Helium', 'Hydrogen', 'ParaHydrogen', 'OrthoHydrogen', 'Deuterium', 'ParaDeuterium', 'OrthoDeuterium', 'Neon', 'Air'}
# ---------------- 1. datos de entrenamiento (CoolProp), rango ampliado a bajas T (liquido frio)
def gen(f):
    a = CP.AbstractState('HEOS', f); Tc, rc, pc = a.T_critical(), a.rhomolar_critical(), a.p_critical()
    w = a.acentric_factor(); Zc = pc / (rc * R * Tc); X, Yd = [], []
    trmin = max(a.Ttriple() / Tc, 0.35)
    grids = [(np.linspace(trmin, 2.0, 44), 10 ** np.linspace(np.log10(0.005), np.log10(3.8), 46)), (np.linspace(0.93, 1.25, 30), np.linspace(0.35, 2.1, 30))]
    for Trs_, ds_ in grids:
        for Tr in Trs_:
            T = Tr * Tc; lo = hi = None
            if T < Tc * 0.999:
                try: a.update(CoolProp.QT_INPUTS, 0, T); hi = a.rhomolar() / rc; a.update(CoolProp.QT_INPUTS, 1, T); lo = a.rhomolar() / rc
                except Exception: continue
            for dl in ds_:
                if lo is not None and lo * 1.02 < dl < hi * 0.98: continue
                try:
                    a.update(CoolProp.DmolarT_INPUTS, dl * rc, T)
                    if a.p() <= 0 or a.p() > 60 * pc: continue
                    v = [a.alphar(), a.dalphar_dDelta(), a.d2alphar_dTau2(), a.d2alphar_dDelta2(), a.d2alphar_dDelta_dTau()]
                    if np.all(np.isfinite(v)): X.append([Tc / T, dl]); Yd.append(v)
                except Exception: pass
    return dict(f=f, w=w, Zc=Zc, X=np.array(X, np.float32), Y=np.array(Yd, np.float32))
data = []
for f in CP.FluidsList():
    if f in SKIP: continue
    try:
        g = gen(f)
        if len(g['X']) > 300: data.append(g)
    except Exception: pass
D = np.array([[g['w'], g['Zc']] for g in data]); Dm, Ds = D.mean(0), D.std(0)
print(f"entrenamiento: {len(data)} fluidos CoolProp, {sum(len(g['X']) for g in data)} estados ({time.time()-t0:.0f}s)", flush=True)
# ---------------- 2. modelo (igual al mejor del piloto: regular + termino critico no analitico, beta universal)
class HelmNet(nn.Module):
    def __init__(s, h=96):
        super().__init__(); s.enc = nn.Sequential(nn.Linear(2, 32), nn.Tanh(), nn.Linear(32, 16))
        s.f = nn.Sequential(nn.Linear(19, h), nn.Tanh(), nn.Linear(h, h), nn.Tanh(), nn.Linear(h, h), nn.Tanh(), nn.Linear(h, 1))
        s.K = 2; s.crit = nn.Linear(16, 5 * s.K); s.register_buffer('bexp', torch.tensor([0.85, 0.95]))
        with torch.no_grad(): s.crit.weight.mul_(0.05); s.crit.bias.zero_()
    def alphar(s, tau, delta, d):
        z = s.enc(d); A = delta * s.f(torch.cat([tau[:, None], delta[:, None], torch.log(delta)[:, None], z], 1)).squeeze(1)
        c = s.crit(z).view(-1, 5, s.K); n = 0.5 * torch.tanh(c[:, 0]); Ak = 0.5 * torch.exp(c[:, 1]); Bk = 0.5 * torch.exp(c[:, 2])
        Ck = 15 * torch.exp(c[:, 3]); Dk = 400 * torch.exp(c[:, 4]); dd2 = (delta[:, None] - 1) ** 2 + 1e-10
        theta = (1 - tau[:, None]) + Ak * dd2 ** (1 / (2 * BETA_C)); Dl = theta ** 2 + Bk * dd2 ** 3.5 + 1e-10
        psi = torch.exp(-Ck * dd2 - Dk * (tau[:, None] - 1) ** 2)
        return A + (n * Dl ** s.bexp * delta[:, None] * psi).sum(1)
    def derivs(s, tau, delta, d, second=True):
        tau = tau.clone().requires_grad_(True); delta = delta.clone().requires_grad_(True)
        A = s.alphar(tau, delta, d); g = lambda y, x: torch.autograd.grad(y.sum(), x, create_graph=True)[0]
        Ad = g(A, delta)
        if not second: return A, Ad
        At = g(A, tau); return A, Ad, g(At, tau), g(Ad, delta), g(Ad, tau)
T_ = lambda v: torch.tensor(np.asarray(v), dtype=torch.float32)
X = np.concatenate([g['X'] for g in data]); Y = np.concatenate([g['Y'] for g in data])
Dd = np.concatenate([np.tile((np.array([g['w'], g['Zc']]) - Dm) / Ds, (len(g['X']), 1)) for g in data]).astype(np.float32)
tau_, de_ = X[:, 0], X[:, 1]
S = np.stack([Y[:, 0], de_ * Y[:, 1], tau_ ** 2 * Y[:, 2], de_ ** 2 * Y[:, 3], de_ * tau_ * Y[:, 4]], 1); sc = S.std(0)
torch.manual_seed(0); rng = np.random.default_rng(0); net = HelmNet(); ITERS = 6000
opt = torch.optim.Adam(net.parameters(), lr=2e-3); sch = torch.optim.lr_scheduler.CosineAnnealingLR(opt, ITERS)
for it in range(ITERS):
    b = rng.integers(0, len(X), 4096); t, dl, dd = T_(tau_[b]), T_(de_[b]), T_(Dd[b])
    A, Ad, Att, Add, Adt = net.derivs(t, dl, dd)
    P = torch.stack([A, dl * Ad, t ** 2 * Att, dl ** 2 * Add, dl * t * Adt], 1)
    loss = (((P - T_(S[b])) / T_(sc)) ** 2).mean()
    Kt = torch.clamp(1 + 2 * T_(S[b][:, 1]) + T_(S[b][:, 3]), min=1e-4); Kp = torch.clamp(1 + 2 * dl * Ad + dl ** 2 * Add, min=1e-4)
    loss = loss + 0.1 * ((torch.log(Kp) - torch.log(Kt)) ** 2).mean()
    opt.zero_grad(); loss.backward(); torch.nn.utils.clip_grad_norm_(net.parameters(), 1.0); opt.step(); sch.step()
    if it % 1000 == 0: print(f"  iter {it} loss {loss.item():.4f} ({time.time()-t0:.0f}s)", flush=True)
torch.save(dict(state=net.state_dict(), Dm=Dm, Ds=Ds), 'realtest_net.pt')
# ---------------- 3. datos experimentales de prueba
sup = pickle.load(open('thermoml_support.pkl', 'rb'))
ex = pd.read_csv('thermoml_clean.csv.gz', low_memory=False)
ex = ex[ex['p'].isin(['rho', 'cp', 'w']) & ex['fase'].isin(['liquido', 'gas', 'fluido'])]
ok_k = {k for k, r in sup.items() if not r['en_coolprop'] and 'rhoc_mol' in r and 'cp0_v' in r and np.isfinite(r.get('M', np.nan))
        and all(np.isfinite([r['Tc'], r['Pc'], r['Vc'], r['omega']]))}
ex = ex[ex['inchikey'].isin(ok_k)]
ex = ex.groupby(['inchikey', 'p', 'fase'], group_keys=False).apply(lambda g: g.sample(min(len(g), 25), random_state=0)).reset_index(drop=True)
print(f"prueba: {len(ex)} mediciones de {ex['inchikey'].nunique()} compuestos SIN tablas CoolProp ({time.time()-t0:.0f}s)", flush=True)
def cp0_at(r, T): return np.interp(T, r['cp0_T'][np.isfinite(r['cp0_v'])], r['cp0_v'][np.isfinite(r['cp0_v'])])
# ---------------- 4. prediccion de la red: densidad por P(delta)=P (raiz de menor Gibbs), luego derivadas en la raiz
grid = 10 ** np.linspace(-3.3, np.log10(3.9), 300)
def net_predict(rows):
    out = []
    for _, x in rows.iterrows():
        r = sup[x['inchikey']]; Tc = r['Tc']; rc = r['rhoc_mol']; T = x['T_K']; Pp = x['P_kPa'] * 1000
        dd = T_((np.array([r['omega'], r['Pc'] / (rc * R * Tc)]) - Dm) / Ds)[None].expand(len(grid), 2); tau = Tc / T
        A, Ad = [v.detach().numpy() for v in net.derivs(T_(np.full(len(grid), tau)), T_(grid), dd, second=False)]
        pr = grid * rc * R * T * (1 + grid * Ad); idx = np.where(np.diff(np.sign(pr - Pp)) != 0)[0]
        if len(idx) == 0: out.append((np.nan,) * 3); continue
        roots = [grid[i] + (grid[i + 1] - grid[i]) * (Pp - pr[i]) / (pr[i + 1] - pr[i]) for i in idx]
        if x['fase'] == 'liquido': roots = [rt for rt in roots if rt > 1.0] or roots
        if x['fase'] == 'gas': roots = [rt for rt in roots if rt < 1.0] or roots
        gib = [np.log(rt) + np.interp(rt, grid, A) + rt * np.interp(rt, grid, Ad) for rt in roots]; dl = roots[int(np.argmin(gib))]
        A1, Ad1, Att, Add, Adt = [v.item() for v in net.derivs(T_([tau]), T_([dl]), dd[:1])]
        cv = cp0_at(r, T) / R - 1 - tau ** 2 * Att; num = (1 + dl * Ad1 - dl * tau * Adt) ** 2; K = 1 + 2 * dl * Ad1 + dl ** 2 * Add
        rho = dl * rc * r['M']; cp = (cv + num / K) * R; w2 = R * T / r['M'] * (K + num / cv)
        out.append((rho, cp, np.sqrt(w2) if w2 > 0 else np.nan))
    return np.array(out)
def pr_predict(rows):
    out = []
    for _, x in rows.iterrows():
        r = sup[x['inchikey']]; T = x['T_K']; Pp = x['P_kPa'] * 1000
        try:
            e = PR(Tc=r['Tc'], Pc=r['Pc'], omega=r['omega'], T=T, P=Pp); opts = []
            for ph in ['l', 'g']:
                if getattr(e, 'V_' + ph, None) is not None: opts.append((getattr(e, 'G_dep_' + ph), ph))
            if x['fase'] == 'liquido' and any(p == 'l' for _, p in opts): ph = 'l'
            elif x['fase'] == 'gas' and any(p == 'g' for _, p in opts): ph = 'g'
            else: ph = min(opts)[1]
            V = getattr(e, 'V_' + ph); c0 = cp0_at(r, T); Cp = c0 + getattr(e, 'Cp_dep_' + ph); Cv = (c0 - R) + getattr(e, 'Cv_dep_' + ph)
            dPdV = getattr(e, 'dP_dV_' + ph); w2 = -V ** 2 / r['M'] * (Cp / Cv) * dPdV
            out.append((r['M'] / V, Cp, np.sqrt(w2) if w2 > 0 else np.nan))
        except Exception: out.append((np.nan,) * 3)
    return np.array(out)
pn = net_predict(ex); print(f"red lista ({time.time()-t0:.0f}s)", flush=True)
pp = pr_predict(ex); print(f"Peng-Robinson listo ({time.time()-t0:.0f}s)", flush=True)
col = {'rho': 0, 'cp': 1, 'w': 2}
ex['pred_red'] = [pn[i, col[p]] for i, p in enumerate(ex['p'])]; ex['pred_PR'] = [pp[i, col[p]] for i, p in enumerate(ex['p'])]
ex['err_red'] = (ex['pred_red'] - ex['value']).abs() / ex['value'] * 100; ex['err_PR'] = (ex['pred_PR'] - ex['value']).abs() / ex['value'] * 100
ex['Tr'] = ex['T_K'] / ex['inchikey'].map(lambda k: sup[k]['Tc'])
ex.to_csv('realtest_results.csv.gz', index=False)
lab = {'rho': 'Densidad', 'cp': 'Cp', 'w': 'Velocidad del sonido'}
print("\n=== MEDICIONES REALES, compuestos SIN tablas CoolProp (mediana por compuesto, luego mediana) ===")
for (p, f), g in ex.groupby(['p', 'fase']):
    c = g.groupby('inchikey')[['err_red', 'err_PR']].median()
    cov = g['err_red'].notna().mean() * 100
    print(f"{lab[p]:22s} {f:8s} compuestos {len(c):4d} | red {c['err_red'].median():6.1f}%   PR {c['err_PR'].median():6.1f}%  | red gana en {100*(c['err_red']<c['err_PR']).mean():3.0f}% de compuestos | cobertura red {cov:3.0f}%")
print("\nPor rango de Tr (liquidos, densidad):")
g = ex[(ex['p'] == 'rho') & (ex['fase'] == 'liquido')]
for lo, hi in [(0, 0.45), (0.45, 0.55), (0.55, 0.7), (0.7, 0.9), (0.9, 2)]:
    s = g[(g['Tr'] >= lo) & (g['Tr'] < hi)]
    if len(s): print(f"  Tr {lo:.2f}-{hi:.2f}: n={len(s):5d}  red {s['err_red'].median():5.1f}%  PR {s['err_PR'].median():5.1f}%")
print("FIN")
