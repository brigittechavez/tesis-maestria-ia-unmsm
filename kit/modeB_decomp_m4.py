"""DESCOMPOSICION DEL ERROR de presion de vapor en compuestos NUNCA vistos.
Pregunta: el error de prueba (14%) viene de (a) el 'traductor' molecula -> constantes (GNN) o (b) la forma de la funcion de Helmholtz?
  1) normal: constantes de la GNN (como siempre)
  2) oraculo: constantes MEDIDAS de las bases de datos (Tc, Pc, Vc, omega) con la misma red
  3) ajuste por compuesto (solo diagnostico de CAPACIDAD): se congela TODO y se ajustan solo 1 o 4 numeros por compuesto
     (Tc, o Tc+Pc+Vc+omega) con la mitad de sus datos de Psat; se evalua en la OTRA mitad.
Si (3) baja a ~5%, la funcion SI puede representar la presion de vapor y el cuello de botella es el traductor molecula->parametros."""
import os
exec(open('modeB_tb_m4.py').read())   # [M4] DSRM: copia de modeB_decomp.py que usa modeB_tb_m4.py (WGAS, WVAP)
torch.save({'gnn': gnn.state_dict(), 'net': net.state_dict()}, f'decomp_{TAG}_f{FOLD}.pt')
if os.environ.get('SKIPDIAG'): sys.exit(0)
for p_ in list(gnn.parameters()) + list(net.parameters()): p_.requires_grad_(False)
_gf = gnn_full; MODE = {'m': None}; ORA = set(); PIDX = {}; PAR = torch.zeros(1, 4); MASK = torch.ones(4)
def consts(keys, with_emb=False):
    y, e = _gf([G[k] for k in keys]); y = y * SDG + MU
    if MODE['m'] == 'oracle':
        yt = torch.tensor([[np.log(supA[k]['Tc']), np.log(supA[k]['Pc']), np.log(supA[k]['Vc']), supA[k]['omega']] if k in ORA else [np.nan] * 4 for k in keys], dtype=torch.float32)
        y = torch.where(torch.isfinite(yt), yt, y)
    elif MODE['m'] == 'fit':
        ix = [PIDX.get(k, -1) for k in keys]; m = torch.tensor([float(i >= 0) for i in ix])
        y = y + PAR[torch.tensor([max(i, 0) for i in ix])] * MASK * m[:, None]
    out = (torch.exp(y[:, 0]), torch.exp(y[:, 1]), torch.exp(y[:, 2]), y[:, 3])
    return out + (e,) if with_emb else out
def med(df, col): return df.groupby('inchikey')[col].median().median()
te_ps['half'] = te_ps.groupby('inchikey').cumcount() % 2
ev = te_ps[te_ps['half'] == 1].reset_index(drop=True); fitd = te_ps[te_ps['half'] == 0].reset_index(drop=True)
ev = ev[ev['inchikey'].isin(set(fitd['inchikey']))].reset_index(drop=True)
res = {}
MODE['m'] = None; _, e0 = psat_eval(ev); ev['e_normal'] = np.abs(e0); res['normal'] = med(ev, 'e_normal')
for k in set(ev['inchikey']):
    r = supA.get(k, {})
    if all(np.isfinite(float(r.get(c, np.nan) or np.nan)) for c in ('Tc', 'Pc', 'Vc', 'omega')): ORA.add(k)
MODE['m'] = 'oracle'; _, e1 = psat_eval(ev); ev['e_oracle'] = np.abs(e1); res['oraculo'] = med(ev, 'e_oracle')
print(f"  compuestos de prueba con constantes medidas: {len(ORA)} de {ev['inchikey'].nunique()}", flush=True)
keys_fit = sorted(set(fitd['inchikey'])); PIDX = {k: i for i, k in enumerate(keys_fit)}
for name, mask in [('ajuste_1(Tc)', [1., 0., 0., 0.]), ('ajuste_4', [1., 1., 1., 1.])]:
    MODE['m'] = 'fit'; MASK = torch.tensor(mask); PAR = torch.zeros(len(keys_fit), 4, requires_grad=True)
    opt_f = torch.optim.Adam([PAR], lr=0.01)
    for it in range(300):
        if it % 30 == 0: fL, fV = two_roots(fitd, fitd['value'].values); okf = np.where(np.isfinite(fL))[0]
        e_f = torch.clamp(dgibbs(fitd.iloc[okf], fL[okf], fV[okf], fitd['value'].values[okf]), -1, 1)
        l_f = nn.functional.smooth_l1_loss(e_f, torch.zeros_like(e_f), beta=0.02) + 1e-3 * (PAR ** 2).sum(1).mean()
        opt_f.zero_grad(); l_f.backward(); opt_f.step()
    _, e2 = psat_eval(ev); ev['e_' + name] = np.abs(e2); res[name] = med(ev, 'e_' + name)
    dT = (PAR.detach()[:, 0].abs().median().item()) * 100
    print(f"  {name}: cambio mediano de Tc necesario = {dT:.1f}%", flush=True)
ev['Tc_err_gnn'] = ev['inchikey'].map(lambda k: abs(supB2[k]['Tc'] - supA[k]['Tc']) / supA[k]['Tc'] * 100 if k in supB2 and k in ORA else np.nan)
cc = ev.groupby('inchikey')[['e_normal', 'Tc_err_gnn']].median().dropna()
print(f"  correlacion (Spearman) error Psat vs error Tc de la GNN, por compuesto: {cc.corr('spearman').iloc[0, 1]:.2f} (n={len(cc)})")
ev.to_csv(f'decomp_{TAG}_f{FOLD}.csv.gz', index=False)
print("  RESUMEN (prueba, mitad de evaluacion, mediana por compuesto):")
for k, v in res.items(): print(f"    {k:14s} {v:5.1f}%")
