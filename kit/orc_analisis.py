"""ORC-2 y ORC-3: comparacion de nuestro modelo + Tb (ensamble de 3 semillas) y SPT-PC-SAFT + Tb contra la referencia de CoolProp,
con la estadistica de PREREGISTRO_ORC.md. Lee orc_props_*.csv y orc_ciclo_*.csv. Escribe orc_tablas.md y orc_*_resumen.csv."""
import sys, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from scipy.stats import wilcoxon, kendalltau
SEM = [50, 51, 52]
FL = pd.read_csv('orc_fluidos.csv'); G14 = dict(zip(FL['fluido'], FL['inchikey'].str[:14]))
NOM = {'psat': 'Presión de vapor', 'rhoL': 'Densidad líquido saturado', 'rhoV': 'Densidad vapor saturado', 'rhoV_sobre': 'Densidad vapor sobrecalentado',
       'cpL': 'Cp líquido saturado', 'cpV': 'Cp vapor saturado', 'cpV_sobre': 'Cp vapor sobrecalentado', 'dhvap': 'Entalpía de vaporización',
       'wL': 'Vel. sonido líquido saturado', 'wV': 'Vel. sonido vapor saturado', 'wV_sobre': 'Vel. sonido vapor sobrecalentado'}
def holm(p):
    p = np.asarray(p, float); o = [i for i in np.argsort(p) if np.isfinite(p[i])]; m = len(o); adj = np.full(len(p), np.nan); run = 0.0
    for r, i in enumerate(o): run = max(run, min(1.0, (m - r) * p[i])); adj[i] = run
    return adj
def stats(a, b):
    """a, b: errores por grupo (modelo, SPT). Wilcoxon bilateral, biserial de rangos (positivo = modelo peor), IC bootstrap de la mediana de a-b"""
    d = np.asarray(a) - np.asarray(b); n = len(d)
    if n < 10: return dict(n=n, p=np.nan, biserial=np.nan, dif=np.median(d) if n else np.nan, ic_lo=np.nan, ic_hi=np.nan)
    p = wilcoxon(a, b).pvalue if np.any(d != 0) else 1.0
    rk = pd.Series(np.abs(d)).rank().values; rb = 2 * rk[d > 0].sum() / rk.sum() - 1
    rng = np.random.default_rng(0); bs = [np.median(d[rng.integers(0, n, n)]) for _ in range(2000)]
    return dict(n=n, p=p, biserial=rb, dif=np.median(d), ic_lo=np.percentile(bs, 2.5), ic_hi=np.percentile(bs, 97.5))
K = ['fluido', 'prop', 'estado', 'T_K', 'P_Pa']
def leer(f):
    d = pd.read_csv(f); d['P_Pa'] = d['P_Pa'].fillna(-1.0); return d
ref = leer('orc_props_ref.csv').rename(columns={'valor': 'ref'}); spt = leer('orc_props_spt.csv').rename(columns={'valor': 'spt'})
mods = [leer(f'orc_props_mod_f{F}.csv').rename(columns={'valor': f'm{i}'}) for i, F in enumerate(SEM)]
D = ref.merge(spt, on=K)
for m in mods: D = D.merge(m, on=K)
mc = [f'm{i}' for i in range(len(SEM))]; D['ens'] = D[mc].mean(axis=1, skipna=False)
for c in mc + ['ens', 'spt']: D['e_' + c] = (D[c] - D['ref']).abs() / D['ref'].abs() * 100
D['g14'] = D['fluido'].map(G14)
out = []; porfl = []
for p in NOM:
    d = D[D['prop'] == p]
    cov = {c: d[c].notna().mean() * 100 for c in ['ens', 'spt'] + mc}
    v = d.dropna(subset=['e_ens', 'e_spt'])
    f = v.groupby('fluido')[['e_ens', 'e_spt'] + ['e_' + c for c in mc]].median(); f['g14'] = f.index.map(G14); porfl.append(f.assign(prop=p))
    g = f.groupby('g14').median(numeric_only=True)
    st = stats(g['e_ens'].values, g['e_spt'].values)
    sem_dif = [g['e_' + c].median() - g['e_spt'].median() for c in mc]
    out.append(dict(propiedad=NOM[p], clave=p, fluidos=len(f), grupos=len(g), modelo_ens=f['e_ens'].median(), spt=f['e_spt'].median(),
                    modelo_ens_grupos=g['e_ens'].median(), spt_grupos=g['e_spt'].median(), gana_pct=100 * (g['e_ens'] < g['e_spt']).mean(),
                    dif_sem=';'.join(f'{x:+.2f}' for x in sem_dif), mismo_signo=all(x > 0 for x in sem_dif) or all(x < 0 for x in sem_dif),
                    cob_modelo=cov['ens'], cob_spt=cov['spt'], **st))
P2 = pd.DataFrame(out); P2['p_holm'] = holm(P2['p'].values)
def lect(r):
    if r['n'] < 10: return 'descriptivo (n<10)'
    if r['p_holm'] < 0.05 and r['mismo_signo']: return 'gana' if r['dif'] < 0 else 'pierde'
    return 'empate'
P2['lectura'] = P2.apply(lect, axis=1); P2.to_csv('orc_props_resumen.csv', index=False); pd.concat(porfl).to_csv('orc_props_por_fluido.csv')
# ---------------- ORC-3
cr = pd.read_csv('orc_ciclo_ref.csv'); cs = pd.read_csv('orc_ciclo_spt.csv'); cm = [pd.read_csv(f'orc_ciclo_mod_f{F}.csv') for F in SEM]
V = ['eta_pct', 'W_kJ_kg_salmuera', 'P_evap_kPa', 'T_evap_C']
C = cr[['fluido', 'T_src_C', 'ok'] + V].rename(columns={v: v + '_ref' for v in V} | {'ok': 'ok_ref'})
C = C.merge(cs[['fluido', 'T_src_C', 'ok'] + V].rename(columns={v: v + '_spt' for v in V} | {'ok': 'ok_spt'}), on=['fluido', 'T_src_C'])
for i, m in enumerate(cm): C = C.merge(m[['fluido', 'T_src_C', 'ok'] + V].rename(columns={v: v + f'_m{i}' for v in V} | {'ok': f'ok_m{i}'}), on=['fluido', 'T_src_C'])
for v in V: C[v + '_ens'] = C[[v + f'_m{i}' for i in range(len(SEM))]].mean(axis=1, skipna=False)
for s in ['ens', 'spt'] + mc:
    C['err_eta_' + s] = (C['eta_pct_' + s] - C['eta_pct_ref']).abs()
    C['err_W_' + s] = (C['W_kJ_kg_salmuera_' + s] - C['W_kJ_kg_salmuera_ref']).abs() / C['W_kJ_kg_salmuera_ref'] * 100
    C['err_P_' + s] = (C['P_evap_kPa_' + s] - C['P_evap_kPa_ref']).abs() / C['P_evap_kPa_ref'] * 100
C['g14'] = C['fluido'].map(G14); C.to_csv('orc_ciclo_comparacion.csv', index=False)
o3 = []; rk = []
for T in sorted(C['T_src_C'].unique()):
    c = C[C['T_src_C'] == T]
    for met, nom in [('eta', 'Eficiencia (pp)'), ('W', 'Trabajo neto (%)'), ('P', 'Presión de evaporación (%)')]:
        v = c.dropna(subset=[f'err_{met}_ens', f'err_{met}_spt']); g = v.groupby('g14').median(numeric_only=True)
        st = stats(g[f'err_{met}_ens'].values, g[f'err_{met}_spt'].values)
        sem_dif = [g[f'err_{met}_{x}'].median() - g[f'err_{met}_spt'].median() for x in mc]
        o3.append(dict(T_fuente=T, metrica=nom, fluidos=len(v), grupos=len(g), modelo_ens=v[f'err_{met}_ens'].median(), spt=v[f'err_{met}_spt'].median(),
                       modelo_ens_grupos=g[f'err_{met}_ens'].median(), spt_grupos=g[f'err_{met}_spt'].median(), gana_pct=100 * (g[f'err_{met}_ens'] < g[f'err_{met}_spt']).mean(),
                       dif_sem=';'.join(f'{x:+.2f}' for x in sem_dif), mismo_signo=all(x > 0 for x in sem_dif) or all(x < 0 for x in sem_dif), **st))
    # orden de fluidos por trabajo neto por kg de salmuera (fluidos con resultado en las tres ecuaciones)
    v = c.dropna(subset=['W_kJ_kg_salmuera_ref', 'W_kJ_kg_salmuera_ens', 'W_kJ_kg_salmuera_spt'])
    r = dict(T_fuente=T, fluidos=len(v))
    best = v.loc[v['W_kJ_kg_salmuera_ref'].idxmax(), 'fluido']; top = set(v.nlargest(3, 'W_kJ_kg_salmuera_ref')['fluido'])
    for s in ['ens', 'spt'] + mc:
        col = 'W_kJ_kg_salmuera_' + s; vv = v.dropna(subset=[col])
        r['tau_' + s] = kendalltau(vv['W_kJ_kg_salmuera_ref'], vv[col]).statistic
        r['mejor_' + s] = vv.loc[vv[col].idxmax(), 'fluido']; r['top3_' + s] = len(top & set(vv.nlargest(3, col)['fluido']))
    r['mejor_ref'] = best; r['top3_ref'] = ', '.join(v.nlargest(3, 'W_kJ_kg_salmuera_ref')['fluido']); rk.append(r)
P3 = pd.DataFrame(o3); P3['p_holm'] = holm(P3['p'].values); P3['lectura'] = P3.apply(lect, axis=1); P3.to_csv('orc_ciclo_resumen.csv', index=False)
RK = pd.DataFrame(rk); RK.to_csv('orc_orden_resumen.csv', index=False)
pd.set_option('display.width', 250)
print(P2[['propiedad', 'fluidos', 'grupos', 'modelo_ens', 'spt', 'gana_pct', 'dif', 'ic_lo', 'ic_hi', 'p_holm', 'biserial', 'dif_sem', 'cob_modelo', 'cob_spt', 'lectura']].round(3).to_string(index=False))
print(P3[['T_fuente', 'metrica', 'fluidos', 'modelo_ens', 'spt', 'gana_pct', 'dif', 'ic_lo', 'ic_hi', 'p_holm', 'dif_sem', 'lectura']].round(3).to_string(index=False))
print(RK.to_string(index=False))
