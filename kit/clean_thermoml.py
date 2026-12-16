"""Etapa 1: limpieza de datos ThermoML (compuestos puros).
- propiedades: densidad, Cp, presion de vapor, velocidad del sonido, Cv, Cp en saturacion
- fase fluida unicamente; rangos fisicos; duplicados
- atipicos: por compuesto, se ajusta una curva suave y se marcan puntos con residuo > 5*MAD (desviacion robusta) y > umbral minimo
Salida: thermoml_clean.csv.gz + resumen de lo eliminado y por que."""
import pandas as pd, numpy as np, warnings; warnings.filterwarnings('ignore')
d = pd.read_csv('thermoml_pure_smiles.csv.gz', low_memory=False)
for c in ['T_K', 'P_kPa', 'value', 'uncert']: d[c] = pd.to_numeric(d[c], errors='coerce')
PROPS = {'Mass density, kg/m3': 'rho', 'Molar heat capacity at constant pressure, J/K/mol': 'cp', 'Vapor or sublimation pressure, kPa': 'psat',
         'Speed of sound, m/s': 'w', 'Molar heat capacity at constant volume, J/K/mol': 'cv', 'Molar heat capacity at saturation pressure, J/K/mol': 'csat'}
log = []; n0 = len(d)
d = d[d['prop'].isin(PROPS)].copy(); d['p'] = d['prop'].map(PROPS); log.append(('otras propiedades', n0 - len(d)))
ph = d['prop_phase'].fillna('')
bad_phase = ph.str.contains('Crystal|Glass|Solid|Liquid crystal', regex=True); log.append(('fase sólida', int(bad_phase.sum()))); d = d[~bad_phase]
d['fase'] = np.select([ph[~bad_phase].str.startswith('Liquid'), ph[~bad_phase].str.startswith('Gas'), ph[~bad_phase].str.contains('Fluid|supercritical', case=False)], ['liquido', 'gas', 'fluido'], 'otro')
n = len(d); d = d[d['smiles'].notna() & d['T_K'].notna() & d['value'].notna() & (d['value'] > 0)]; log.append(('sin estructura, T o valor', n - len(d)))
RNG = {'rho': (0.01, 3500), 'cp': (5, 5000), 'psat': (1e-12, 1e6), 'w': (20, 5000), 'cv': (5, 5000), 'csat': (5, 5000)}
n = len(d); ok = np.ones(len(d), bool)
for p, (lo, hi) in RNG.items(): m = (d['p'] == p).values; ok[m] &= d['value'].values[m] >= lo; ok[m] &= d['value'].values[m] <= hi
ok &= (d['T_K'] > 10).values & (d['T_K'] < 2000).values
d = d[ok]; log.append(('fuera de rango físico', n - len(d)))
n = len(d); d = d.drop_duplicates(['inchikey', 'p', 'T_K', 'P_kPa', 'value']); log.append(('duplicados exactos', n - len(d)))
need_P = d['p'].isin(['rho', 'cp', 'w', 'cv']) & d['P_kPa'].isna() & (d['fase'] != 'liquido')
n = len(d); d = d[~need_P]; log.append(('gas/fluido sin presión', n - len(d)))
# liquido sin presion reportada: se asume ~presion atmosferica/saturacion (efecto pequeno en liquidos) y se marca
d['P_asumida'] = d['P_kPa'].isna(); d.loc[d['P_asumida'], 'P_kPa'] = 101.325

def robust_flag(sub, X, y, rel_min):
    """ajuste por minimos cuadrados + marca de atipicos iterativa (2 pasadas)"""
    keep = np.ones(len(y), bool)
    for _ in range(2):
        if keep.sum() <= X.shape[1] + 2: return np.zeros(len(y), bool)
        coef, *_ = np.linalg.lstsq(X[keep], y[keep], rcond=None); r = y - X @ coef
        mad = np.median(np.abs(r[keep] - np.median(r[keep]))) * 1.4826 + 1e-12
        keep = ~((np.abs(r) > 5 * mad) & (np.abs(r) > rel_min))
    return ~keep
d['atipico'] = False; d['revisado'] = False
for (k, p, f), g in d.groupby(['inchikey', 'p', 'fase']):
    if len(g) < 6: continue
    T = g['T_K'].values; P = np.log(g['P_kPa'].values.clip(1e-6)); y = np.log(g['value'].values)
    if p == 'psat': X = np.stack([np.ones_like(T), 1 / T, np.log(T)], 1); rel = 0.05          # Antoine/Clapeyron extendido, 5 %
    elif f == 'liquido' and p in ('rho', 'w', 'cp', 'csat'):
        X = np.stack([np.ones_like(T), T, T ** 2, P, P * T], 1); rel = {'rho': 0.005, 'w': 0.01}.get(p, 0.02)
    else: continue
    flag = robust_flag(g, X, y, rel); d.loc[g.index, 'revisado'] = True; d.loc[g.index[flag], 'atipico'] = True
log.append(('atípicos (curva por compuesto)', int(d['atipico'].sum())))
d = d[~d['atipico']]
cols = ['doi', 'year', 'inchikey', 'smiles', 'name', 'formula', 'p', 'fase', 'T_K', 'P_kPa', 'P_asumida', 'value', 'uncert', 'revisado']
d[cols].to_csv('thermoml_clean.csv.gz', index=False)
print("=== LIMPIEZA ===")
for a, b in log: print(f"  eliminados por {a:32s}: {b:8d}")
print(f"\n  quedan {len(d)} datos de {d['inchikey'].nunique()} compuestos")
print("\n  por propiedad y fase (datos / compuestos):")
print(d.groupby(['p', 'fase']).agg(datos=('value', 'size'), compuestos=('inchikey', 'nunique')).to_string())
print(f"\n  % revisados con curva por compuesto: {100 * d['revisado'].mean():.0f}%   | líquidos con P asumida: {int(d['P_asumida'].sum())}")
print("FIN LIMPIEZA")
