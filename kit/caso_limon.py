"""FASE 5: caso aplicativo, aceite esencial de limon. Volatilidad relativa ideal (cociente de presiones de vapor de compuestos puros, sin
interaccion de mezcla) de limoneno frente a citral y frente a linalool entre 50 y 80 C, con nuestro modelo (ensamble de semillas), con
SPT-PC-SAFT recibiendo el mismo dato y con los datos experimentales de ThermoML cuando hay datos de los dos compuestos en ese rango.
Lee spt_modos_curva_f{F}.csv.gz. Uso: python caso_limon.py F1 F2 F3. Salidas: limon_componentes.csv, limon_volatilidad.csv."""
import sys, numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
FOLDS = [int(x) for x in sys.argv[1:]]
L = pd.read_csv('terpenos_lista.csv'); nm = L.set_index('inchikey')['name']
# componentes tipicos del aceite de limon presentes en la lista de terpenos (por nombre en terpenos_lista.csv)
COMP = {'limoneno': ['1-methyl-4-(1-methylethenyl)cyclohexene', '(R)-1-methyl-4-(1-methylethenyl)cyclohexene', '(S)-1-methyl-4-(1-methylethenyl)cyclohexene'],
        'alfa-pineno': ['2-pinene', '(S)-2-pinene', '(R)-2-pinene'], 'beta-pineno': ['.beta.-pinene', '(1S,5S)-6,6-dimethyl-2-methylenebicyclo[3.1.1]heptane'],
        'gamma-terpineno': ['1-methyl-4-(1-methylethyl)-1,4-cyclohexadiene'], 'mirceno': ['2-methyl-6-methylene-2,7-octadiene'],
        'citral': ['3,7-dimethyl-2,6-octadienal (cis+trans)'], 'linalool': ['3,7-dimethyl-1,6-octadien-3-ol'], 'geraniol': ['(E)-3,7-dimethyl-2,6-octadien-1-ol'],
        'p-cimeno': ['1-(1-methylethyl)-4-methylbenzene'], 'alfa-terpineol': ['.alpha.,.alpha.,4-trimethyl-3-cyclohexene-1-methanol'],
        'citronelal': ['(.+-.)-citronellal'], 'acetato de linalilo': ['linalool acetate']}
ik = {c: [k for k, n in nm.items() if n in ns] for c, ns in COMP.items()}
ex = pd.read_csv('thermoml_clean.csv.gz', low_memory=False); ps = ex[(ex['p'] == 'psat') & (ex['fase'] == 'liquido')]
Tg = np.arange(323.15, 353.16, 5.0)
cur = pd.concat([pd.read_csv(f'spt_modos_curva_f{F}.csv.gz').assign(semilla=i) for i, F in enumerate(FOLDS)], ignore_index=True)
comp = []; exp_curve = {}
for c, ks in ik.items():
    e = ps[ps['inchikey'].isin(ks)]
    r = dict(componente=c, inchikeys=len(ks), con_datos_psat=e['inchikey'].nunique(), n_psat=len(e), Tmin=e['T_K'].min() if len(e) else np.nan, Tmax=e['T_K'].max() if len(e) else np.nan,
             fuentes=e['doi'].nunique() if len(e) else 0)
    # curva experimental: ln P = A + B/T + C ln T ajustada con TODOS sus datos (enantiomeros juntos: misma presion de vapor), solo dentro de su rango de T
    if len(e) >= 4 and e['T_K'].nunique() >= 4:
        X = np.c_[np.ones(len(e)), 1 / e['T_K'].values, np.log(e['T_K'].values)]; co, *_ = np.linalg.lstsq(X, np.log(e['value'].values), rcond=None)
        res = np.log(e['value'].values) - X @ co; r['ajuste_rms_pct'] = 100 * np.sqrt(np.mean(res ** 2))
        exp_curve[c] = np.where((Tg >= e['T_K'].min()) & (Tg <= e['T_K'].max()), np.exp(co[0] + co[1] / Tg + co[2] * np.log(Tg)), np.nan)
    comp.append(r)
C = pd.DataFrame(comp); C.to_csv('limon_componentes.csv', index=False); print(C.to_string(index=False))
def curva(c, modo, col):
    """presion de vapor de 50 a 80 C del componente: para el modelo, promedio de semillas; enantiomeros/racemico promediados (misma molecula para la GNN)"""
    g = cur[(cur['modo'] == modo) & cur['inchikey'].isin(ik[c])]
    if g.empty: return np.full(len(Tg), np.nan)
    v = g.groupby(['semilla', 'inchikey', 'T_K'])[col].mean().groupby(['semilla', 'T_K']).mean().groupby('T_K').mean()
    return v.reindex(Tg, method='nearest', tolerance=0.01).values
rows = []
for modo in ('tb', 'psat1'):
    for b in ('citral', 'linalool'):
        am = curva('limoneno', modo, 'pred') / curva(b, modo, 'pred'); asp = curva('limoneno', modo, 'spt') / curva(b, modo, 'spt')
        ae = exp_curve.get('limoneno', np.full(len(Tg), np.nan)) / exp_curve.get(b, np.full(len(Tg), np.nan))
        for i, T in enumerate(Tg):
            rows.append(dict(modo=modo, par=f'limoneno/{b}', T_C=round(T - 273.15, 2), alfa_modelo=am[i], alfa_spt=asp[i], alfa_exp=ae[i],
                             err_modelo_pct=abs(am[i] - ae[i]) / ae[i] * 100 if np.isfinite(ae[i]) else np.nan, err_spt_pct=abs(asp[i] - ae[i]) / ae[i] * 100 if np.isfinite(ae[i]) else np.nan))
V = pd.DataFrame(rows); V.to_csv('limon_volatilidad.csv', index=False); print(V.round(3).to_string(index=False))
