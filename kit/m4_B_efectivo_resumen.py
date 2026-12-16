"""M4, descriptivo (fuera de la regla). Resume m4val_Bef_f{90..95}.csv. Solo usa estados donde delta = 0,005 es vapor en CoolProp
(T >= Tc o 0,005 rho_c menor que la densidad del vapor saturado); a Tr bajo ese delta cae dentro de la zona de dos fases.
Ensamble = promedio de las 3 semillas; error relativo absoluto frente a (Z - 1)/rho de CoolProp al mismo delta; mediana por fluido.
Salida m4_B_efectivo_resumen.csv y m4_B_efectivo_salida.txt"""
import numpy as np, pandas as pd, CoolProp.CoolProp as CP
from scipy.stats import wilcoxon
L = []; R = {}
def vapor(fl, T):
    Tc = CP.PropsSI('Tcrit', fl); rc = CP.PropsSI('rhomolar_critical', fl)
    return True if T >= Tc else 0.005 * rc < CP.PropsSI('Dmolar', 'T', T, 'Q', 1, fl)
for nom, Fs in (('control', (90, 91, 92)), ('M4', (93, 94, 95))):
    d = pd.concat([pd.read_csv(f'm4val_Bef_f{F}.csv').assign(F=F) for F in Fs]); d = d[[vapor(f, T) for f, T in zip(d.fluido, d.T_K)]]
    d['e'] = (d.B_ef_modelo / d.B_ef_ref - 1).abs() * 100
    sem = [d[d.F == F].groupby('fluido')['e'].median().median() for F in Fs]
    e = d.groupby(['fluido', 'Tr'], as_index=False)[['B_ef_modelo', 'B_ef_ref']].mean(); e['e'] = (e.B_ef_modelo / e.B_ef_ref - 1).abs() * 100
    e['s'] = (e.B_ef_modelo / e.B_ef_ref - 1) * 100
    pf = e.groupby('fluido')['e'].median(); R[nom] = pf
    L.append(f"{nom}: estados {len(e)} | B efectivo, mediana por fluido {pf.median():.1f} % (p90 {pf.quantile(.9):.1f}, max {pf.max():.1f}; con signo {e.groupby('fluido')['s'].median().median():+.1f} %) | por semilla {' / '.join(f'{x:.1f}' for x in sem)}")
x = pd.DataFrame(R); x.to_csv('m4_B_efectivo_resumen.csv')
L.append(x.round(1).sort_values('M4', ascending=False).to_string()); L.append(f"Wilcoxon M4 frente al control (11 fluidos) p = {wilcoxon(x['M4'], x['control']).pvalue:.4f}")
t = '\n'.join(L); print(t); open('m4_B_efectivo_salida.txt', 'w', encoding='utf-8').write(t + '\n')
