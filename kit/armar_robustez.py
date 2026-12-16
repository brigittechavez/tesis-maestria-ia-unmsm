"""Arma ROBUSTEZ.md desde robustez.csv, robustez_umbral.csv, familias_v2.csv y familias_v2_raiz.csv (sin cifras a mano en las tablas)
mas el texto de robustez_texto.md (marcadores {T1}, {T2}, {T3})."""
import numpy as np, pandas as pd
c = lambda x, d=2: '' if not np.isfinite(x) else f'{x:.{d}f}'.replace('.', ',')
NF = {'HC_alifaticos': 'HC alifáticos', 'halogenados': 'Halogenados', 'HC_aromaticos': 'HC aromáticos', 'nitrogenados': 'Nitrogenados', 'esteres': 'Ésteres',
      'alcoholes': 'Alcoholes', 'cetonas_aldehidos': 'Cetonas y aldehídos', 'eteres': 'Éteres', 'terpenos': 'Terpenos'}
NP = {'psat': 'Presión de vapor', 'rho': 'Densidad', 'cp': 'Cp', 'w': 'Velocidad del sonido'}
o = pd.read_csv('familias_v2.csv'); r = pd.read_csv('familias_v2_raiz.csv'); o = o[o.conjunto == 'sin CoolProp']; r = r[r.conjunto == 'sin CoolProp']
k = ['familia', 'propiedad']; t = r.merge(o[k + ['modelo_ensamble', 'lectura']], on=k, suffixes=('', '_orig'))
T1 = ['| Familia | Propiedad | Moléculas | Ensamble, raíz corregida (%) | Media de las 3 semillas (%) | DE entre semillas (%) | SPT + Tb (%) | Lectura (corregida) | Ensamble, regla original (%) | Lectura (original) |', '|---|---|---|---|---|---|---|---|---|---|']
for _, x in t.iterrows():
    T1.append(f"| {NF[x.familia]} | {NP[x.propiedad]} | {int(x.moleculas)} | {c(x.modelo_ensamble)} | {c(x.modelo_media_sem)} | {c(x.modelo_de_sem)} | {c(x.spt_tb)} | {x.lectura} | {c(x.modelo_ensamble_orig)} | {x.lectura_orig} |")
R = pd.read_csv('robustez.csv'); U = pd.read_csv('robustez_umbral.csv')
s = R[R.analisis == 'spearman']; T2 = ['| Propiedad | Moléculas (corregida) | ρ de Spearman, raíz corregida | p | ρ, regla original | p |', '|---|---|---|---|---|---|']
for p in NP:
    a = s[(s.regla == 'corregida') & (s.propiedad == p)].iloc[0]; b = s[(s.regla == 'original') & (s.propiedad == p)].iloc[0]
    T2.append(f"| {NP[p]} | {int(a.n)} | {c(a.rho)} | {a.p:.1g} | {c(b.rho)} | {b.p:.1g} |")
d = R[R.analisis == 'dominio']
T3 = ['| Regla | Propiedad | Umbral (%) | Moléculas de validación | Rechazadas | Error aceptadas (%) [IC 95 %] | Error rechazadas (%) [IC 95 %] | Percentil 90 aceptadas / rechazadas (%) |', '|---|---|---|---|---|---|---|---|']
for regla in ('corregida', 'original'):
    for p in NP:
        x = d[(d.regla == regla) & (d.propiedad == p)].iloc[0]; u = U[(U.regla == regla) & (U.propiedad == p)].iloc[0]
        ic = lambda z: '[' + '; '.join(c(float(v)) for v in z.split(';')) + ']'
        T3.append(f"| {regla} | {NP[p]} | {c(x.umbral_pct)} | {int(u.moleculas_validacion)} | {int(x.n_rechazadas)} de {int(x.n)} ({c(x.rechazadas_pct,1)} %) | {c(x.error_aceptadas)} {ic(x.ic_aceptadas)} | {c(x.error_rechazadas)} {ic(x.ic_rechazadas)} | {c(x.p90_aceptadas,1)} / {c(x.p90_rechazadas,1)} |")
P = open('robustez_texto.md', encoding='utf-8').read()
for kk, v in {'{T1}': '\n'.join(T1), '{T2}': '\n'.join(T2), '{T3}': '\n'.join(T3)}.items(): assert P.count(kk) == 1, kk; P = P.replace(kk, v)
open('ROBUSTEZ.md', 'w', encoding='utf-8').write(P); print('ROBUSTEZ.md listo')
