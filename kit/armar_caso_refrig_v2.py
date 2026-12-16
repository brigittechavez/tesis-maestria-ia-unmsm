"""Arma CASO_REFRIGERACION_V2.md (cierre de la segunda iteracion, PREREGISTRO_REFRIGERACION_V2.md). V2 = V1 (+Tb): las cifras salen de
refrig_resumen.csv / refrig_comparacion.csv (la V1), colas_error_resumen.csv y COLAS_ERROR.md (seccion C), y m4_validacion.csv. Sin cifras a mano en las tablas."""
import pandas as pd, numpy as np, re
c = lambda x, d=2: '' if not np.isfinite(x) else f'{x:.{d}f}'.replace('.', ',')
# 1. Tabla V1 = V2 (se toma del texto de CASO_REFRIGERACION.md para usar exactamente las cifras ya publicadas)
v1 = open('CASO_REFRIGERACION.md', encoding='utf-8').read()
filas = [l for l in v1.split('\n') if re.match(r'^\| (COP|Capacidad volumétrica|Presión de evaporación|Presión de condensación)', l)]
T1 = ['| Métrica | V1, modelo (%) | V1, SPT + Tb (%) | V2, modelo (%) | V2, SPT + Tb (%) | Lectura |', '|---|---|---|---|---|---|']
for l in filas[:7]:
    x = [y.strip() for y in l.strip('|').split('|')]; T1.append(f'| {x[0]} a {x[1]} | {x[2]} | {x[3]} | {x[2]} | {x[3]} | {x[-1]} |')
# 2. Cola de errores
q = pd.read_csv('colas_error_resumen.csv'); q = q[q['informe'].str.startswith('C.')]
T2 = ['| Métrica | Fluidos | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |', '|---|---|---|---|---|---|---|']
for _, r in q.iterrows():
    m, t = r['conjunto'].split(' '); nm = ('COP' if m == 'COP' else 'Capacidad volumétrica') + f' a {int(float(t))} °C'
    T2.append(f"| {nm} | {int(r['mod_n'])} | {c(r['mod_mediana'],1)} / {c(r['spt_mediana'],1)} | {c(r['mod_p90'],1)} / {c(r['spt_p90'],1)} | {c(r['mod_maximo'],1)} / {c(r['spt_maximo'],1)} | {c(r['mod_mas5'],0)} / {c(r['spt_mas5'],0)} | {c(r['mod_mas10'],0)} / {c(r['spt_mas10'],0)} |")
# 3. Peores casos y aciertos (copiados tal cual de COLAS_ERROR.md, seccion C)
ce = open('COLAS_ERROR.md', encoding='utf-8').read(); C = ce.split('## C. Caso de refrigeración V1')[1].split('## D. Caso ORC V1')[0]
def bloque(tit):
    b = C.split(tit)[1].split('\n### ')[0].strip().split('\n'); return '\n'.join(l for l in b if l.startswith('|'))
peor = {}
for t in ('### COP, T_evap_C = -10', '### VCC_kJ_m3, T_evap_C = -10'):
    tb = bloque(t).split('\n'); i = [k for k, l in enumerate(tb) if l.startswith('| # | Fluido |')][0]
    j = [k for k, l in enumerate(tb) if l.startswith('| # | Fluido (peores de SPT)')][0]; peor[t] = ('\n'.join(tb[i:j]), '\n'.join(tb[j:]))
aci = bloque('### Elección del mejor refrigerante (aciertos y fallos)')
# 4. M4 en la validacion
v = pd.read_csv('m4_validacion.csv').set_index('metrica')
def m4(k): r = v.loc[k]; return f"{c(r['control'])} / {c(r['m4'])} ({r['signos_semillas']})"
P = open('caso_refrig_v2_texto.md', encoding='utf-8').read()
for k, val in {'{T1}': '\n'.join(T1), '{T2}': '\n'.join(T2), '{PEOR_COP}': peor['### COP, T_evap_C = -10'][0], '{PEOR_COP_SPT}': peor['### COP, T_evap_C = -10'][1],
               '{PEOR_VCC}': peor['### VCC_kJ_m3, T_evap_C = -10'][0], '{PEOR_VCC_SPT}': peor['### VCC_kJ_m3, T_evap_C = -10'][1], '{ACI}': aci,
               '{M4_RHOV}': m4('CoolProp rhoV'), '{M4_ZV}': m4('CoolProp ZV'), '{M4_DH}': m4('CoolProp dhvap'), '{M4_WV}': m4('CoolProp wV'),
               '{M4_DH127}': m4('127 dhvap CRC'), '{M4_CP127}': m4('127 cp'), '{M4_W127}': m4('127 w'), '{M4_RHO127}': m4('127 rho')}.items():
    assert P.count(k) == 1, k; P = P.replace(k, val)
open('CASO_REFRIGERACION_V2.md', 'w', encoding='utf-8').write(P); print('CASO_REFRIGERACION_V2.md listo')
