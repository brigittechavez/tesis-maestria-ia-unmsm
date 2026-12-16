"""Arma RESULTADOS_TERPENOS_FINAL.md (Fase 4) y CASO_LIMON.md (Fase 5) desde las salidas ya calculadas (fase4_principal_salida.txt,
fase4_seis_salida.txt de analisis_modos.py; cola_fase4_principal.md y cola_fase4_seis.md de cola_fase4.py; limon_componentes.csv y
limon_volatilidad.csv de caso_limon.py) mas los textos fase4_texto.md y limon_texto.md. Sin cifras a mano en las tablas."""
import re, numpy as np, pandas as pd
def tabla_modos(f):
    L = [l for l in open(f, encoding='utf-8').read().split('\n') if l.startswith('|')]
    out = []
    for l in L:
        l = re.sub(r'\[([^\]]*), ([^\]]*)\]', r'[\1; \2]', l)                      # IC con punto y coma
        l = re.sub(r'(?<=\d)\.(?=\d)', ',', l).replace('+nan', '').replace('[; ]', '').replace('| nan |', '|  |')
        out.append(l)
    return '\n'.join(out)
def cola(f, solo_tabla):
    t = open(f, encoding='utf-8').read().split('\n')
    if solo_tabla: return '\n'.join(l for l in t[:20] if l.startswith('|'))
    i = [k for k, l in enumerate(t) if l.startswith('### ')][0]; return '\n'.join(t[i:]).replace('### ', '#### ')
c = lambda x, d=2: '' if not np.isfinite(x) else f'{x:.{d}f}'.replace('.', ',')
P = open('fase4_texto.md', encoding='utf-8').read()
for k, v in {'{T_PRINCIPAL}': tabla_modos('fase4_principal_salida.txt'), '{T_SEIS}': tabla_modos('fase4_seis_salida.txt'),
             '{COLA}': cola('cola_fase4_principal.md', True), '{COLA_SEIS}': cola('cola_fase4_seis.md', True), '{PEORES}': cola('cola_fase4_principal.md', False)}.items():
    assert P.count(k) == 1, k; P = P.replace(k, v)
open('RESULTADOS_TERPENOS_FINAL.md', 'w', encoding='utf-8').write(P)
comp = pd.read_csv('limon_componentes.csv'); vol = pd.read_csv('limon_volatilidad.csv')
TC = ['| Componente | Compuestos en la lista | Con presión de vapor | Mediciones | T mínima (K) | T máxima (K) | Fuentes | Error del ajuste (%) |', '|---|---|---|---|---|---|---|---|']
for _, r in comp.iterrows():
    TC.append(f"| {r.componente} | {int(r.inchikeys)} | {int(r.con_datos_psat)} | {int(r.n_psat)} | {c(r.Tmin,1)} | {c(r.Tmax,1)} | {int(r.fuentes)} | {c(r.ajuste_rms_pct)} |")
MOD = {'tb': '+Tb', 'psat1': '+1 presión de vapor'}
TV = ['| Modo | Par | T (°C) | α modelo | α SPT | α experimental | Error modelo (%) | Error SPT (%) |', '|---|---|---|---|---|---|---|---|']
for _, r in vol.iterrows():
    TV.append(f"| {MOD.get(r.modo, r.modo)} | {r.par} | {c(r.T_C,0)} | {c(r.alfa_modelo)} | {c(r.alfa_spt)} | {c(r.alfa_exp)} | {c(r.err_modelo_pct,1)} | {c(r.err_spt_pct,1)} |")
P = open('limon_texto.md', encoding='utf-8').read()
for k, v in {'{T_COMP}': '\n'.join(TC), '{T_VOL}': '\n'.join(TV)}.items(): assert P.count(k) == 1, k; P = P.replace(k, v)
open('CASO_LIMON.md', 'w', encoding='utf-8').write(P); print('RESULTADOS_TERPENOS_FINAL.md y CASO_LIMON.md listos')
