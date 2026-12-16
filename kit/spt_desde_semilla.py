"""Mientras Windows bloquea si_units (V28): arma spt_tb_{F}.csv.gz de una semilla F reutilizando los valores de SPT ya calculados
en otra semilla F0 de la MISMA familia. SPT no depende de la semilla de nuestro modelo (mismos parametros, mismo Tb de Yaws, mismas
mediciones), asi que v_spt y v_spt_tb son identicos; solo cambia e_ours, que se toma de calib_tb_*_f{F}.csv.gz.
Comprueba fila por fila que las mediciones coinciden (si no, no escribe nada). Agrega la columna spt_origen = F0.
Es provisional: spt_pendiente/ los recalcula directamente con spt_tb.py en otra computadora, y deben salir iguales.
Uso: python spt_desde_semilla.py F0 F [carpeta]   (carpeta: '' para la principal o fase6_regla_vieja)"""
import sys, os, numpy as np, pandas as pd
F0, F = int(sys.argv[1]), int(sys.argv[2]); C = sys.argv[3] if len(sys.argv) > 3 else ''
pth = lambda n: os.path.join(C, n) if C else n
src = pd.read_csv(pth(f'spt_tb_{F0}.csv.gz'), low_memory=False)
ps = pd.read_csv(pth(f'calib_tb_psat_f{F}.csv.gz'), low_memory=False); ps['p'] = 'psat'; ps = ps.rename(columns={'e': 'e_ours'})
rc = pd.read_csv(pth(f'calib_tb_rcw_f{F}.csv.gz'), low_memory=False).rename(columns={'e': 'e_ours'})
d = pd.concat([ps, rc], ignore_index=True); d['fold'] = F          # mismo armado que spt_tb.py
K = ['inchikey', 'p', 'fase', 'T_K', 'P_kPa', 'value', 'doi']
assert len(d) == len(src), (len(d), len(src))
a, b = d[K].astype(str).reset_index(drop=True), src[K].astype(str).reset_index(drop=True)
assert (a == b).all().all(), 'las mediciones no coinciden fila por fila'
for c in ('key', 'v_spt', 'v_spt_tb'): d[c] = src[c].values
for c in ('v_spt', 'v_spt_tb'): d['e_' + c[2:]] = (d[c] - d['value']).abs() / d['value'] * 100
d['spt_origen'] = F0
d.to_csv(pth(f'spt_tb_{F}.csv.gz'), index=False)
print(f'{pth(f"spt_tb_{F}.csv.gz")}: {len(d)} filas, SPT tomado de la semilla F0={F0}; filas con SPT {d["v_spt_tb"].notna().sum()}')
