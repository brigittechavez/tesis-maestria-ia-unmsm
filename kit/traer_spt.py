"""Trae los resultados de SPT calculados fuera de la laptop (carpeta spt_pendiente/ devuelta) y los pone en su lugar.
1. Comprueba que cada entrada de la carpeta sigue igual a la de la laptop (sha256 en entradas_sha256.txt y contra el archivo de aqui).
2. Si ya existe aqui un spt_tb_F.csv.gz (calculado aqui o tomado de otra semilla con spt_desde_semilla.py), compara v_spt y v_spt_tb
   cifra por cifra e informa; el de aqui se guarda como *_antes_traer.csv.gz y se reemplaza por el traido.
Uso: python traer_spt.py [carpeta]   (por defecto spt_pendiente)"""
import os, sys, glob, shutil, hashlib, numpy as np, pandas as pd
D = sys.argv[1] if len(sys.argv) > 1 else 'spt_pendiente'
h = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()
DEST = {'principal': '', 'regla_vieja': 'fase6_regla_vieja'}
mal = 0
for ln in open(os.path.join(D, 'entradas_sha256.txt'), encoding='utf-8'):
    hx, rel = ln.strip().split('  ', 1); p = os.path.join(D, rel)
    if not os.path.exists(p) or h(p) != hx: print('ENTRADA CAMBIADA en la carpeta:', rel); mal += 1; continue
    sub, nombre = rel.replace('\\', '/').split('/', 1)
    aqui = {'comun': nombre if nombre != 'spt/spt_params.json' else 'spt/spt_params.json'}.get(sub, os.path.join(DEST.get(sub, ''), nombre))
    if sub in DEST and os.path.exists(aqui) and h(aqui) != hx: print('ENTRADA DISTINTA a la de la laptop:', rel); mal += 1
if mal: sys.exit(f'{mal} entradas no coinciden: no se trae nada')
for sub, dst in DEST.items():
    for p in sorted(glob.glob(os.path.join(D, sub, 'spt_tb_*.csv.gz')) + glob.glob(os.path.join(D, sub, 'spt_modos_*'))):
        q = os.path.join(dst, os.path.basename(p)) if dst else os.path.basename(p)
        if os.path.exists(q) and os.path.basename(p).startswith('spt_tb_'):
            a, b = pd.read_csv(q, low_memory=False), pd.read_csv(p, low_memory=False)
            igual = len(a) == len(b) and all(np.allclose(a[c].astype(float), b[c].astype(float), rtol=1e-9, atol=0, equal_nan=True) for c in ('v_spt', 'v_spt_tb'))
            print(f'{q}: el de aqui ({"tomado de la semilla " + str(int(a["spt_origen"].iloc[0])) if "spt_origen" in a else "calculado aqui"}) y el traido son {"IGUALES" if igual else "DISTINTOS"}')
            shutil.copy2(q, q.replace('.csv.gz', '_antes_traer.csv.gz'))
        shutil.copy2(p, q); print('  traido', q)
