"""Arma (o actualiza) la carpeta spt_pendiente/ para calcular SPT-PC-SAFT en otra computadora mientras Windows bloquea si_units
en esta laptop (BITACORA V28 y V29). Copia solo archivos de entrada ya existentes; se puede volver a correr cuando terminan mas familias.
Contenido:
  comun/     spt_tb.py, spt_modos.py (sin cambios), spt/spt_params.json, thermoml_support.pkl, tb_yaws.csv
  principal/ calib_tb_*_f{F}.csv.gz de la carpeta principal (raiz corregida) y modos_* de la Fase 4 si existen
  regla_vieja/ calib_tb_*_f{F}.csv.gz de fase6_regla_vieja/ (regla de raiz original)
  correr_spt.py, LEEME.txt, entradas_sha256.txt (para comprobar al traer los resultados con traer_spt.py)"""
import os, shutil, hashlib, glob
D = 'spt_pendiente'; FOLDS_F6 = list(range(35, 44))   # alcoholes 35-37 (36 y 37 se recalculan para confirmar), cetonas 38-40, eteres 41-43
for sub in ('comun/spt', 'principal', 'regla_vieja'): os.makedirs(os.path.join(D, sub), exist_ok=True)
for f in ('spt_tb.py', 'spt_modos.py', 'thermoml_support.pkl', 'tb_yaws.csv'): shutil.copy2(f, os.path.join(D, 'comun', f))
shutil.copy2('spt/spt_params.json', os.path.join(D, 'comun', 'spt', 'spt_params.json'))
import json
EST = json.load(open('cola_estado.json', encoding='utf-8')); ok = lambda j: EST.get(j, {}).get('estado') == 'ok'
FAMS = ['HC_alifaticos', 'halogenados', 'HC_aromaticos', 'nitrogenados', 'esteres', 'alcoholes', 'cetonas_aldehidos', 'eteres']
tareas = []
for F in FOLDS_F6:
    fam, sem = FAMS[(F - 20) // 3], (F - 20) % 3
    for orig, sub, listo in (('', 'principal', ok(f'raiz_f6_{fam}_s{sem}') or ok(f'raizB_f6_{fam}_s{sem}')), ('fase6_regla_vieja', 'regla_vieja', ok(f'raiz_f6_{fam}_s{sem}') or ok(f'raizB_f6_{fam}_s{sem}'))):
        fs = [os.path.join(orig, f'calib_tb_{k}_f{F}.csv.gz') for k in ('psat', 'rcw')]
        if listo and all(os.path.exists(x) for x in fs):   # solo semillas cuya reevaluacion de raiz ya termino (archivos definitivos)
            for x in fs: shutil.copy2(x, os.path.join(D, sub))
            tareas.append(('spt_tb.py', sub, F))
for cal in sorted(glob.glob('modos_calib_f*.csv')):   # Fase 4 (spt_modos.py), solo si ya existen sus entradas
    F = int(cal.split('_f')[1].split('.')[0]); fs = [cal] + glob.glob(f'modos_*_f{F}.csv.gz')
    if os.path.exists(f'spt_modos_f{F}.csv.gz'): continue   # ya calculado aqui (p. ej. Fase 3, fold 0)
    for x in fs: shutil.copy2(x, os.path.join(D, 'principal'))
    tareas.append(('spt_modos.py', 'principal', F))
h = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()
with open(os.path.join(D, 'entradas_sha256.txt'), 'w', encoding='utf-8') as o:
    for p in sorted(glob.glob(os.path.join(D, '**', '*'), recursive=True)):
        if os.path.isfile(p) and not p.endswith(('entradas_sha256.txt', 'LEEME.txt', 'correr_spt.py')) and '_salida' not in p and '/spt_tb_' not in p.replace('\\', '/') :
            o.write(f'{h(p)}  {os.path.relpath(p, D)}\n')
open(os.path.join(D, 'correr_spt.py'), 'w', encoding='utf-8').write(f'''"""Calcula SPT-PC-SAFT para las tareas pendientes. Uso: python correr_spt.py (desde esta carpeta)."""
import os, sys, shutil, subprocess, time
TAREAS = {tareas!r}
R = os.path.dirname(os.path.abspath(__file__))
for script, sub, F in TAREAS:
    w = os.path.join(R, sub); os.makedirs(os.path.join(w, 'spt'), exist_ok=True)
    for f in ('thermoml_support.pkl', 'tb_yaws.csv', script): shutil.copy2(os.path.join(R, 'comun', f), w)
    shutil.copy2(os.path.join(R, 'comun', 'spt', 'spt_params.json'), os.path.join(w, 'spt'))
    t0 = time.time(); print(f'{{script}} {{F}} en {{sub}} ...', flush=True)
    r = subprocess.run([sys.executable, script, str(F)], cwd=w, capture_output=True, text=True)
    open(os.path.join(w, f'{{script[:-3]}}_{{F}}_salida.txt'), 'w', encoding='utf-8').write(r.stdout + r.stderr)
    print(f'  codigo {{r.returncode}} ({{time.time()-t0:.0f}} s)', flush=True)
    if 'SIN CALCULAR' in r.stdout: print('  ATENCION: si_units tampoco carga en esta computadora'); break
''')
open(os.path.join(D, 'LEEME.txt'), 'w', encoding='utf-8').write(f'''SPT-PC-SAFT pendiente (calculo fuera de la laptop de la tesis)

Por que. Desde el 04/12/2026 16:20, el Control inteligente de aplicaciones de Windows bloquea la libreria si_units (que usa FeOs)
en la laptop de la tesis. Estos calculos no cambian nada del modelo, solo calculan la linea base SPT-PC-SAFT con los mismos datos.

Requisitos. Python 3.12, numpy, pandas y feos 0.11.0 (trae si_units 0.11.5); en la laptop: numpy 2.5.5, pandas 3.1.2.
  pip install feos==0.11.0 numpy pandas

Uso. Copiar esta carpeta completa, abrir una terminal dentro y correr
  python correr_spt.py
Tarda unos minutos por tarea ({len(tareas)} tareas). Al terminar, devolver la carpeta completa (con los spt_tb_*.csv.gz,
spt_modos_* y *_salida.txt nuevos). En la laptop, traer_spt.py comprueba que las entradas no cambiaron (entradas_sha256.txt)
y copia los resultados a su lugar.

Tareas: {', '.join(f'{s} {F} ({sub})' for s, F, sub in [(a, c, b) for a, b, c in tareas])}

Licencia. Los parametros de spt/ son de Winter et al. (2025), CC BY-NC-SA, solo uso no comercial.
''')
print(f'{D}/ listo: {len(tareas)} tareas'); [print('  ', t) for t in tareas]
