"""Corre refrig_analisis.py (sin cambios) en una carpeta aparte, para no sobrescribir las salidas preregistradas de 3 semillas.
Uso: python analizar_caso_5sem.py [folds...]   (por defecto 50 51 52 53 54). Salidas en caso_5semillas/ (o caso_prueba_3sem/ con 3 folds)."""
import sys, shutil, glob, subprocess, pathlib, os
K = pathlib.Path(__file__).resolve().parent
F = sys.argv[1:] or ['50', '51', '52', '53', '54']
out = K / ('caso_5semillas' if len(F) == 5 else f'caso_prueba_{len(F)}sem'); out.mkdir(exist_ok=True)
for pat in ['refrig_fluidos.csv', 'refrig_ciclo_ref.csv', 'refrig_ciclo_spt.csv', 'refrig_props_ref.csv', 'refrig_props_spt.csv']:
    shutil.copy(K / pat, out / pat)
for f in F:
    for pat in [f'refrig_ciclo_mod_f{f}.csv', f'refrig_props_mod_f{f}.csv']:
        if not (K / pat).exists(): sys.exit(f'falta {pat}')
        shutil.copy(K / pat, out / pat)
r = subprocess.run([sys.executable, str(K / 'refrig_analisis.py'), *F], cwd=out, capture_output=True, text=True,
                   env=dict(os.environ, PYTHONUTF8='1', PYTHONIOENCODING='utf-8'))
(out / 'salida.txt').write_text(r.stdout + r.stderr, encoding='utf-8'); print(r.stdout[-6000:], r.stderr[-2000:])
