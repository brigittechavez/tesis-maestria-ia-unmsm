"""Semillas adicionales 3 y 4 del modelo comun de los casos (pedido del 12/12/2026).
Repite EXACTAMENTE los pasos y el entorno del trabajo casos_s2 de cola.json, cambiando solo
SEED (3 y 4) y el fold de nombre de archivos (53 y 54). Corre una detras de otra.
No toca cola.py ni ningun script del modelo. Estado en casos_s34_estado.json, logs en logs_validacion/."""
import json, os, subprocess, sys, time, shutil
os.chdir(os.path.dirname(os.path.abspath(__file__)))
PY = sys.executable
HILOS = os.environ.get('HILOS_S34', '6')
base = next(j for j in json.load(open('cola.json', encoding='utf-8')) if j['id'] == 'casos_s2')
estado = {}
def guardar():
    json.dump(estado, open('casos_s34_estado.json', 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
for seed, fold in ((3, 53), (4, 54)):
    jid = f'casos_s{seed}'
    env = dict(os.environ, PYTHONUTF8='1', **{k: str(v) for k, v in base['env'].items()})
    env.update(SEED=str(seed), HILOS=HILOS, OMP_NUM_THREADS=HILOS, MKL_NUM_THREADS=HILOS, PYTHONIOENCODING='utf-8')
    estado[jid] = dict(estado='corriendo', fold=fold, inicio=time.strftime('%d/%m %H:%M:%S'))
    guardar()
    log = open(f'logs_validacion/{jid}.log', 'a', encoding='utf-8')
    log.write(f'=== {jid} fold {fold} inicio {time.strftime("%d/%m %H:%M:%S")} env base casos_s2, SEED={seed}, hilos {HILOS}\n'); log.flush()
    ok = True
    try:
        shutil.copy('realft_net_f50.pt', f'realft_net_f{fold}.pt')
        for paso in ([PY, 'modeB_decomp.py', str(fold), '3000'], [PY, 'refrig_modelo.py', str(fold)]):
            log.write(f'--- paso {" ".join(paso[1:])} {time.strftime("%H:%M:%S")}\n'); log.flush()
            estado[jid]['paso'] = ' '.join(paso[1:]); guardar()
            r = subprocess.run(paso, env=env, stdout=log, stderr=subprocess.STDOUT)
            if r.returncode != 0:
                ok = False; log.write(f'*** fallo codigo {r.returncode}\n'); break
    except Exception as e:
        ok = False; log.write(f'*** excepcion {e!r}\n')
    estado[jid].update(estado='ok' if ok else 'error', fin=time.strftime('%d/%m %H:%M:%S')); guardar()
    log.write(f'=== {jid} fin {time.strftime("%d/%m %H:%M:%S")} {"ok" if ok else "ERROR"}\n'); log.close()
