"""Corre la prueba de terpenos (familia escondida, modo + Tb) y la resume contra SPT-PC-SAFT + Tb.
Uso, desde la carpeta del kit y despues de preparar.py:
    python correr_terpenos.py            # RAPIDO: todos los hilos menos 2, prioridad baja, 3 semillas EN PARALELO
    python correr_terpenos.py --suave    # 2 hilos, baja prioridad, semillas una tras otra (para usar la laptop a la vez)
    python correr_terpenos.py --prueba   # 1 semilla, 600 iteraciones (solo para comprobar que todo corre)
Registros en logs_terpenos/; resumen en resultados_terpenos.csv y RESULTADOS_TERPENOS.md (se actualiza tras cada semilla).
"""
import os, sys, subprocess, shutil, time
import numpy as np, pandas as pd

SUAVE = '--suave' in sys.argv
PRUEBA = '--prueba' in sys.argv
ITER = '600' if PRUEBA else '3000'
SEMILLAS = [0] if PRUEBA else [0, 1, 2]
FOLDS = {s: str(9 + s) for s in SEMILLAS}          # un fold libre por semilla (9, 10, 11): no se pisan archivos
NUC = max(2, (os.cpu_count() or 4) - 2)       # deja 2 hilos libres para la videollamada
BASE = dict(os.environ, FAM='terpenos', TB='1', WTB='10', EMB='1', PSAT='1', ASSOC='1', WPS='25', TAG='dec', SKIPDIAG='1', PYTHONUTF8='1')   # PYTHONUTF8: open() sin encoding lee UTF-8 en Windows (antes cp1252 -> UnicodeDecodeError)
os.makedirs('logs_terpenos', exist_ok=True)
# Prioridad baja SIEMPRE: el navegador (BigBlueButton) tiene preferencia; la prueba usa lo que sobra. Los hijos la heredan.
try:
    import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS if os.name == 'nt' else 10)
    print('Prioridad baja activada.', flush=True)
except Exception:
    try: os.nice(10); print('Prioridad baja activada.', flush=True)
    except Exception: print('AVISO: no se pudo bajar la prioridad; instalar psutil.', flush=True)
py = sys.executable

def lanzar(nombre, cmd, env):
    log = open(f'logs_terpenos/{nombre}.log', 'w', encoding='utf-8')
    print(f'>> {nombre}: {" ".join(cmd)}  (HILOS={env.get("HILOS")})', flush=True)
    return subprocess.Popen(cmd, env=env, stdout=log, stderr=subprocess.STDOUT)

def esperar(nombre, p, t0):
    r = p.wait()
    print(f'   {nombre}: terminado en {(time.time()-t0)/60:.1f} min (codigo {r})', flush=True)
    if r != 0: sys.exit(f'ERROR en {nombre}. Revisar logs_terpenos/{nombre}.log')

def resumir(tablas):
    from scipy.stats import wilcoxon
    d = pd.concat(tablas, ignore_index=True)
    terp = set(pd.read_csv('terpenos_inchikeys.csv')['inchikey'])
    fuera = set(d['inchikey']) - terp
    assert not fuera, f'Hay compuestos de prueba que no son terpenos: {len(fuera)}'
    lab = {'psat': 'Presion de vapor', 'rho': 'Densidad', 'cp': 'Cp', 'w': 'Vel. del sonido'}
    filas = []
    for p in ('psat', 'rho', 'cp', 'w'):
        por_sem = []
        for s, g in d[d['p'] == p].dropna(subset=['e_ours', 'e_spt_tb']).groupby('semilla'):
            c = g.groupby('inchikey')[['e_ours', 'e_spt', 'e_spt_tb']].median()
            pv = wilcoxon(c['e_ours'], c['e_spt_tb']).pvalue if len(c) >= 6 else np.nan
            por_sem.append(dict(n=len(c), nuestra=c['e_ours'].median(), spt=c['e_spt'].median(), spt_tb=c['e_spt_tb'].median(),
                                gana=100 * (c['e_ours'] < c['e_spt_tb']).mean(), p=pv))
        if not por_sem: continue
        t = pd.DataFrame(por_sem)
        filas.append(dict(propiedad=lab[p], compuestos=int(t['n'].iloc[0]), semillas=len(t),
                          nuestra_media=t['nuestra'].mean(), nuestra_de=t['nuestra'].std(ddof=1) if len(t) > 1 else np.nan,
                          spt_solo=t['spt'].mean(), spt_mas_tb=t['spt_tb'].mean(), gana_pct=t['gana'].mean(), p_wilcoxon_max=t['p'].max()))
    res = pd.DataFrame(filas); res.to_csv('resultados_terpenos.csv', index=False)
    txt = res.round(2).to_string(index=False)
    print('\n=== TERPENOS ESCONDIDOS (modo + Tb) | error mediano por compuesto, %; media de semillas ===\n' + txt, flush=True)
    with open('RESULTADOS_TERPENOS.md', 'w', encoding='utf-8') as f:
        f.write('# Prueba: terpenos escondidos (modo + Tb) frente a SPT-PC-SAFT + Tb\n\n')
        f.write(f'Semillas terminadas: {sorted(d["semilla"].unique().tolist())} | iteraciones: {ITER}\n\n')
        f.write('Error mediano por compuesto (%), media entre semillas. gana_pct = % de compuestos donde nuestro error es menor.\n')
        f.write('p_wilcoxon_max = peor p entre semillas (prueba pareada por compuesto). Con menos de 10 compuestos no se concluye.\n\n')
        f.write('```\n' + txt + '\n```\n')

T0 = time.time()
# Paso 1: afinado de la red sin terpenos (una sola vez; el reparto de compuestos no depende de la semilla)
h1 = '2' if SUAVE else str(NUC)
esperar('1_realft5', lanzar('1_realft5', [py, 'realft5.py', FOLDS[SEMILLAS[0]]], dict(BASE, HILOS=h1)), T0)
for s in SEMILLAS[1:]:
    shutil.copy(f'realft_net_f{FOLDS[SEMILLAS[0]]}.pt', f'realft_net_f{FOLDS[s]}.pt')

def cadena(s, hilos):
    """modelo de punta a punta -> calibracion con Tb -> comparacion con SPT, para una semilla"""
    env = dict(BASE, SEED=str(s), HILOS=hilos); F = FOLDS[s]
    return [(f'2_modeB_decomp_s{s}', [py, 'modeB_decomp.py', F, ITER], env),
            (f'3_calib_s{s}', [py, 'calib.py', F], env),
            (f'4_spt_tb_s{s}', [py, 'spt_tb.py', F], env)]

tablas = []
if SUAVE or PRUEBA:
    for s in SEMILLAS:
        for nombre, cmd, env in cadena(s, '2' if SUAVE else str(NUC)):
            esperar(nombre, lanzar(nombre, cmd, env), time.time())
        d = pd.read_csv(f'spt_tb_{FOLDS[s]}.csv.gz', low_memory=False); d['semilla'] = s; tablas.append(d); resumir(tablas)
else:
    hilos = str(max(1, NUC // len(SEMILLAS)))
    pend = {s: cadena(s, hilos) for s in SEMILLAS}; act = {}
    for s in SEMILLAS:
        nombre, cmd, env = pend[s].pop(0); act[s] = (nombre, lanzar(nombre, cmd, env), time.time())
    while act:
        time.sleep(20)
        for s in list(act):
            nombre, p, t = act[s]
            if p.poll() is None: continue
            esperar(nombre, p, t)
            if pend[s]:
                n2, c2, e2 = pend[s].pop(0); act[s] = (n2, lanzar(n2, c2, e2), time.time())
            else:
                del act[s]
                d = pd.read_csv(f'spt_tb_{FOLDS[s]}.csv.gz', low_memory=False); d['semilla'] = s; tablas.append(d); resumir(tablas)
print(f'\nFIN en {(time.time()-T0)/3600:.1f} h: resultados en resultados_terpenos.csv y RESULTADOS_TERPENOS.md', flush=True)
