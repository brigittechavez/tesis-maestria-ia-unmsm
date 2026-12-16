"""ORC: preentrenamiento de la red de Helmholtz con CoolProp IGUAL que realtest.py (misma arquitectura, semilla, iteraciones y perdida),
pero SIN los fluidos de CP_EXCL (los 30 fluidos ORC y los que comparten sus 14 caracteres de InChIKey).
No toca realtest.py: lee su codigo, cambia solo (1) la lista de fluidos que se saltan, (2) los hilos (HILOS) y (3) el archivo de salida (NET0_OUT)."""
import os
src = open('realtest.py', encoding='utf-8').read().split("# ---------------- 3. datos experimentales de prueba")[0]
def rep(s, a, b):
    assert s.count(a) == 1, a; return s.replace(a, b)
skip_line = "SKIP = {'Helium', 'Hydrogen', 'ParaHydrogen', 'OrthoHydrogen', 'Deuterium', 'ParaDeuterium', 'OrthoDeuterium', 'Neon', 'Air'}"
src = rep(src, skip_line, skip_line + "\nSKIP = SKIP | {x for x in os.environ.get('CP_EXCL', '').split(',') if x}\nprint(f'fluidos CoolProp excluidos: {len(SKIP) - 9}', flush=True)")
src = rep(src, "torch.set_num_threads(2)", "torch.set_num_threads(int(os.environ.get('HILOS', '2')))")
src = rep(src, "'realtest_net.pt')", "os.environ['NET0_OUT'])")
assert os.environ.get('CP_EXCL') and os.environ.get('NET0_OUT') and os.environ['NET0_OUT'] != 'realtest_net.pt'
exec(src)
print(f"red preentrenada sin fluidos ORC guardada en {os.environ['NET0_OUT']} ({len(data)} fluidos CoolProp)", flush=True)
