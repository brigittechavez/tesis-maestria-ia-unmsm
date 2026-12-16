"""Prepara la carpeta del kit para la prueba de terpenos. Ejecutar UNA vez desde la carpeta del kit:
    python preparar.py
Hace tres cosas, cada una con copia de seguridad (*_respaldo):
  1. Crea realtest_eval.py si no existe (version de realtest.py que CARGA realtest_net.pt en vez de reentrenarla).
  2. Corrige realft5.py para que, con FAM=..., se excluyan TODOS los compuestos de la familia
     (antes solo salian los que tenian densidad, Cp o velocidad del sonido; los que solo tenian presion de vapor
     o punto de ebullicion se quedaban en el entrenamiento).
  3. Agrega la familia 'terpenos' a families.csv.
  4. Hace configurable el numero de hilos (variable HILOS).
"""
import os, shutil
import pandas as pd

def respaldo(path):
    dst = path.replace('.', '_respaldo.', 1) if '.' in path else path + '_respaldo'
    if not os.path.exists(dst):
        shutil.copy(path, dst)
        print(f'  respaldo: {dst}')

# 1. realtest_eval.py
if os.path.exists('realtest_eval.py'):
    print('1. realtest_eval.py ya existe: no se toca.')
else:
    src = open('realtest.py', encoding='utf-8').read()
    ini = 'torch.manual_seed(0); rng = np.random.default_rng(0); net = HelmNet(); ITERS = 6000'
    fin = "torch.save(dict(state=net.state_dict(), Dm=Dm, Ds=Ds), 'realtest_net.pt')"
    assert ini in src and fin in src, 'realtest.py no tiene la forma esperada; revisar a mano.'
    a = src.index(ini); b = src.index(fin) + len(fin)
    carga = ("net = HelmNet(); _ck = torch.load('realtest_net.pt', weights_only=False); "
             "net.load_state_dict(_ck['state']); Dm, Ds = _ck['Dm'], _ck['Ds']")
    open('realtest_eval.py', 'w', encoding='utf-8').write(src[:a] + carga + src[b:])
    print('1. realtest_eval.py creado (carga realtest_net.pt, no reentrena).')

# 2. realft5.py: exclusion completa de la familia
vieja = "test_k = set(_fam[_fam['family'] == os.environ['FAM']]['inchikey']) & set(keys); train_k = set(keys) - test_k"
nueva = "test_k = set(_fam[_fam['family'] == os.environ['FAM']]['inchikey']); train_k = set(keys) - test_k"
s = open('realft5.py', encoding='utf-8').read()
if nueva in s:
    print('2. realft5.py ya estaba corregido.')
else:
    assert vieja in s, 'realft5.py no tiene la linea esperada; revisar a mano.'
    respaldo('realft5.py')
    open('realft5.py', 'w', encoding='utf-8').write(s.replace(vieja, nueva))
    print('2. realft5.py corregido: con FAM se excluyen todos los compuestos de la familia.')

# 3. familia terpenos
respaldo('families.csv')
fam = pd.read_csv('families.csv')
terp = pd.read_csv('terpenos_inchikeys.csv')['inchikey']
fam = fam[~fam['inchikey'].isin(terp)]
fam = pd.concat([fam, pd.DataFrame({'inchikey': terp, 'family': 'terpenos'})], ignore_index=True)
fam.to_csv('families.csv', index=False)
print(f"3. families.csv: {len(terp)} compuestos en la familia 'terpenos'.")

# 4. numero de hilos configurable con la variable HILOS (por defecto 2, como antes)
for f in ['realtest_eval.py', 'realft5.py']:
    s = open(f, encoding='utf-8').read()
    if 'torch.set_num_threads(2)' in s:
        respaldo(f) if f == 'realft5.py' else None
        s = s.replace('torch.set_num_threads(2)', "torch.set_num_threads(int(__import__('os').environ.get('HILOS', '2')))")
        open(f, 'w', encoding='utf-8').write(s)
        print(f'4. {f}: numero de hilos ahora se controla con HILOS.')
print('Listo. Siguiente paso: python correr_terpenos.py')
