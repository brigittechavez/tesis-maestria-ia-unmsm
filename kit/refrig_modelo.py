"""REFRIGERACION con nuestro modelo + Tb, una semilla: corre orc_modelo.py con CASO=refrig (mismo modelo, misma calibracion con Tb,
mismo solucionador). Uso: python refrig_modelo.py FOLD. Salidas refrig_props_mod_f{FOLD}.csv, refrig_ciclo_mod_f{FOLD}.csv, refrig_calib_mod_f{FOLD}.csv."""
import os
os.environ['CASO'] = 'refrig'
exec(open('orc_modelo.py', encoding='utf-8').read())
