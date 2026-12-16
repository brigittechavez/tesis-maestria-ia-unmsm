"""M4. Evaluacion en los 11 fluidos de validacion de CoolProp (m4_validacion_coolprop.csv), una semilla. Uso: python m4_eval_coolprop.py FOLD
(variables de entorno del entrenamiento M4: FAM=m4 FAMCSV=m4_fluidos.csv CP_EXCL=... NET0=realtest_net_m4.pt TB=1 ... SEED).
Igual que orc_modelo.py (mismo modelo congelado, misma calibracion +Tb con fit_one de calib.py, mismo solucionador ModelEOS), con
modeB_tb_m4.py (el control y M4 usan el mismo codigo) y otras salidas. Para cada fluido, a Tr = 0,6, 0,7 y 0,8 (Tc de CoolProp):
presion de vapor, densidad de liquido y de vapor saturados, Z del vapor, entalpia de vaporizacion, Cp y velocidad del sonido del liquido
y del vapor saturados; y B(T) a Tr = 0,6 a 1,0 (B = Vc * dalphar/ddelta en delta = 1e-7). Referencia: CoolProp (misma tabla, se escribe
una vez en m4val_props_ref.csv). Los fluidos sin ficha en thermoml_support.pkl usan m4_sup_extra.pkl (SMILES y Cp de gas ideal de
CoolProp), solo para evaluar. Salida m4val_props_mod_f{FOLD}.csv."""
import os
_o = open('orc_modelo.py', encoding='utf-8').read()
REP = [("_src = open('modeB_tb.py').read()", "_src = open('modeB_tb_m4.py').read()"),
       ("import orc_termo as OT", "import orc_termo as OT\n_X4 = pickle.load(open('m4_sup_extra.pkl', 'rb')); sup.update(_X4); supA.update(_X4)   # [M4] solo evaluacion"),
       ("FL = OT.fluidos('refrig_fluidos.csv' if CASO == 'refrig' else 'orc_fluidos.csv');", "FL = OT.fluidos('m4val_fluidos.csv');"),
       ("'los fluidos del caso deben ser compuestos de prueba (FAM=orc o FAM=casos)'", "'los fluidos de validacion deben ser compuestos de prueba (FAM=m4)'")]
for a, b in REP: assert _o.count(a) == 1, a; _o = _o.replace(a, b)
_o = _o.split("# control: la presion de vapor")[0]
_o += '''
import CoolProp
R_, M_, TR_S, TR_B = [], [], (0.6, 0.7, 0.8), (0.6, 0.7, 0.8, 0.9, 1.0)
def filas(nom, eos, Tc, B):
    Ts = np.array(TR_S) * Tc; o = eos.sat(Ts); out = []
    for i, tr in enumerate(TR_S):
        T = Ts[i]; zv = o['P'][i] / (o['rhoV'][i] * R * T)
        for p, v in [('psat', o['P'][i]), ('rhoL', o['rhoL'][i]), ('rhoV', o['rhoV'][i]), ('ZV', zv), ('dhvap', o['hV'][i] - o['hL'][i]),
                     ('cpL', o['cpL'][i]), ('cpV', o['cpV'][i]), ('wL', o['wL'][i]), ('wV', o['wV'][i])]:
            out.append(dict(fluido=nom, Tr=tr, T_K=T, prop=p, valor=v))
    for tr, b in zip(TR_B, B): out.append(dict(fluido=nom, Tr=tr, T_K=tr * Tc, prop='B', valor=b))
    return out
for i, fl in FL.iterrows():
    k = fl['inchikey']; ref = OT.RefEOS(fl['fluido']); gi = OT.GasIdeal(sup[k]); eos = ModelEOS(k, gi, ref.M); Tc = ref.Tc
    Bm = [float(eos.Vc * eos._A(np.array([tr * Tc]), np.array([1e-7]))[1][0]) for tr in TR_B]
    Br = []
    for tr in TR_B:
        try: ref.AS.update(CoolProp.DmolarT_INPUTS, 1e-6, tr * Tc); Br.append(ref.AS.Bvirial())
        except Exception: Br.append(np.nan)
    M_ += filas(fl['fluido'], eos, Tc, Bm); R_ += filas(fl['fluido'], ref, Tc, Br)
    print(f"  {fl['fluido']:20s} listo ({time.time()-t0:.0f}s) | B(0,7 Tc) modelo {Bm[1]*1e6:.0f} ref {Br[1]*1e6:.0f} cm3/mol", flush=True)
pd.DataFrame(M_).to_csv(f'm4val_props_mod_f{FOLD}.csv', index=False)
if not os.path.exists('m4val_props_ref.csv'): pd.DataFrame(R_).to_csv('m4val_props_ref.csv', index=False)
print("FIN")
'''
exec(_o)
