"""M4, descriptivo (no entra en la regla de PREREGISTRO_M4.md). Uso: python m4_B_efectivo.py FOLD (mismo entorno que m4_eval_coolprop.py).
Hallazgo de la prueba corta (04/12 23:30). La red recibe log(delta) como entrada y el entrenamiento solo ve delta >= 0,005 (realtest.py),
asi que B = Vc * dalphar/ddelta en delta = 1e-7 (m4_eval_coolprop.py) es una extrapolacion de la red y no mide su segundo virial.
Aqui se reporta ademas el B efectivo (Z - 1)/rho a delta = 0,005, el menor delta del entrenamiento, para el modelo (delta respecto de
su propio Vc) y para CoolProp (delta respecto de su densidad critica), junto con el B exacto de CoolProp. No modifica m4_eval_coolprop.py:
lo lee como texto y cambia solo el bucle final. Salida m4val_Bef_f{FOLD}.csv."""
DL = 0.005
_s = open('m4_eval_coolprop.py', encoding='utf-8').read()
_c = "import CoolProp\nR_, M_, TR_S, TR_B"; assert _s.count(_c) == 1 and _s.count("\nexec(_o)") == 1
EXTRA = '''import CoolProp
TR_B = (0.6, 0.7, 0.8, 0.9, 1.0); out = []
for i, fl in FL.iterrows():
    k = fl['inchikey']; ref = OT.RefEOS(fl['fluido']); gi = OT.GasIdeal(sup[k]); eos = ModelEOS(k, gi, ref.M); Tc = ref.Tc; rc = ref.AS.rhomolar_critical()
    for tr in TR_B:
        T = tr * Tc; bm = float(eos.Vc * eos._A(np.array([T]), np.array([DL]))[1][0]); b7 = float(eos.Vc * eos._A(np.array([T]), np.array([1e-7]))[1][0])
        try:
            rho = DL * rc; ref.AS.update(CoolProp.DmolarT_INPUTS, rho, T); bref = (ref.AS.p() / (rho * R * T) - 1) / rho
            ref.AS.update(CoolProp.DmolarT_INPUTS, 1e-6, T); bvir = ref.AS.Bvirial()
        except Exception: bref = bvir = np.nan
        out.append(dict(fluido=fl['fluido'], Tr=tr, T_K=T, B_ef_modelo=bm, B_ef_ref=bref, B_virial_ref=bvir, B_1e7_modelo=b7))
    print(f"  {fl['fluido']:20s} | B ef. (0,7 Tc) modelo {out[-4]['B_ef_modelo']*1e6:.0f} ref {out[-4]['B_ef_ref']*1e6:.0f} | B virial ref {out[-4]['B_virial_ref']*1e6:.0f} cm3/mol", flush=True)
pd.DataFrame(out).to_csv(f'm4val_Bef_f{FOLD}.csv', index=False); print("FIN")
'''
_s = _s.replace("\nexec(_o)", "\n_o = _o.split(_c)[0] + EXTRA\nexec(_o)")
exec(_s)
