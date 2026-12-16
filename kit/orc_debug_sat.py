"""Diagnostico (sin valor como resultado): por que falla la saturacion de ModelEOS cerca del critico. Carga el modelo como orc_modelo.py
(ORC_PRUEBA=1) y sigue la iteracion de Newton en lnP para IsoButane y R245fa a varias T. Uso: python orc_debug_sat.py 9"""
import os
os.environ['ORC_PRUEBA'] = '1'; os.environ['ORC_FLUIDOS'] = 'IsoButane,R245fa'
src = open('orc_modelo.py', encoding='utf-8').read().split("# control: la presion de vapor")[0]
exec(src)
for _, fl in FL.iterrows():
    k = fl['inchikey']; ref = OT.RefEOS(fl['fluido']); eos = ModelEOS(k, OT.GasIdeal(sup[k]), ref.M)
    print(f"== {fl['fluido']} Tc modelo {eos.Tc:.1f} K, Vc {eos.Vc:.3e}", flush=True)
    for T in ([353.15, 363.15, 373.15, 393.15] if fl['fluido'] == 'IsoButane' else [393.15, 403.15, 413.15]):
        Ts = np.array([T]); lnP = np.array([np.log(1000.0)])
        for it in range(80):
            P = np.exp(lnP); r = eos._roots(Ts, P, 'LV'); ok = np.isfinite(r['L'])
            g = GRID.numpy().astype(float); Pg = eos._P(np.repeat(Ts, len(g)), g) - P[0]; nc = int((np.diff(np.sign(Pg)) != 0).sum())
            if ok[0]:
                A_L, _ = eos._A(Ts, r['L']); A_V, _ = eos._A(Ts, r['V']); rL, rV = r['L'] / eos.Vc, r['V'] / eos.Vc
                dg = (A_L + np.log(rL) + P / (rL * R * Ts)) - (A_V + np.log(rV) + P / (rV * R * Ts)); ZL, ZV = P / (rL * R * Ts), P / (rV * R * Ts)
                step = np.clip(dg / (ZV - ZL), -2, 2)
                if it < 6 or it % 10 == 0 or abs(dg[0]) < 1e-4: print(f"  T {T-273.15:.0f}C it {it:2d} P {P[0]/1e3:10.2f} kPa cruces {nc} dL {r['L'][0]:.3f} dV {r['V'][0]:.4f} dg {dg[0]:+.3e} paso {step[0]:+.3f}", flush=True)
                lnP = lnP + step
                if abs(dg[0]) < 2e-6: break
            else:
                print(f"  T {T-273.15:.0f}C it {it:2d} P {P[0]/1e3:10.2f} kPa cruces {nc} SIN par L/V -> baja lnP", flush=True); lnP = lnP - 1.0
        Pmax = eos._P(np.repeat(Ts, len(g)), g); print(f"  T {T-273.15:.0f}C resultado sat {eos.sat(Ts)['P'][0]/1e3:.2f} kPa | ref {ref.psat(T)/1e3:.2f} kPa | P(delta) max en malla {Pmax.max()/1e3:.1f} kPa, min {Pmax.min()/1e3:.1f} kPa", flush=True)
