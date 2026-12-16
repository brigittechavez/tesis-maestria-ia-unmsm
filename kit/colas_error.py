"""Cola de errores (pedido 04/12 hacia las 19:40) para los resultados ya calculados, sin recalcular nada.
Para el modelo y para SPT + Tb con el mismo criterio. Error por compuesto (molecula de 14 caracteres) = mediana de sus errores; sobre
esos errores: mediana, percentil 90, maximo, % de moleculas con error > 5 % y > 10 %, y los 10 peores casos con una explicacion breve
armada desde los datos (sesgo, rango de Tr de las mediciones, numero de mediciones, si el otro metodo tambien falla).
A. Fase 6 (familias con SPT y terpenos, raiz corregida, sin CoolProp, ensamble).  B. Validacion de halogenados M1 a M3 (127, +Tb, M1, M2).
C. Caso de refrigeracion V1 (COP y capacidad volumetrica por fluido; aciertos y fallos del mejor fluido).  D. Caso ORC V1.
Salida COLAS_ERROR.md y colas_error_resumen.csv. Las funciones stats() y peores() se reutilizan en los informes nuevos."""
import os, numpy as np, pandas as pd, pickle
c = lambda x, d=1: '' if x is None or not np.isfinite(x) else f'{x:.{d}f}'.replace('.', ',')
NOMP = {'psat': 'Presión de vapor', 'rho': 'Densidad', 'cp': 'Cp', 'w': 'Velocidad del sonido'}
def stats(e):
    e = pd.Series(e).dropna(); return dict(n=len(e), mediana=e.median(), p90=e.quantile(0.9), maximo=e.max(), mas5=100 * (e > 5).mean(), mas10=100 * (e > 10).mean())
def fila_stats(nombre, sm, ss):
    return f"| {nombre} | {sm['n']} | {c(sm['mediana'])} / {c(ss['mediana'])} | {c(sm['p90'])} / {c(ss['p90'])} | {c(sm['maximo'])} / {c(ss['maximo'])} | {c(sm['mas5'], 0)} / {c(ss['mas5'], 0)} | {c(sm['mas10'], 0)} / {c(ss['mas10'], 0)} |"
CAB = ['| Conjunto | Moléculas | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |', '|---|---|---|---|---|---|---|']
sup = pickle.load(open('thermoml_support.pkl', 'rb')); FAMI = pd.read_csv('families.csv').drop_duplicates('inchikey').set_index('inchikey')['family']
def por_mol(g):
    """una fila por molecula: errores medianos, sesgo con signo, n mediciones, rango de Tr, nombre"""
    g = g.copy(); g['k14'] = g['inchikey'].str[:14]
    g['s_mod'] = (g['pred'] - g['value']) / g['value'] * 100; g['s_spt'] = (g['v_spt'] - g['value']) / g['value'] * 100
    g['Tr'] = g['T_K'] / g['inchikey'].map(lambda k: sup.get(k, {}).get('Tc', np.nan))
    ck = g.groupby('inchikey').agg(k14=('k14', 'first'), nombre=('name', 'first'), e_mod=('e_mod', 'median'), e_spt=('e_spt', 'median'),   # mediana por compuesto
                                   s_mod=('s_mod', 'median'), s_spt=('s_spt', 'median'), n=('value', 'size'), trmin=('Tr', 'min'), trmax=('Tr', 'max'),
                                   fases=('fase', lambda x: ', '.join(sorted(set(x))))).reset_index()
    return ck.groupby('k14').agg(nombre=('nombre', 'first'), inchikey=('inchikey', 'first'), e_mod=('e_mod', 'median'), e_spt=('e_spt', 'median'),   # y por molecula
                                 s_mod=('s_mod', 'median'), s_spt=('s_spt', 'median'), n=('n', 'sum'), trmin=('trmin', 'min'), trmax=('trmax', 'max'),
                                 fases=('fases', lambda x: ', '.join(sorted(set(', '.join(x).split(', ')))))).reset_index()
def explicar(r, quien):
    e, s, eo, so = (r['e_mod'], r['s_mod'], r['e_spt'], r['s_spt']) if quien == 'modelo' else (r['e_spt'], r['s_spt'], r['e_mod'], r['s_mod'])
    t = ['sobreestima' if s > 0 else 'subestima']
    if np.isfinite(r['trmin']): t.append(f"Tr {c(r['trmin'], 2)} a {c(r['trmax'], 2)}" + (' (lejos de Tb)' if r['trmin'] > 0.8 or r['trmax'] < 0.5 else ''))
    t.append(f"{int(r['n'])} mediciones" + (' (muy pocas)' if r['n'] <= 2 else ''))
    if 'gas' in r['fases'] or 'fluido' in r['fases']: t.append(f"fases {r['fases']}")
    otro = 'SPT' if quien == 'modelo' else 'el modelo'
    t.append(f"{otro} también falla ({c(eo)} %), posible dato dudoso o compuesto difícil" if eo > 10 else f"{otro} da {c(eo)} %")
    if e > 200: t.append('error mayor que 3 veces el valor medido, causa no revisada a mano')
    return '; '.join(t)
def peores(m, quien, k=10, extra=None):
    col = 'e_mod' if quien == 'modelo' else 'e_spt'; x = m.dropna(subset=[col]).sort_values(col, ascending=False).head(k)
    L = [f'| # | Molécula | Familia | Error {quien} (%) | Error {"SPT" if quien == "modelo" else "modelo"} (%) | Explicación breve |', '|---|---|---|---|---|---|']
    for i, (_, r) in enumerate(x.iterrows(), 1):
        L.append(f"| {i} | {r['nombre']} | {extra.get(r['k14'], FAMI.get(r['inchikey'], '')) if extra else FAMI.get(r['inchikey'], '')} | {c(r[col])} | {c(r['e_spt' if quien == 'modelo' else 'e_mod'])} | {explicar(r, quien)} |")
    return L
KEY = ['inchikey', 'p', 'fase', 'T_K', 'P_kPa', 'value', 'doi']
def ensamble(ds, spt_col):
    d = pd.concat(ds, ignore_index=True); d['doi'] = d['doi'].fillna('-'); ns = d['semilla'].nunique()
    en = d.groupby(KEY, dropna=False).agg(pred=('pred', 'mean'), v_spt=(spt_col, 'first'), name=('name', 'first'), n=('semilla', 'nunique')).reset_index()
    en = en[en['n'] == ns].dropna(subset=['pred', 'v_spt'])
    en['e_mod'] = (en['pred'] - en['value']).abs() / en['value'] * 100; en['e_spt'] = (en['v_spt'] - en['value']).abs() / en['value'] * 100
    return en
if __name__ == '__main__':
    import CoolProp.CoolProp as CP
    SKIP = {'Helium', 'Hydrogen', 'ParaHydrogen', 'OrthoHydrogen', 'Deuterium', 'ParaDeuterium', 'OrthoDeuterium', 'Neon', 'Air'}
    CP14 = {CP.get_fluid_param_string(f, 'INCHIKEY')[:14] for f in CP.FluidsList() if f not in SKIP}
    FAMS = ['HC_alifaticos', 'halogenados', 'HC_aromaticos', 'nitrogenados', 'esteres', 'alcoholes', 'cetonas_aldehidos', 'eteres']
    FOLDS = {f: [20 + 3 * i + s for s in range(3)] for i, f in enumerate(FAMS)} | {'terpenos': [9, 10, 11]}
    out, res = ['# Cola de errores de los resultados ya calculados', '',
                'Pedido del 04/12/2026. Además de la mediana se informan el percentil 90, el error máximo, el porcentaje de moléculas con error mayor a 5 % y a 10 %, y los 10 peores casos, para el modelo y para SPT‑PC‑SAFT + Tb con el mismo criterio. El error de cada molécula es la mediana de sus errores por medición (ensamble de 3 semillas). La explicación breve se arma desde los datos (sesgo, rango de Tr de las mediciones, número de mediciones y si el otro método también falla). No es un diagnóstico caso por caso. Archivo generado por colas_error.py.', ''], []
    # A. Fase 6
    out += ['## A. Familias sin fuga (Fase 6) y terpenos', '', 'Raíz corregida, sin fluidos de CoolProp. Cetonas y aldehídos y éteres no entran hasta tener SPT. En alcoholes el SPT de las semillas 1 y 2 está por confirmar fuera de la laptop.', '']
    M = []
    for fam, Fs in FOLDS.items():
        ds = []
        for s, F in enumerate(Fs):
            x = f'spt_tb_{F}.csv.gz'
            if os.path.exists(x): d = pd.read_csv(x, low_memory=False); d['semilla'] = s; ds.append(d)
        if len(ds) < 3: continue
        en = ensamble(ds, 'v_spt_tb'); en = en[~en['inchikey'].str[:14].isin(CP14)]
        for p, g in en.groupby('p'): m = por_mol(g); m['familia'] = fam; m['p'] = p; M.append(m)
    M = pd.concat(M, ignore_index=True)
    for p in ('psat', 'rho', 'cp', 'w'):
        out += [f'### {NOMP[p]}', ''] + CAB
        for fam in list(FOLDS):
            g = M[(M['p'] == p) & (M['familia'] == fam)]
            if len(g): sm, ss = stats(g['e_mod']), stats(g['e_spt']); out.append(fila_stats(fam.replace('_', ' '), sm, ss)); res.append(dict(informe='Fase 6', conjunto=fam, propiedad=p, **{f'mod_{k}': v for k, v in sm.items()}, **{f'spt_{k}': v for k, v in ss.items()}))
        g = M[(M['p'] == p) & (M['familia'] != 'terpenos')]; sm, ss = stats(g['e_mod']), stats(g['e_spt']); out.append(fila_stats('**todas las familias con SPT**', sm, ss))
        res.append(dict(informe='Fase 6', conjunto='todas', propiedad=p, **{f'mod_{k}': v for k, v in sm.items()}, **{f'spt_{k}': v for k, v in ss.items()}))
        ex = dict(zip(g['k14'], g['familia']))
        out += ['', f'Los 10 peores del modelo ({NOMP[p].lower()}, todas las familias con SPT)', ''] + peores(g, 'modelo', extra=ex) + ['', f'Los 10 peores de SPT + Tb ({NOMP[p].lower()})', ''] + peores(g, 'SPT', extra=ex) + ['']
    # B. Validacion M1 a M3
    out += ['## B. Validación de halogenados (M1 a M3)', '', 'Las 127 moléculas de validación (modelos de halogenados de la Fase 6, folds 23 a 25). Sin el punto de M2 en ningún modo. SPT con el mismo dato que el modelo en cada modo.', '']
    val = set(pd.read_csv('validacion_halogenados.csv')['g']); sp = pd.read_csv('spt_m12_f23.csv.gz', low_memory=False); sp['doi'] = sp['doi'].fillna('-')
    for modo, nom, FF in (('tb', '+Tb', (23, 24, 25)), ('m1', 'M1', (23, 24, 25)), ('m2', 'M2', (23, 24, 25)), ('tb', 'M3 +Tb', (70, 71, 72)), ('m2', 'M3 M2', (70, 71, 72))):
        if not all(os.path.exists(f'm12_{modo}_psat_f{F}.csv.gz') for F in FF): continue
        ds = []
        for s, F in enumerate(FF):
            ps = pd.read_csv(f'm12_{modo}_psat_f{F}.csv.gz', low_memory=False); ps['p'] = 'psat'; d = pd.concat([ps, pd.read_csv(f'm12_{modo}_rcw_f{F}.csv.gz', low_memory=False)], ignore_index=True)
            d['doi'] = d['doi'].fillna('-'); d['semilla'] = s; ds.append(d.merge(sp[sp['modo'] == modo][KEY + ['v_spt']].drop_duplicates(KEY), on=KEY, how='left'))
        en = ensamble(ds, 'v_spt'); en = en[en['inchikey'].str[:14].isin(val)]
        out += [f'### {nom}', ''] + CAB
        for p, g in en.groupby('p'):
            m = por_mol(g); sm, ss = stats(m['e_mod']), stats(m['e_spt']); out.append(fila_stats(NOMP[p], sm, ss))
            res.append(dict(informe='Validación M1 a M3', conjunto=nom, propiedad=p, **{f'mod_{k}': v for k, v in sm.items()}, **{f'spt_{k}': v for k, v in ss.items()}))
            if modo == 'tb' and p in ('psat', 'cp', 'w'): out += ['', f'Los 10 peores del modelo, {NOMP[p].lower()} (+Tb)', ''] + peores(m, 'modelo') + ['', f'Los 10 peores de SPT, {NOMP[p].lower()} (+Tb)', ''] + peores(m, 'SPT') + [''] + CAB
        out.append('')
    # C y D. Casos (por fluido)
    def caso(nom, ref, spt, mods, k, metricas, pie):
        R_ = pd.read_csv(ref); S_ = pd.read_csv(spt); Mo = pd.concat([pd.read_csv(f) for f in mods]); Mo = Mo[Mo['ok'] == True] if 'ok' in Mo else Mo
        Me = Mo.groupby(k)[metricas].agg(['mean', 'count']); L = [f'## {nom}', '', pie, '']
        for met in metricas:
            e = Me[met]; e = e[e['count'] == len(mods)]['mean'].rename('mod').reset_index()
            x = e.merge(R_[k + [met]].rename(columns={met: 'ref'}), on=k).merge(S_[k + [met]].rename(columns={met: 'spt'}), on=k).dropna()
            x['e_mod'] = (x['mod'] - x['ref']).abs() / x['ref'].abs() * 100; x['e_spt'] = (x['spt'] - x['ref']).abs() / x['ref'].abs() * 100
            for cond, g in x.groupby(k[1]):
                sm, ss = stats(g['e_mod']), stats(g['e_spt']); res.append(dict(informe=nom, conjunto=f'{met} {cond}', propiedad=met, **{f'mod_{q}': v for q, v in sm.items()}, **{f'spt_{q}': v for q, v in ss.items()}))
                L += [f'### {met}, {k[1]} = {c(cond, 0)}', '', CAB[0].replace('Moléculas', 'Fluidos'), CAB[1], fila_stats(met, sm, ss), '',
                      '| # | Fluido | Error modelo (%) | Error SPT (%) | Modelo / referencia | Nota |', '|---|---|---|---|---|---|']
                for i, (_, r) in enumerate(g.sort_values('e_mod', ascending=False).head(10).iterrows(), 1):
                    L.append(f"| {i} | {r['fluido']} | {c(r['e_mod'])} | {c(r['e_spt'])} | {c(r['mod'], 3)} / {c(r['ref'], 3)} | {'sobreestima' if r['mod'] > r['ref'] else 'subestima'}{'; SPT también falla' if r['e_spt'] > 5 else ''} |")
                L += ['', '| # | Fluido (peores de SPT) | Error SPT (%) | Error modelo (%) |', '|---|---|---|---|'] + [f"| {i} | {r['fluido']} | {c(r['e_spt'])} | {c(r['e_mod'])} |" for i, (_, r) in enumerate(g.sort_values('e_spt', ascending=False).head(10).iterrows(), 1)] + ['']
        return L
    out += caso('C. Caso de refrigeración V1', 'refrig_ciclo_ref.csv', 'refrig_ciclo_spt.csv', [f'refrig_ciclo_mod_f{F}.csv' for F in (50, 51, 52)], ['fluido', 'T_evap_C'], ['COP', 'VCC_kJ_m3'],
                'COP y capacidad volumétrica del ensamble (promedio de las 3 semillas, solo ciclos válidos en las 3) frente a CoolProp. Evaluación de la V1 ya hecha, descriptiva.')
    o = pd.read_csv('refrig_orden.csv')
    out += ['### Elección del mejor refrigerante (aciertos y fallos)', '', '| T de evaporación (°C) | Métrica | Conjunto | Mejor según la referencia | Modelo (ensamble) | SPT | Semillas que aciertan |', '|---|---|---|---|---|---|---|']
    for _, r in o.iterrows():
        out.append(f"| {c(r['T_evap_C'], 0)} | {r['metrica']} | {r['conjunto']} | {r['mejor_ref']} | {'acierta' if r['acierta_ens'] else 'falla (' + str(r['mejor_ens']) + ')'} | {'acierta' if r['acierta_spt'] else 'falla (' + str(r['mejor_spt']) + ')'} | {int(r['acierta_m0']) + int(r['acierta_m1']) + int(r['acierta_m2'])} de 3 |")
    out += [f"\nAciertos del modelo (ensamble) {int(o['acierta_ens'].sum())} de {len(o)}, de SPT {int(o['acierta_spt'].sum())} de {len(o)}.", '']
    out += caso('D. Caso ORC V1', 'orc_ciclo_ref.csv', 'orc_ciclo_spt.csv', [f'orc_ciclo_mod_f{F}.csv' for F in (50, 51, 52)], ['fluido', 'T_src_C'], ['eta_pct', 'W_kJ_kg_salmuera'],
                'Eficiencia térmica y trabajo neto por kg de salmuera del ensamble frente a CoolProp. Evaluación de la V1 ya hecha, descriptiva. Los aciertos del mejor fluido están en CASO_ORC.md (el modelo no acierta en ninguna de las 3 fuentes y SPT en una).')
    open('COLAS_ERROR.md', 'w', encoding='utf-8').write('\n'.join(out) + '\n'); pd.DataFrame(res).to_csv('colas_error_resumen.csv', index=False)
    print('COLAS_ERROR.md listo,', len(res), 'filas de resumen')
