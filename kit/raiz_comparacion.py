"""FASE 2: terpenos antes y despues de corregir la eleccion de raiz liquida (RAIZ_LIQ=mayor). Antes = terpenos_antes_raiz/spt_tb_{9,10,11};
despues = spt_tb_{9,10,11} reevaluados con la correccion (mismos modelos, sin reentrenar). Misma metrica y criterio de semillas que
analisis_terpenos.py (mediana por compuesto, mediana entre compuestos; la diferencia supera la variabilidad si |dif media| > 2 DE entre
semillas y tiene el mismo signo en todas). Salida: raiz_comparacion.csv, raiz_compuestos.csv y tablas por pantalla."""
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
LAB = {'psat': 'Presión de vapor', 'rho': 'Densidad', 'cp': 'Cp', 'w': 'Velocidad del sonido'}
names = pd.read_csv('terpenos_lista.csv').set_index('inchikey')['name']
def leer(carpeta):
    return pd.concat([pd.read_csv(f'{carpeta}spt_tb_{F}.csv.gz', low_memory=False).assign(semilla=s) for s, F in enumerate((9, 10, 11))], ignore_index=True)
D = {'antes': leer('terpenos_antes_raiz/'), 'despues': leer('')}
rows, comp = [], []
for cuando, d in D.items():
    for p in LAB:
        res = []
        for s, g in d[d['p'] == p].dropna(subset=['e_ours', 'e_spt_tb']).groupby('semilla'):
            c = g.groupby('inchikey')[['e_ours', 'e_spt_tb']].median(); res.append((len(c), c['e_ours'].median(), c['e_spt_tb'].median()))
            if cuando == 'despues' and s == 0: pv0 = wilcoxon(c['e_ours'], c['e_spt_tb']).pvalue if len(c) >= 6 else np.nan
        n = res[0][0]; o = np.array([r[1] for r in res]); st = np.array([r[2] for r in res]); dif = o - st
        sd = o.std(ddof=1); signo = (dif < 0).all() or (dif > 0).all()
        rows.append(dict(cuando=cuando, propiedad=LAB[p], compuestos=n, nuestro_media=o.mean(), nuestro_de=sd, por_semilla=';'.join(f'{x:.2f}' for x in o),
                         spt_tb=st.mean(), dif_media=dif.mean(), supera_variabilidad=bool(abs(dif.mean()) > 2 * sd and signo),
                         lectura=('solo descriptivo (n<10)' if n < 10 else ('gana' if dif.mean() < 0 else 'pierde') if (abs(dif.mean()) > 2 * sd and signo) else 'empate')))
    g = d[d['p'].isin(['rho', 'cp', 'w'])].groupby(['p', 'semilla', 'inchikey'])[['e_ours', 'e_spt_tb']].median().reset_index()
    g['cuando'] = cuando; comp.append(g)
R = pd.DataFrame(rows); R.to_csv('raiz_comparacion.csv', index=False)
C = pd.concat(comp); C['nombre'] = C['inchikey'].map(names)
W = C.pivot_table(index=['p', 'nombre', 'semilla'], columns='cuando', values='e_ours').reset_index()
W['cambio'] = W['despues'] - W['antes']; W.to_csv('raiz_compuestos.csv', index=False)
pd.set_option('display.width', 250)
print(R.round(2).to_string(index=False))
print('\ncompuestos cuyo error cambia mas de 0,01 pp en alguna semilla')
print(W[W['cambio'].abs() > 0.01].round(2).to_string(index=False))
print(f"\ncompuestos o semillas que EMPEORAN con la correccion: {(W['cambio'] > 0.01).sum()}")
