# Red neuronal con física incrustada para propiedades termofísicas de compuestos puros

Código, datos de entrada, pesos entrenados y resultados de la tesis de Maestría en Inteligencia Artificial (FISI, Universidad Nacional Mayor de San Marcos)

> **Red neuronal con física incrustada para predecir propiedades termofísicas de compuestos puros y diseñar moléculas. Caso de refrigerantes de bajo impacto climático**
>
> Brigitte Stefany Chavez Herrera, 2026

## Qué hace el modelo

Una red neuronal de grafos (GNN de paso de mensajes) lee la molécula como grafo y produce una huella molecular. Esa huella alimenta una red que aprende la energía de Helmholtz residual αʳ(τ, δ) del compuesto puro. La densidad, la capacidad calorífica (Cp), la velocidad del sonido y la presión de vapor se obtienen derivando esa misma energía con diferenciación automática, de modo que todas las propiedades son termodinámicamente coherentes entre sí por construcción.

La red de Helmholtz incluye un término crítico del tipo Span y Wagner (β = 0,326) y un término de asociación de Wertheim con esquema 2B. El modelo se compara con SPT-PC-SAFT (Winter et al., 2025), calculado con FeOs (Rehner et al., 2023), en condiciones iguales. Los dos modelos reciben el mismo dato de calibración (el punto de ebullición normal, Tb) y se evalúan en los mismos compuestos y las mismas mediciones.

```
SMILES -> grafo molecular -> GNN -> huella z
                                      |
               (τ, δ) -------> red de Helmholtz αʳ(τ, δ; z)
                                      |
                        derivación automática (PyTorch)
                                      |
         densidad · Cp · velocidad del sonido · presión de vapor
```

## Resultados principales

Error relativo absoluto, mediana por compuesto. Modelo + Tb frente a SPT-PC-SAFT + Tb, prueba de Wilcoxon pareada por compuesto.

**Compuestos nuevos, sin fuga** (validación cruzada de 5 pliegues; se quitan los 88 de 774 compuestos de prueba que la auditoría encontró con la misma molécula o un estereoisómero en alguna fuente de entrenamiento, `informes/AUDITORIA_FUGA.md`; raíz de densidad corregida; `resultados/validacion/etapa5_fuga.csv`)

| Propiedad | Compuestos | Modelo + Tb (%) | SPT-PC-SAFT + Tb (%) | p |
|---|---|---|---|---|
| Densidad | 601 | 1,48 | 2,58 | 8,9e-22 |
| Cp | 241 | 4,08 | 4,97 | 5,8e-04 |
| Velocidad del sonido | 313 | 3,34 | 12,52 | 8,7e-34 |
| Presión de vapor | 370 | 4,67 | 4,86 | 0,11 |

**Familias químicas excluidas del entrenamiento** (8 familias, 3 semillas; `resultados/familias/familias_v2_raiz.csv`). La velocidad del sonido gana en 7 familias y empata en 1. La densidad empata en las 8. El Cp gana en nitrogenados y empata en 5 (2 combinaciones son solo descriptivas). La presión de vapor empata en 7 y pierde en alcoholes (8,90 frente a 4,99 %).

**Caso de refrigerantes de bajo impacto climático** (34 fluidos, 33 grupos por InChIKey; el modelo no vio ninguno de ellos en ninguna fuente; preregistrado en `preregistros/PREREGISTRO_REFRIGERACION.md`). En el ciclo de compresión de vapor el modelo pierde las 7 pruebas preregistradas frente a SPT-PC-SAFT + Tb (por ejemplo, COP a −10 °C 3,57 frente a 0,50 %). Sin embargo, ordena bien los refrigerantes (tau de Kendall del ensamble entre 0,71 y 0,96) y elige el mismo mejor refrigerante que la ecuación de referencia en los 8 casos evaluados. La lectura es que el modelo sirve para seleccionar refrigerantes y todavía no para dimensionar equipos. El diagnóstico ubica el error en la fase vapor y en la pendiente de la presión de vapor lejos de Tb (`resultados/refrigeracion/`).

Los informes completos están en [`informes/`](informes/) y los preregistros, escritos antes de ver cada resultado, en [`preregistros/`](preregistros/).

## Estructura del repositorio

```
.
├── kit/               código y datos de entrada; todos los scripts se ejecutan desde aquí
│   ├── spt/           parámetros de SPT-PC-SAFT (Winter et al., 2025; CC BY-NC-SA 4.0)
│   ├── *.py           tubería de datos, entrenamiento, evaluación y análisis
│   ├── *.csv, *.pkl   datos de entrada (ThermoML limpio, constantes de apoyo, Tb, familias, listas de fluidos)
│   └── *.pt           pesos entrenados
├── resultados/        tablas de salida (CSV) y salidas de consola de cada análisis
├── informes/          informes de cada fase
├── preregistros/      hipótesis, umbrales y pruebas fijados antes de ver los resultados
└── docs/              guía del código, mapa de pliegues y sumas SHA-256
```

La guía detallada de cada script está en [`docs/ESTRUCTURA_DEL_CODIGO.md`](docs/ESTRUCTURA_DEL_CODIGO.md).

## Instalación

Probado con Python 3.12 en Windows 11, solo CPU.

```bash
python -m venv .venv
.venv\Scripts\activate          # en Linux o macOS: source .venv/bin/activate
pip install -r requirements.txt
```

## Cómo se ejecuta

Todos los scripts se corren desde la carpeta `kit/`, porque leen y escriben sus archivos en la carpeta actual y algunos reutilizan partes de otros scripts.

Configuración del modelo completo, igual en todos los experimentos

```bash
export TB=1 WTB=10 EMB=1 PSAT=1 ASSOC=1 WPS=25 TAG=dec SKIPDIAG=1
```

En Windows (PowerShell) se fija cada variable por separado, por ejemplo `$env:TB=1`.

Validación principal, pliegue 0 (repetir con 1 a 4)

```bash
cd kit
python realtest.py               # preentrenamiento de la red de Helmholtz con CoolProp -> realtest_net.pt
python realft5.py 0              # afinado con ThermoML -> realft_net_f0.pt
python modeB_decomp.py 0 3000    # modelo de punta a punta, 3000 iteraciones -> decomp_dec_f0.pt
python calib.py 0                # modo "un dato" calibrado con Tb
python spt_tb.py 0               # SPT-PC-SAFT + Tb con los mismos compuestos y mediciones
python auditoria_fuga.py         # después de los 5 pliegues
python analisis_etapa5_fuga.py   # tabla final sin fuga -> etapa5_fuga.csv
```

El entrenamiento de un pliegue toma alrededor de una hora en CPU. Los pesos ya entrenados de los pliegues 0 a 4 (validación principal) y 50 a 54 (modelo de los casos, 5 semillas) están incluidos, así que la evaluación se puede repetir sin reentrenar.

El archivo [`kit/cola.json`](kit/cola.json) guarda los 153 trabajos tal como se ejecutaron, con el comando y las variables de entorno de cada uno (por ejemplo, `casos_preentreno`, `casos_realft` y `casos_s0` a `casos_s2` para el caso de refrigeración, que excluye los 45 fluidos de los casos de todas las fuentes). Con ese entorno, `python refrig_modelo.py 50` calcula el ciclo y las propiedades de la semilla del pliegue 50 (`refrig_*_mod_f50.csv`); las salidas ya calculadas de las semillas 50 a 54 están en `resultados/refrigeracion/` y se copian a `kit/` para repetir solo el análisis

```bash
cd kit
python refrig_ref_spt.py              # referencia (CoolProp) y SPT-PC-SAFT + Tb
python refrig_analisis.py 50 51 52    # 7 pruebas preregistradas, orden y mejor refrigerante
```

## Datos

| Archivo | Contenido | Origen |
|---|---|---|
| `thermoml_clean.csv.gz` | 278 217 mediciones de 3089 compuestos puros (densidad, Cp, velocidad del sonido, presión de vapor y otras) | NIST ThermoML Archive (Riccardi et al., 2022), limpiado con `parse_thermoml.py` y `clean_thermoml.py` |
| `thermoml_support.pkl` | masa molar, constantes críticas y Cp de gas ideal por compuesto | `support_props.py` (paquetes `chemicals` y `thermo`) |
| `tb_yaws.csv` | puntos de ebullición normales | datos de Yaws incluidos en el paquete `chemicals`, `prep_tb.py` |
| `families.csv` | familia química por InChIKey | asignación propia |
| `refrig_fluidos.csv`, `orc_fluidos.csv` | fluidos de los casos con su regla de selección | `refrig_fluidos.py`, `orc_fluidos.py` |
| `spt/` | parámetros de SPT-PC-SAFT | Winter et al. (2025), licencia CC BY-NC-SA 4.0 |

Las propiedades de referencia de los fluidos de los casos se calculan con CoolProp (Bell et al., 2014). La partición en entrenamiento y prueba usa siempre los 14 primeros caracteres del InChIKey, que agrupan los estereoisómeros de una misma molécula, y se aplica a todas las fuentes de datos.

## Reproducibilidad

- Semillas fijas por pliegue (ver el mapa de pliegues en `docs/ESTRUCTURA_DEL_CODIGO.md`).
- Cada fase tiene un preregistro con hipótesis, umbrales y pruebas estadísticas escritos antes de ver resultados. Los resultados se informan tal cual, también cuando la prueba no se cumplió.
- `docs/SHA256SUMS.txt` lista las sumas SHA-256 de todos los archivos de `kit/`. El código se publica sin cambios respecto de la versión con la que se obtuvieron los resultados, porque varios preregistros fijan el hash de los scripts. Para comprobarlo:

```bash
cd kit
sha256sum -c ../docs/SHA256SUMS.txt
```

## Limitaciones conocidas

- La presión de vapor de compuestos muy polares (amidas, lactonas) y de los alcoholes tiene una cola de error larga.
- En el caso de refrigeración el error del ciclo es mayor que el de SPT-PC-SAFT + Tb; el modelo sirve para ordenar y seleccionar fluidos.
- Una segunda iteración de diseño (M1 a M4, `resultados/segunda_iteracion/`) no pasó sus reglas de aceptación preregistradas y la configuración final se mantiene.
- Solo compuestos puros; las mezclas quedan como trabajo futuro.

## Referencias

Bell, I. H., Wronski, J., Quoilin, S., & Lemort, V. (2014). Pure and pseudo-pure fluid thermophysical property evaluation and the open-source thermophysical property library CoolProp. *Industrial & Engineering Chemistry Research, 53*(6), 2498–2508. https://doi.org/10.1021/ie4033999

Gross, J., & Sadowski, G. (2001). Perturbed-chain SAFT: An equation of state based on a perturbation theory for chain molecules. *Industrial & Engineering Chemistry Research, 40*(4), 1244–1260. https://doi.org/10.1021/ie0003887

Rehner, P., Bauer, G., & Gross, J. (2023). FeOs: An open-source framework for equations of state and classical density functional theory. *Industrial & Engineering Chemistry Research, 62*(12), 5347–5357. https://doi.org/10.1021/acs.iecr.2c04561

Riccardi, D., Trautt, Z., Bazyleva, A., Paulechka, E., Diky, V., Magee, J., Kazakov, A., Townsend, S., & Muzny, C. (2022). Towards improved FAIRness of the ThermoML Archive. *Journal of Computational Chemistry, 43*(12), 879–887. https://doi.org/10.1002/jcc.26842

Span, R. (2000). *Multiparameter equations of state: An accurate source of thermodynamic property data*. Springer. https://doi.org/10.1007/978-3-662-04092-8

Wertheim, M. S. (1984). Fluids with highly directional attractive forces. I. Statistical thermodynamics. *Journal of Statistical Physics, 35*(1–2), 19–34. https://doi.org/10.1007/BF01017362

Winter, B., Rehner, P., Esper, T., Schilling, J., & Bardow, A. (2025). Understanding the language of molecules: Predicting pure component parameters for the PC-SAFT equation of state from SMILES. *Digital Discovery, 4*(5), 1142–1157. https://doi.org/10.1039/d4dd00077c

## Licencia

El código se distribuye con licencia MIT (ver `LICENSE`). Los parámetros de SPT-PC-SAFT de `kit/spt/` conservan su licencia original CC BY-NC-SA 4.0 (solo uso no comercial). Los datos de ThermoML son del NIST.
