# Preregistro del caso ORC (fluidos de trabajo para centrales geotérmicas binarias)

Escrito el 04/12/2026, antes de calcular cualquier propiedad o ciclo ORC con cualquiera de las tres ecuaciones. Su hash SHA‑256 se guarda en BITACORA.md. La prueba se corre una sola vez. Si aparece un error de código (no un mal resultado), se corrige, se vuelve a correr y se informan las dos corridas. Toda desviación se informa.

## Fluidos
Los 30 de `orc_fluidos.csv` (salen de `orc_fluidos.py`). Hidrocarburos propano, isobutano, n‑butano, isopentano, n‑pentano, ciclopentano, n‑hexano, isohexano, tolueno, 1‑buteno, isobuteno, trans‑2‑buteno, cis‑2‑buteno. Halogenados y otros R134a, R152a, R227ea, R236fa, R236ea, R245fa, R365mfc, R1234yf, R1234ze(E), R1234ze(Z), R1233zd(E), R1336mzz(Z), R1336mzz(E), R1224yd(Z), RC318, Novec649 y el siloxano MM.
Los pares E/Z (2‑buteno, R1234ze, R1336mzz) tienen el mismo grafo para la GNN. En las pruebas estadísticas se agrupan por los 14 primeros caracteres del InChIKey (27 grupos); en las tablas se muestran fluido por fluido.

## Las tres ecuaciones
1. Referencia. CoolProp 8.1.0, HEOS (ecuación de referencia de cada fluido, con su propio gas ideal).
2. Nuestro modelo + Tb. Entrenado sin ninguno de los 30 fluidos ni otro con sus 14 caracteres en NINGUNA fuente. Red de Helmholtz preentrenada de nuevo sin sus tablas CoolProp (`realtest_orc.py`, igual que realtest.py salvo los fluidos excluidos), luego realft5.py y modeB_decomp.py con FAM=orc, FAMCSV=orc_fluidos.csv, CP_EXCL (30 fluidos CoolProp), NET0=realtest_net_orc.pt, TB=1 WTB=10 EMB=1 PSAT=1 ASSOC=1 WPS=25, 3000 iteraciones, semillas 0, 1 y 2 (folds 50, 51, 52). Modo +Tb igual que calib.py (se ajusta un número por fluido, la escala de temperatura, con su Tb).
3. SPT‑PC‑SAFT + Tb. Parámetros de spt/spt_params.json, escala de ε/k calibrada con el mismo Tb, igual que spt_tb.py.
- Tb. El de Yaws si existe (21 fluidos); si no, el de la ecuación de referencia a 101,325 kPa (9 fluidos). El mismo para modelo y SPT.
- Cp de gas ideal. Modelo y SPT usan la misma (thermoml_support.pkl, la de la tubería). La referencia usa la suya.
- Ensamble. Resultado principal del modelo = promedio de las 3 semillas (promedio de las propiedades predichas en ORC‑2 y promedio de las salidas del ciclo en ORC‑3). También se informa cada semilla.

## ORC‑2. Propiedades
- Saturación. T = 30, 40, …, 180 °C con T ≤ Tc(referencia) − 5 K. Presión de vapor, densidad del líquido y del vapor saturados, Cp del líquido y del vapor saturados, velocidad del sonido del líquido y del vapor saturados, entalpía de vaporización. Cada ecuación usa su propia saturación a esa T.
- Vapor sobrecalentado. P = presión de vapor de la referencia a Tsat = 30, 60, 90, 120 y 150 °C (si Tsat ≤ Tc − 5 K); T = Tsat + 10 K y Tsat + 30 K, con T ≤ 180 °C. Densidad, Cp y velocidad del sonido del vapor. P es una condición de entrada, igual para las tres.
- Métrica. Error relativo absoluto (%) frente a la referencia en cada punto; mediana por fluido usando solo los puntos donde modelo, SPT y referencia tienen valor; luego mediana entre fluidos. Se informa la cobertura (puntos con valor) de cada ecuación.

## ORC‑3. Ciclo
- Subcrítico simple. Bomba, evaporador, turbina, condensador. Condensación a 35 °C (líquido saturado a la entrada de la bomba). Entrada a la turbina vapor saturado a T_evap. Turbina η = 0,80, bomba η = 0,70, trabajo de bomba v_L(35 °C) · ΔP / η. Salida de turbina húmeda permitida.
- Salmuera con Cp constante de 4,2 kJ/(kg K) a 120, 150 y 180 °C, pinch de 5 K comprobado en el punto de burbuja y en el extremo frío del evaporador. Sin límite de temperatura de reinyección.
- T_evap de 45 °C hasta min(T_fuente − 6 K, Tc(referencia) − 5 K) cada 1 K. Cada ecuación elige su T_evap óptima, la que da más trabajo neto por kg de salmuera.
- Salidas por fluido, fuente y ecuación. Eficiencia térmica, trabajo neto por kg de salmuera, presión de evaporación y T_evap óptima.
- Métricas. Error absoluto en eficiencia (puntos porcentuales), error relativo en trabajo neto (%) y en presión de evaporación (%). Orden de los fluidos por trabajo neto por kg de salmuera en cada fuente: tau de Kendall frente al orden de la referencia, si acierta el mejor fluido y cuántos de los 3 mejores coinciden.

## Estadística y lectura
- Wilcoxon pareada por grupo de fluido (error del modelo frente a error de SPT), bilateral. Holm sobre las 11 propiedades de ORC‑2 y, aparte, sobre las 9 combinaciones métrica × fuente de ORC‑3. Biserial de rangos como tamaño del efecto. IC 95 % bootstrap (B = 2000, remuestreo de grupos, semilla 0) de la mediana de la diferencia pareada modelo − SPT.
- Con menos de 10 grupos con valor, solo descriptivo.
- Lectura. Gana (o pierde) si la mediana del error es menor (o mayor), p de Holm < 0,05 y la diferencia de medianas entre modelo y SPT tiene el mismo signo en las 3 semillas. Si no, empate.
- Limitaciones que se declaran de antemano. Compuestos puros, ciclo idealizado, SPT‑PC‑SAFT casi seguro vio estos fluidos al ajustarse, la Tb de 9 fluidos sale de la referencia, y el límite superior de T_evap usa la Tc de la referencia.

## Enmienda 1 (04/12/2026, antes de calcular cualquier propiedad o ciclo ORC con nuestro modelo)
Hash del texto original (todo lo anterior a esta enmienda) `b467f3bbe1ee3aa07c48cbe0b3359985fff91d12aa10771930ff9c936e11b4f0`.
Por un pedido nuevo (caso de refrigeración, que va antes que el ORC), nuestro modelo será un modelo COMÚN a los dos casos. Se entrena sin la unión de los 30 fluidos ORC y los 34 de refrigeración (45 fluidos, `casos_fluidos.csv`), ni otro con sus 14 caracteres, en ninguna fuente. La red de Helmholtz se preentrena sin las tablas CoolProp de esos 45 fluidos (`casos_cp_excluir.txt`, salida realtest_net_casos.pt), y luego realft5.py y modeB_decomp.py corren con FAM=casos y FAMCSV=casos_fluidos.csv, con los mismos folds 50, 51 y 52 y las mismas opciones. Todo lo demás (fluidos ORC, condiciones, métricas, estadística, lectura) queda igual.
Motivo. Ahorrar unas 6 horas de cálculo. La exclusión es más estricta que la original (saca 15 fluidos más del entrenamiento y no agrega ninguno), así que la prueba no se vuelve más fácil para el modelo.
Hasta este momento solo se corrió una prueba del código de la referencia y de SPT en dos fluidos (R245fa e isobutano, archivos con sufijo _prueba) y ningún cálculo ORC con nuestro modelo entrenado para el caso.
