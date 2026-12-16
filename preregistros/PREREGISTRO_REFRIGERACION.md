# Preregistro del caso de refrigeración por compresión de vapor

Escrito el 04/12/2026, antes de calcular el ciclo o las propiedades de refrigeración con nuestro modelo y antes de la corrida completa con la referencia y con SPT‑PC‑SAFT. Su hash SHA‑256 se guarda en BITACORA.md. La prueba se corre una sola vez. Si aparece un error de código (no un mal resultado), se corrige, se vuelve a correr y se informan las dos corridas. Toda desviación se informa.

Antes de escribir este documento solo se hizo una prueba del código del ciclo con la referencia y con SPT en 5 fluidos (R134a, R32, propano, RC318 y R1336mzz(Z)) para comprobar que corre. Con nuestro modelo no se calculó nada. Esa prueba no se usó para elegir fluidos, condiciones ni métricas.

## Fluidos
Los 34 de `refrig_fluidos.csv`, que salen de `refrig_fluidos.py` con una regla fija.
1. Fluido puro de CoolProp (ecuación de referencia) con designación de refrigerante ASHRAE en su nombre o en sus alias (R…, RC…, RE…).
2. Condensación subcrítica a 40 °C con el mismo margen que el ORC, es decir Tc ≥ 45 °C.
3. La ecuación de referencia vale a −10 °C (Tmin de CoolProp por debajo de −10 °C).
4. SMILES válido, datos de apoyo con Cp de gas ideal y parámetros SPT, igual que en ORC‑1.

Entran los siete pedidos (R134a, R1234yf, R1234ze(E), R32, R290 = propano, R600a = isobutano, R152a) y además dimetil éter (RE170), HFE‑143m (RE143a), isopentano (R601a), propileno (R1270), R1123, R1130(E), R115, R1224yd(Z), R1233zd(E), R124, R1243zf, R125, R1336mzz(E), R1336mzz(Z), R143a, R161, R218, R22, R227ea, R236ea, R236fa, R245fa, R365mfc, R40, RC318, n‑butano (R600) y n‑pentano (R601).
Quedan fuera, entre otros, el amoníaco y el agua (sin parámetros SPT), el CO₂, el etano y el R41 (Tc menor que 45 °C), el R1234ze(Z) (su ecuación de referencia empieza en 0 °C) y las mezclas R404A, R407C, R410A y R507A (no son compuestos puros).
El par E/Z de R1336mzz tiene el mismo grafo para la GNN. En las pruebas estadísticas se agrupan por los 14 primeros caracteres del InChIKey (33 grupos); en las tablas se muestran fluido por fluido.

## Las tres ecuaciones
1. Referencia. CoolProp 8.1.0, HEOS, con su propio gas ideal.
2. Nuestro modelo + Tb. Es un modelo COMÚN a refrigeración y ORC, entrenado sin ninguno de los 45 fluidos de la unión (34 de refrigeración y 30 de ORC, 19 en los dos) ni otro con sus 14 caracteres en NINGUNA fuente. Red de Helmholtz preentrenada de nuevo sin sus tablas CoolProp (`realtest_orc.py` con CP_EXCL = `casos_cp_excluir.txt`, 45 fluidos; el preentrenamiento pasa de 128 a 83 fluidos CoolProp), luego realft5.py y modeB_decomp.py con FAM=casos, FAMCSV=casos_fluidos.csv, el mismo CP_EXCL, NET0=realtest_net_casos.pt, TB=1 WTB=10 EMB=1 PSAT=1 ASSOC=1 WPS=25, 3000 iteraciones, semillas 0, 1 y 2 (folds 50, 51, 52). Verificación de fuga en `refrig_fuga.csv` (antes 34 de 34 en CoolProp, 33 en presión de vapor, 27 en Yaws, 27 en el pool de la GNN y 1 en densidad/Cp/w; después 0 en todas, también por 14 caracteres). Modo +Tb igual que calib.py (un número por fluido, la escala de temperatura, ajustado a su Tb), con el código de `orc_modelo.py` (CASO=refrig).
3. SPT‑PC‑SAFT + Tb. Parámetros de spt/spt_params.json, escala de ε/k calibrada con el mismo Tb, igual que spt_tb.py.
- Tb. El de Yaws si existe (27 fluidos); si no, el de la ecuación de referencia a 101,325 kPa (7 fluidos, R1224yd(Z), R1233zd(E), R1234yf, R1234ze(E), R1336mzz(E), R1336mzz(Z) y R365mfc). El mismo para modelo y SPT.
- Cp de gas ideal. Modelo y SPT usan la misma (thermoml_support.pkl). La referencia usa la suya.
- Ensamble. Resultado principal del modelo = promedio de las salidas del ciclo de las 3 semillas (COP, capacidad volumétrica, presiones). También se informa cada semilla.

## Ciclo
- Ciclo simple ideal. 1 vapor saturado a la entrada del compresor a T_evap, 2 descarga del compresor a la presión de condensación con eficiencia isentrópica 0,75, 3 líquido saturado a la salida del condensador a 40 °C, 4 válvula isentálpica (h4 = h3). Sin sobrecalentamiento, sin subenfriamiento y sin pérdidas de presión.
- Evaporación a −10 °C y a 5 °C. Condensación a 40 °C. Cada ecuación usa sus propias presiones de saturación a esas temperaturas.
- Si la compresión isentrópica desde vapor saturado termina dentro de la campana (fluidos "secos", como RC318), h2s se calcula con el título a la presión de condensación.
- COP = (h1 − h4) / (h2 − h1). Capacidad volumétrica = ρ del vapor a la entrada del compresor × (h1 − h4), en kJ/m³.

## Métricas y pruebas
- Primarias, por fluido y T_evap. Error relativo absoluto (%) frente a la referencia en COP, capacidad volumétrica, presión de evaporación y presión de condensación.
- 7 pruebas. COP a −10 y a 5 °C, capacidad volumétrica a −10 y a 5 °C, presión de evaporación a −10 y a 5 °C, presión de condensación a 40 °C. Holm sobre las 7.
- Mejor fluido. Para cada T_evap, el fluido de mayor COP y el de mayor capacidad volumétrica según la referencia, y si el ensamble del modelo (y SPT, y cada semilla) elige el mismo. Además, tau de Kendall frente al orden de la referencia y cuántos de los 3 mejores coinciden. Se calcula con todos los fluidos con resultado en las tres ecuaciones y, aparte, solo con los 7 pedidos. Es descriptivo.
- Secundarias, solo descriptivas. Propiedades de saturación a −10, 5 y 40 °C (presión de vapor, densidad del líquido y del vapor, entalpía de vaporización, Cp del líquido y del vapor, velocidad del sonido del vapor) y temperatura de descarga (error en K).
- Cobertura. Si una ecuación no converge para un fluido o una condición, se informa como falta de cobertura. Las pruebas usan los fluidos con valor en las tres ecuaciones.

## Estadística y lectura
- Wilcoxon pareada por grupo de fluido (error del modelo frente a error de SPT), bilateral. Biserial de rangos como tamaño del efecto. IC 95 % bootstrap (B = 2000, remuestreo de grupos, semilla 0) de la mediana de la diferencia pareada modelo − SPT.
- Con menos de 10 grupos con valor, solo descriptivo.
- Lectura. Gana (o pierde) si la mediana del error es menor (o mayor), p de Holm < 0,05 y la diferencia de medianas entre modelo y SPT tiene el mismo signo en las 3 semillas. Si no, empate.
- Limitaciones declaradas de antemano. Compuestos puros, ciclo idealizado, SPT‑PC‑SAFT casi seguro vio estos fluidos al ajustarse, la Tb de 7 fluidos sale de la referencia, y en algunos fluidos la Tb de Yaws difiere de la de la referencia en varios kelvin (R1123 unos 9 K, R1243zf unos 7 K), lo que afecta por igual a modelo y SPT.

## Relación con el caso ORC
El caso ORC usará el mismo modelo común. Esto cambia el modelo descrito en PREREGISTRO_ORC.md (que excluía solo los 30 fluidos ORC). Se agrega allí una enmienda fechada antes de calcular cualquier propiedad o ciclo ORC con el modelo. La exclusión es más estricta (saca más datos y no agrega ninguno), y el motivo es ahorrar unas 6 horas de cálculo al no entrenar dos modelos.
