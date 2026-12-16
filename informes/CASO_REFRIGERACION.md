# Caso aplicativo de refrigeración por compresión de vapor

Fecha 04/12/2026. Prueba preregistrada en PREREGISTRO_REFRIGERACION.md (SHA‑256 `4b13a5022093f271aeeb36f3af0fea29267f8af80b7f9d5ddb160fdf6adc2dd9`, verificado antes del análisis). Se corrió una sola vez, con `python refrig_analisis.py 50 51 52`. La salida completa está en refrig_analisis_salida.txt y las tablas en refrig_resumen.csv, refrig_orden.csv, refrig_props_resumen.csv y refrig_comparacion.csv.

## Qué se hizo

Se calculó un ciclo simple de refrigeración para 34 refrigerantes puros con tres ecuaciones y se comparó cada una con la ecuación de referencia de CoolProp.
- Nuestro modelo + Tb. Es el ensamble de 3 semillas de un modelo entrenado sin ninguno de los 34 fluidos (ni los 11 que solo son de ORC, ni ningún compuesto con sus mismos 14 primeros caracteres del InChIKey) en ninguna fuente, incluidas las tablas de CoolProp del preentrenamiento. Cada fluido recibe un solo dato, su punto de ebullición normal.
- SPT‑PC‑SAFT + Tb. Con sus parámetros publicados y el mismo dato.
- Referencia. La ecuación de CoolProp de cada fluido.

El ciclo tiene evaporación a −10 °C y a 5 °C, condensación a 40 °C, vapor saturado a la entrada del compresor, líquido saturado a la salida del condensador y compresor con eficiencia isentrópica 0,75. Se miden el COP, la capacidad volumétrica (cuánto frío da cada metro cúbico de vapor que entra al compresor) y las presiones de evaporación y de condensación. Entran los siete refrigerantes pedidos (R134a, R1234yf, R1234ze(E), R32, R290 o propano, R600a o isobutano y R152a) y 27 más con ecuación de referencia.

Cobertura. La referencia y SPT dan ciclo para los 34 fluidos. El modelo da ciclo para los 34 en las semillas 0 y 1, y para 33 en la semilla 2 (no converge con RC318). Por eso el ensamble y las pruebas usan 33 fluidos, que son 32 grupos porque R1336mzz(E) y R1336mzz(Z) tienen el mismo grafo.

## Resultado principal

Error relativo absoluto frente a la referencia, mediana entre fluidos. La prueba es una Wilcoxon pareada por grupo de fluido con corrección de Holm sobre las 7 pruebas. "Gana" o "pierde" pide p de Holm menor que 0,05 y el mismo signo en las 3 semillas.

| Métrica | T de evaporación | Nuestro modelo (%) | SPT + Tb (%) | Grupos donde el modelo es mejor | Diferencia mediana (pp) [IC 95 %] | p de Holm | Biserial | Modelo por semilla (%) | Lectura |
|---|---|---|---|---|---|---|---|---|---|
| COP | −10 °C | 3,57 | 0,50 | 19 % | +3,08 [+2,23, +3,70] | 0,0002 | +0,77 | 4,80 / 2,73 / 3,57 | pierde |
| COP | 5 °C | 2,54 | 0,49 | 19 % | +2,17 [+1,47, +2,66] | 0,003 | +0,64 | 3,52 / 1,98 / 2,50 | pierde |
| Capacidad volumétrica | −10 °C | 6,97 | 1,55 | 13 % | +5,25 [+3,59, +6,88] | 6e‑07 | +0,94 | 7,67 / 4,55 / 6,48 | pierde |
| Capacidad volumétrica | 5 °C | 7,50 | 1,54 | 3 % | +5,23 [+3,95, +6,39] | 1e‑08 | +0,99 | 8,10 / 5,43 / 8,48 | pierde |
| Presión de evaporación | −10 °C | 2,44 | 1,13 | 41 % | +0,23 [−0,09, +0,99] | 0,02 | +0,47 | 1,67 / 1,75 / 2,66 | pierde |
| Presión de evaporación | 5 °C | 2,00 | 1,18 | 28 % | +0,42 [+0,07, +0,96] | 0,008 | +0,57 | 2,22 / 2,20 / 2,71 | pierde |
| Presión de condensación | 40 °C | 6,15 | 2,45 | 22 % | +1,93 [+0,81, +3,79] | 2e‑05 | +0,84 | 5,61 / 3,99 / 6,66 | pierde |

En las 7 pruebas el modelo pierde frente a SPT‑PC‑SAFT, con el mismo signo en las 3 semillas. La diferencia más grande está en la capacidad volumétrica (unos 5 puntos). En la presión de evaporación la diferencia es pequeña (0,2 a 0,4 puntos) y el intervalo de −10 °C toca el cero, aunque la prueba de rangos sale significativa.

## Mejor fluido

¿Elige el modelo el mismo refrigerante que la referencia? Se ordenaron los fluidos por COP y por capacidad volumétrica en cada temperatura de evaporación, con los 33 fluidos y con los 7 pedidos. Tau de Kendall mide cuánto se parece el orden completo al de la referencia (1 es idéntico).

| T de evaporación | Métrica | Conjunto | Mejor según la referencia | ¿El modelo acierta? | Tau del modelo | Coinciden en los 3 mejores (modelo) | ¿SPT acierta? | Tau de SPT | Coinciden en los 3 mejores (SPT) |
|---|---|---|---|---|---|---|---|---|---|
| −10 °C | COP | 33 fluidos | R1130(E) | sí | 0,86 | 2 de 3 | sí | 0,86 | 2 de 3 |
| −10 °C | COP | 7 pedidos | R152a | sí | 0,71 | 2 de 3 | sí | 0,71 | 2 de 3 |
| −10 °C | Capacidad volumétrica | 33 fluidos | R32 | sí | 0,96 | 3 de 3 | sí | 0,97 | 3 de 3 |
| −10 °C | Capacidad volumétrica | 7 pedidos | R32 | sí | 0,90 | 2 de 3 | sí | 0,90 | 2 de 3 |
| 5 °C | COP | 33 fluidos | R1130(E) | sí | 0,84 | 2 de 3 | sí | 0,88 | 3 de 3 |
| 5 °C | COP | 7 pedidos | R152a | sí | 0,81 | 3 de 3 | sí | 0,90 | 3 de 3 |
| 5 °C | Capacidad volumétrica | 33 fluidos | R32 | sí | 0,94 | 2 de 3 | sí | 0,96 | 3 de 3 |
| 5 °C | Capacidad volumétrica | 7 pedidos | R32 | sí | 0,90 | 2 de 3 | sí | 1,00 | 3 de 3 |

El modelo acierta el mejor fluido en los 8 casos, y también cada semilla por separado. SPT también acierta en los 8. El orden completo del modelo se parece mucho al de la referencia (tau de 0,71 a 0,96), igual o un poco menos que el de SPT. Esta parte es descriptiva, como estaba preregistrado.

## Los siete refrigerantes pedidos

Evaporación a −10 °C (la presión de condensación es la misma a las dos temperaturas de evaporación)

| Fluido | COP ref / modelo / SPT | Capacidad volumétrica ref / modelo / SPT (kJ/m³) | P evaporación ref / modelo / SPT (kPa) | P condensación ref / modelo / SPT (kPa) |
|---|---|---|---|---|
| R134a | 3,02 / 2,91 / 3,06 | 1368 / 1216 / 1311 | 200,6 / 195,8 / 195,8 | 1017 / 911 / 943 |
| R1234yf | 2,82 / 2,67 / 2,83 | 1278 / 1154 / 1265 | 221,8 / 221,7 / 220,1 | 1018 / 955 / 997 |
| R1234ze(E) | 2,98 / 2,83 / 3,00 | 994 / 873 / 969 | 147,4 / 145,5 / 146,0 | 766 / 686 / 731 |
| R32 | 2,96 / 2,94 / 3,07 | 3768 / 3505 / 3622 | 582,6 / 556,5 / 555,4 | 2478 / 2231 / 2278 |
| R290 (propano) | 2,97 / 2,78 / 2,97 | 1958 / 1940 / 1940 | 345,3 / 361,6 / 343,2 | 1369 / 1460 / 1358 |
| R600a (isobutano) | 3,08 / 2,95 / 3,10 | 737 / 729 / 739 | 108,5 / 108,7 / 108,3 | 531 / 571 / 529 |
| R152a | 3,18 / 3,09 / 3,22 | 1339 / 1272 / 1318 | 181,5 / 179,8 / 179,6 | 909 / 894 / 876 |

Evaporación a 5 °C

| Fluido | COP ref / modelo / SPT | Capacidad volumétrica ref / modelo / SPT (kJ/m³) | P evaporación ref / modelo / SPT (kPa) |
|---|---|---|---|
| R134a | 4,91 / 4,79 / 4,97 | 2485 / 2178 / 2338 | 349,7 / 334,4 / 335,0 |
| R1234yf | 4,68 / 4,51 / 4,70 | 2315 / 2088 / 2281 | 373,0 / 369,7 / 368,4 |
| R1234ze(E) | 4,89 / 4,72 / 4,92 | 1846 / 1598 / 1776 | 259,3 / 250,1 / 253,4 |
| R32 | 4,75 / 4,74 / 4,91 | 6227 / 5659 / 5897 | 951,5 / 898,1 / 896,1 |
| R290 (propano) | 4,82 / 4,57 / 4,82 | 3270 / 3301 / 3239 | 551,1 / 584,8 / 547,3 |
| R600a (isobutano) | 5,01 / 4,85 / 5,03 | 1327 / 1364 / 1328 | 186,7 / 192,5 / 186,3 |
| R152a | 5,10 / 4,98 / 5,15 | 2367 / 2284 / 2305 | 314,8 / 311,1 / 308,6 |

En los siete el modelo da un COP algo menor que la referencia (de 0,01 a 0,25). En los fluorados subestima la presión de condensación (R134a 10 %, R1234ze(E) 10 %, R32 10 %), y en los hidrocarburos la sobreestima (propano 7 %, isobutano 7 %). Las presiones de evaporación, más cerca del punto de ebullición con que se calibra, salen mejor.

Los fluidos con mayor error de COP del modelo (a −10 °C) son R218 (21 %), R1123 (11 %), R227ea (9 %), R115 (7 %), propano (6 %) y propileno (6 %). R1123 es difícil también para SPT (15 %), porque su Tb de Yaws difiere unos 9 K de la de la referencia.

## Propiedades de saturación (descriptivas)

Error relativo absoluto frente a la referencia, mediana entre fluidos, ensamble del modelo frente a SPT + Tb.

| Propiedad | −10 °C modelo / SPT (%) | 5 °C modelo / SPT (%) | 40 °C modelo / SPT (%) |
|---|---|---|---|
| Presión de vapor | 2,43 / 1,09 | 1,95 / 1,21 | 6,15 / 2,45 |
| Densidad del líquido | 1,68 / 1,00 | 2,02 / 1,06 | 2,44 / 1,62 |
| Densidad del vapor | 5,45 / 2,18 | 6,42 / 2,67 | 6,76 / 5,71 |
| Entalpía de vaporización | 6,22 / 1,40 | 7,85 / 1,32 | 11,58 / 2,55 |
| Cp del líquido | 6,84 / 3,26 | 6,49 / 2,67 | 5,46 / 2,58 |
| Cp del vapor | 2,52 / 4,07 | 2,22 / 5,60 | 2,79 / 11,18 |
| Velocidad del sonido del vapor | 2,63 / 0,56 | 3,10 / 0,77 | 3,80 / 1,37 |

Temperatura de descarga del compresor, error mediano 2,21 K (modelo) frente a 0,98 K (SPT) a −10 °C, y 1,82 K frente a 0,77 K a 5 °C.

El modelo solo gana en Cp del vapor, sobre todo a 40 °C (2,8 % frente a 11,2 %). En todo lo demás SPT está más cerca de la referencia. La mayor desventaja es la entalpía de vaporización (6 a 12 % frente a 1 a 3 %).

## Qué significa

1. Para elegir el refrigerante, el modelo sirve. Con solo la estructura de la molécula y su punto de ebullición, y sin haber visto ninguno de estos fluidos, eligió el mismo mejor fluido que la ecuación de referencia en todos los casos, y su orden se parece mucho al de la referencia.
2. Para calcular el ciclo con precisión, SPT‑PC‑SAFT + Tb es mejor en este caso. El error del modelo en COP (2,5 a 3,6 %) y sobre todo en capacidad volumétrica (7 a 7,5 %) es varias veces el de SPT (0,5 % y 1,5 %).
3. La causa más probable es la entalpía de vaporización. El modelo la calcula con un error de 6 a 12 %, lo que equivale a que la pendiente de la curva de presión de vapor no es la correcta. Con un solo dato, el punto de ebullición, la presión queda bien cerca de esa temperatura (evaporación) y se desvía al alejarse (condensación a 40 °C), en un sentido para los fluorados y en el otro para los hidrocarburos. Esto también explica el error en la capacidad volumétrica, que depende de la densidad del vapor y de la entalpía de vaporización.
4. Este resultado es distinto del que se esperaba por las familias (en la Fase 6 parcial el modelo empata en presión de vapor con halogenados y HC alifáticos). Hay que leerlo junto con la limitación 3 de abajo, que favorece a SPT.

## Limitaciones

1. Compuestos puros y ciclo idealizado (sin sobrecalentamiento ni subenfriamiento, sin pérdidas de presión).
2. Una sola temperatura de condensación (40 °C) y dos de evaporación.
3. SPT‑PC‑SAFT casi seguro vio estos fluidos al ajustarse, porque son refrigerantes muy estudiados. Nuestro modelo no vio ninguno, ni en las tablas de CoolProp ni en los datos experimentales. La comparación favorece a SPT y no se puede corregir sin reentrenar SPT.
4. La Tb de 7 fluidos sale de la propia ecuación de referencia (no hay dato de Yaws). En R1123 y R1243zf la Tb de Yaws difiere varios kelvin de la de la referencia, lo que afecta por igual al modelo y a SPT.
5. El modelo no convergió para RC318 en una de las 3 semillas, así que ese fluido no entra en el ensamble.
6. El control del modelo común sobre los compuestos de prueba de ThermoML no se pudo calcular (solo había 1 compuesto con densidad, Cp o velocidad del sonido). No forma parte del preregistro (BITACORA.md, V20).
