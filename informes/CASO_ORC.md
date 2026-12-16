# Caso aplicativo ORC, fluidos de trabajo para centrales geotérmicas binarias

Fecha 04/12/2026. Prueba preregistrada en PREREGISTRO_ORC.md con su Enmienda 1 (SHA‑256 `71ace653be90aeeec4027de376f4823f4a9a5785bc68dc0d2e7d6d70831e448c`, verificado antes del análisis). Se corrió una sola vez, con `python orc_analisis.py`. La salida completa está en orc_analisis_salida.txt y las tablas en orc_props_resumen.csv, orc_props_por_fluido.csv, orc_ciclo_resumen.csv, orc_ciclo_comparacion.csv y orc_orden_resumen.csv.

## Qué se hizo

Se compararon tres ecuaciones contra la ecuación de referencia de CoolProp para 30 fluidos típicos de ciclos Rankine orgánicos. Son 13 hidrocarburos (propano, isobutano, n‑butano, isopentano, n‑pentano, ciclopentano, n‑hexano, isohexano, tolueno y los cuatro butenos), 16 halogenados y otros (R134a, R152a, R227ea, R236fa, R236ea, R245fa, R365mfc, R1234yf, R1234ze(E), R1234ze(Z), R1233zd(E), R1336mzz(Z), R1336mzz(E), R1224yd(Z), RC318 y Novec649) y el siloxano MM.
- Nuestro modelo + Tb. Ensamble de 3 semillas. Es el mismo modelo común del caso de refrigeración, entrenado sin ninguno de los 45 fluidos de los dos casos (ni ningún compuesto con sus mismos 14 primeros caracteres del InChIKey) en ninguna fuente, incluidas las tablas de CoolProp del preentrenamiento. Cada fluido recibe un solo dato, su punto de ebullición normal.
- SPT‑PC‑SAFT + Tb. Con sus parámetros publicados y el mismo dato.
- Referencia. La ecuación de CoolProp de cada fluido.

Propiedades (ORC‑2). En saturación de 30 a 180 °C cada 10 °C (hasta 5 K bajo la temperatura crítica) y en vapor sobrecalentado a 10 y 30 K sobre la saturación. Mediana por fluido y luego mediana entre fluidos.

Ciclo (ORC‑3). Ciclo subcrítico simple con condensación a 35 °C, turbina 0,80, bomba 0,70, vapor saturado a la entrada de la turbina, salmuera con Cp de 4,2 kJ/(kg K) a 120, 150 y 180 °C y pinch de 5 K. Cada ecuación elige su temperatura de evaporación óptima, la que da más trabajo neto por kg de salmuera. Se miden la eficiencia térmica, el trabajo neto por kg de salmuera y la presión de evaporación, y el orden de los fluidos por trabajo neto.

Las pruebas son una Wilcoxon pareada por grupo de fluido (27 grupos, porque los pares E/Z de 2‑buteno, R1234ze y R1336mzz tienen el mismo grafo), con Holm sobre las 11 propiedades y aparte sobre las 9 pruebas del ciclo. "Gana" o "pierde" pide p de Holm menor que 0,05 y el mismo signo en las 3 semillas.

Cobertura. La referencia y SPT tienen todos los puntos. El modelo tiene el 99 % de los puntos de saturación y el 100 % de los de vapor sobrecalentado. En el ciclo, el modelo no converge con RC318 en la semilla 2, así que el ciclo se compara con 29 fluidos.

## Propiedades frente a la referencia

| Propiedad | Nuestro modelo (%) | SPT + Tb (%) | Grupos donde el modelo es mejor | Diferencia mediana (pp) [IC 95 %] | p de Holm | Diferencia por semilla (pp) | Lectura |
|---|---|---|---|---|---|---|---|
| Presión de vapor | 3,79 | 2,63 | 26 % | +1,60 [+0,44, +3,87] | 0,015 | +2,01 / +2,88 / +3,16 | pierde |
| Densidad del líquido saturado | 3,32 | 1,64 | 22 % | +1,36 [+0,81, +2,25] | 0,001 | +1,33 / +3,20 / +1,18 | pierde |
| Densidad del vapor saturado | 9,68 | 6,13 | 30 % | +4,01 [+1,60, +7,81] | 0,028 | +3,39 / +6,53 / +5,33 | pierde |
| Densidad del vapor sobrecalentado | 7,21 | 0,74 | 0 % | +6,47 [+6,05, +8,41] | menor que 0,001 | +7,30 / +9,42 / +5,62 | pierde |
| Cp del líquido saturado | 8,07 | 1,95 | 7 % | +5,77 [+4,57, +7,14] | menor que 0,001 | +10,88 / +3,65 / +4,46 | pierde |
| Cp del vapor saturado | 6,15 | 10,96 | 74 % | −2,00 [−5,63, −0,98] | 0,20 | −5,10 / −3,11 / −5,23 | empate |
| Cp del vapor sobrecalentado | 4,91 | 4,90 | 52 % | −0,31 [−1,30, +1,92] | 1,00 | +0,85 / −0,56 / −1,88 | empate |
| Entalpía de vaporización | 14,08 | 3,12 | 4 % | +9,91 [+8,47, +14,89] | menor que 0,001 | +11,08 / +12,61 / +8,77 | pierde |
| Velocidad del sonido del líquido saturado | 7,51 | 6,54 | 52 % | 0,00 [−3,06, +3,38] | 1,00 | +2,02 / +6,27 / +2,38 | empate |
| Velocidad del sonido del vapor saturado | 4,88 | 2,27 | 7 % | +3,22 [+2,33, +4,52] | menor que 0,001 | +3,15 / +5,79 / +2,77 | pierde |
| Velocidad del sonido del vapor sobrecalentado | 4,14 | 0,55 | 0 % | +3,63 [+3,06, +5,07] | menor que 0,001 | +3,97 / +5,58 / +2,95 | pierde |

El modelo pierde en 8 de las 11 propiedades y empata en 3. El único lado donde está a favor es el Cp del vapor saturado (6,2 % frente a 11,0 %, mejor en las 3 semillas), pero la diferencia no es significativa después de Holm. La desventaja más grande es la entalpía de vaporización (14 % frente a 3 %).

Error por fluido en algunas propiedades (modelo / SPT, %)

| Fluido | Presión de vapor | Densidad del líquido | Densidad del vapor sobrecalentado | Cp del líquido | Entalpía de vaporización | Velocidad del sonido del vapor sobrecalentado |
|---|---|---|---|---|---|---|
| Propano | 4,8 / 1,0 | 11,0 / 0,8 | 6,1 / 0,6 | 8,6 / 3,0 | 19,7 / 3,2 | 1,9 / 0,5 |
| Isobutano | 6,9 / 0,4 | 7,9 / 3,2 | 6,6 / 0,9 | 7,6 / 0,6 | 18,4 / 3,5 | 3,0 / 0,7 |
| n‑Butano | 2,1 / 0,5 | 4,7 / 0,4 | 7,1 / 0,7 | 6,8 / 1,5 | 14,0 / 2,4 | 3,7 / 0,6 |
| Isopentano | 1,7 / 0,4 | 3,5 / 2,0 | 6,6 / 0,5 | 8,8 / 0,9 | 11,3 / 1,7 | 3,4 / 0,4 |
| n‑Pentano | 2,7 / 0,6 | 2,9 / 0,6 | 6,6 / 0,6 | 8,4 / 0,4 | 10,0 / 1,9 | 3,8 / 0,4 |
| Ciclopentano | 1,3 / 2,7 | 3,2 / 4,3 | 6,8 / 0,3 | 7,6 / 3,0 | 9,9 / 2,1 | 3,7 / 0,2 |
| n‑Hexano | 0,9 / 0,7 | 2,3 / 0,9 | 6,2 / 0,7 | 7,4 / 0,4 | 10,0 / 1,2 | 4,2 / 0,5 |
| Isohexano | 0,7 / 0,7 | 1,9 / 0,5 | 6,8 / 0,6 | 7,7 / 0,3 | 10,5 / 1,4 | 4,1 / 0,5 |
| Tolueno | 0,5 / 2,7 | 1,6 / 1,1 | 2,3 / 0,5 | 8,6 / 1,7 | 2,9 / 3,4 | 2,1 / 0,3 |
| 1‑Buteno | 3,3 / 1,8 | 4,6 / 3,4 | 7,8 / 0,7 | 8,5 / 1,0 | 16,0 / 2,7 | 3,6 / 0,3 |
| Isobuteno | 4,4 / 1,0 | 5,5 / 2,2 | 5,7 / 1,3 | 4,4 / 0,6 | 14,2 / 4,3 | 2,8 / 0,7 |
| cis‑2‑Buteno | 1,9 / 2,4 | 6,2 / 5,0 | 6,1 / 0,7 | 7,5 / 1,2 | 11,5 / 1,9 | 2,7 / 0,3 |
| trans‑2‑Buteno | 2,3 / 0,9 | 3,8 / 0,4 | 4,9 / 1,1 | 9,3 / 0,7 | 10,9 / 3,5 | 2,3 / 0,6 |
| R134a | 14,7 / 8,5 | 3,7 / 2,7 | 9,8 / 1,4 | 12,9 / 4,8 | 12,9 / 7,0 | 5,9 / 0,9 |
| R152a | 3,9 / 4,5 | 1,4 / 1,6 | 10,4 / 2,4 | 1,7 / 2,2 | 15,8 / 7,5 | 4,6 / 0,7 |
| R227ea | 11,2 / 9,0 | 2,7 / 0,5 | 14,2 / 1,2 | 11,4 / 4,2 | 19,6 / 2,9 | 8,3 / 1,8 |
| R236fa | 13,1 / 10,4 | 4,6 / 3,6 | 14,9 / 0,7 | 6,8 / 4,5 | 21,8 / 3,7 | 8,3 / 0,6 |
| R236ea | 12,5 / 7,6 | 3,7 / 0,7 | 12,3 / 0,7 | 8,9 / 3,1 | 16,0 / 2,1 | 6,7 / 0,8 |
| R245fa | 10,7 / 9,1 | 5,9 / 2,1 | 16,2 / 0,7 | 0,8 / 4,8 | 20,8 / 2,8 | 8,3 / 0,4 |
| R365mfc | 1,5 / 5,5 | 3,2 / 3,5 | 16,6 / 0,4 | 3,9 / 1,7 | 20,2 / 2,0 | 8,4 / 0,3 |
| R1234yf | 9,5 / 2,4 | 1,2 / 0,4 | 4,6 / 1,2 | 13,7 / 0,3 | 9,6 / 5,2 | 2,3 / 0,6 |
| R1234ze(E) | 16,6 / 5,8 | 2,3 / 2,8 | 7,1 / 1,0 | 14,5 / 2,9 | 12,5 / 4,8 | 4,3 / 0,6 |
| R1234ze(Z) | 2,5 / 2,3 | 3,4 / 1,2 | 12,1 / 3,1 | 9,2 / 1,5 | 18,8 / 6,2 | 5,6 / 1,7 |
| R1233zd(E) | 7,7 / 0,1 | 2,2 / 1,6 | 7,7 / 0,9 | 7,3 / 1,0 | 11,9 / 3,1 | 4,2 / 0,5 |
| R1336mzz(E) | 13,6 / 9,5 | 1,3 / 1,5 | 10,9 / 1,0 | 14,1 / 12,5 | 15,3 / 3,2 | 5,4 / 1,0 |
| R1336mzz(Z) | 3,7 / 4,6 | 1,7 / 1,9 | 18,6 / 1,0 | 7,0 / 3,4 | 24,2 / 2,6 | 9,4 / 0,8 |
| R1224yd(Z) | 9,9 / 2,6 | 3,6 / 5,9 | 7,3 / 1,1 | 9,4 / 3,8 | 11,7 / 4,4 | 3,7 / 0,7 |
| RC318 | 34,1 / 6,6 | 12,2 / 1,5 | 17,7 / 1,5 | 6,3 / 3,4 | 38,8 / 1,8 | 8,9 / 1,5 |
| Novec649 | 1,3 / 5,5 | 2,2 / 0,6 | 19,5 / 0,5 | 9,1 / 3,5 | 23,0 / 3,5 | 10,7 / 0,5 |
| MM | 3,5 / 5,0 | 2,6 / 2,6 | 2,7 / 0,2 | 4,9 / 3,2 | 7,5 / 4,0 | 2,1 / 0,1 |

En presión de vapor el error del modelo es bajo (menos de 4 %) con los hidrocarburos de 5 y más carbonos, el tolueno, R365mfc, Novec649 y MM, aunque en varios de ellos SPT sigue siendo mejor, y alto con los fluorados de 2 a 4 carbonos (R134a, R227ea, R236fa, R236ea, R245fa, R1234ze(E), R1336mzz(E)) y sobre todo con RC318 (34 %).

## Ciclo

| Fuente | Métrica | Nuestro modelo | SPT + Tb | Grupos donde el modelo es mejor | p de Holm | Diferencia por semilla | Lectura |
|---|---|---|---|---|---|---|---|
| 120 °C | Eficiencia (pp) | 0,10 | 0,03 | 15 % | 0,001 | +0,21 / +0,07 / +0,12 | pierde |
| 120 °C | Trabajo neto (%) | 3,53 | 0,65 | 8 % | menor que 0,001 | +3,75 / +3,06 / +2,33 | pierde |
| 120 °C | Presión de evaporación (%) | 5,96 | 3,37 | 38 % | 0,12 | +1,76 / +0,55 / +3,39 | empate |
| 150 °C | Eficiencia (pp) | 0,20 | 0,11 | 35 % | 0,13 | +0,33 / +0,16 / +0,08 | empate |
| 150 °C | Trabajo neto (%) | 5,46 | 1,61 | 8 % | 0,001 | +3,85 / +2,93 / +2,94 | pierde |
| 150 °C | Presión de evaporación (%) | 8,07 | 3,81 | 15 % | menor que 0,001 | +3,23 / +7,38 / +4,66 | pierde |
| 180 °C | Eficiencia (pp) | 0,38 | 0,32 | 27 % | 0,12 | +0,07 / +0,37 / +0,02 | empate |
| 180 °C | Trabajo neto (%) | 5,12 | 3,57 | 35 % | 0,44 | +2,72 / +2,48 / +1,90 | empate |
| 180 °C | Presión de evaporación (%) | 17,94 | 6,52 | 19 % | menor que 0,001 | +11,54 / +3,44 / +14,80 | pierde |

El modelo pierde en 5 de las 9 pruebas y empata en 4. En eficiencia los dos errores son pequeños (de 0,03 a 0,38 puntos porcentuales, sobre eficiencias de 8 a 14 %). El trabajo neto por kg de salmuera tiene un error de 3,5 a 5,5 % con el modelo y de 0,7 a 3,6 % con SPT. La presión de evaporación del modelo se desvía más al subir la temperatura (18 % a 180 °C). La temperatura de evaporación óptima del modelo (promedio de las 3 semillas) coincide con la de la referencia en 21 de los 87 casos de fluido y fuente, es más alta en 45 y más baja en 21. En los fluidos que mejor rinden según la referencia suele ser más baja.

## Orden de los fluidos (¿recomienda el mismo fluido?)

Orden por trabajo neto por kg de salmuera, 29 fluidos.

| Fuente | Mejor según la referencia (trabajo neto, kJ/kg) | Los 3 mejores según la referencia | Mejor según el modelo | Tau del modelo | Coinciden en los 3 mejores (modelo) | Mejor según SPT | Tau de SPT | Coinciden en los 3 mejores (SPT) |
|---|---|---|---|---|---|---|---|---|
| 120 °C | R1234yf (23,3) | R1234yf, R227ea, propano | R227ea | 0,77 | 2 de 3 | R1234yf | 0,93 | 3 de 3 |
| 150 °C | R1234ze(E) (45,7) | R1234ze(E), R152a, R236fa | isobutano | 0,54 | 0 de 3 | R227ea | 0,88 | 1 de 3 |
| 180 °C | isobuteno (78,1) | isobuteno, 1‑buteno, R236ea | R1336mzz(Z) | 0,79 | 1 de 3 | isobutano | 0,77 | 1 de 3 |

El modelo no acierta el mejor fluido en ninguna de las tres fuentes, y cada semilla por separado tampoco. SPT acierta solo a 120 °C. Los mejores fluidos de la referencia están muy cerca entre sí (a 120 °C los tres primeros dan 23,3, 21,5 y 21,1 kJ/kg, y a 150 °C 45,7, 45,4 y 44,9), así que un error de 3 a 5 % en el trabajo neto basta para cambiar el primer lugar. Aun así, el error del modelo cambia el orden más que el de SPT. A 150 °C el modelo pone primero al isobutano (44,6 kJ/kg según el modelo, 37,1 según la referencia), y a 180 °C a R1336mzz(Z) (71,4 según el modelo, 60,2 según la referencia). El orden completo del modelo se parece al de la referencia (tau de 0,54 a 0,79), menos que el de SPT (0,77 a 0,93).

## Qué significa

1. Para el ORC, con un solo dato por fluido (Tb), SPT‑PC‑SAFT + Tb es más exacto que nuestro modelo en casi todas las propiedades y en el trabajo neto del ciclo. El modelo no está listo para recomendar el fluido de trabajo de una central geotérmica binaria con esta configuración.
2. El problema principal es la entalpía de vaporización (14 % de error frente a 3 %), igual que en el caso de refrigeración. Se nota más en el ORC porque el ciclo trabaja lejos del punto de ebullición (hasta 180 °C), donde la presión de vapor calibrada con Tb se desvía más.
3. El modelo sí es competitivo en Cp del vapor (empata y está a favor en saturación) y en velocidad del sonido del líquido, y en la presión de vapor de los hidrocarburos más pesados, el tolueno y el siloxano MM.
4. El resultado no coincide con lo que sugerían las familias de la etapa 6 (donde los hidrocarburos y los halogenados eran familias favorables). En la Fase 6 sin fuga el modelo empata en presión de vapor en esas familias. La diferencia es que aquí se mira un rango de temperatura mucho más amplio y propiedades derivadas (entalpía de vaporización, vapor), y que la referencia es una ecuación de alta exactitud en vez de mediciones dispersas.
5. Una salida posible, que no se probó aquí y queda para trabajo futuro, es calibrar con un dato de presión de vapor a temperatura alta además de Tb (el modo +1 presión de vapor de la Fase 3). Eso no cambia esta prueba, que se corrió una sola vez como estaba preregistrada.

## Limitaciones

1. Compuestos puros y ciclo idealizado (subcrítico simple, sin recuperador, sin límite de temperatura de reinyección de la salmuera).
2. SPT‑PC‑SAFT casi seguro vio estos fluidos al ajustarse, porque son fluidos muy estudiados. Nuestro modelo no vio ninguno, ni en las tablas de CoolProp ni en los datos experimentales. La comparación favorece a SPT.
3. La Tb de 9 fluidos sale de la propia ecuación de referencia (no hay dato de Yaws).
4. El límite superior de la temperatura de evaporación usa la Tc de la referencia para las tres ecuaciones.
5. El modelo no convergió para RC318 en una de las 3 semillas, así que ese fluido no entra en el ciclo del ensamble.
6. El modelo es común con el caso de refrigeración y excluye 45 fluidos en vez de 30 (Enmienda 1 de PREREGISTRO_ORC.md). La exclusión es más estricta, así que no favorece al modelo.
