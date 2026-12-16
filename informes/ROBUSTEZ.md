# Fase R. Robustez, incertidumbre por ensamble y dominio de aplicabilidad

Análisis hecho el 05/12/2026 con robustez.py, tal como lo fija PREREGISTRO_R.md (escrito el 04/12 a las 0 y 40, antes de cualquier resultado de familias, hash en BITACORA.md V4). Las tablas salen de los archivos de resultados con armar_robustez.py, sin cifras copiadas a mano.

## Qué se hizo

La prueba son las 8 familias de la Fase 6 y los terpenos, cada una escondida por completo del entrenamiento, con 3 semillas, en modo +Tb y sin fluidos de CoolProp. Para cada molécula (14 caracteres del InChIKey) se usa el error del ensamble (promedio de las predicciones de las 3 semillas) y la dispersión entre semillas (desviación estándar relativa de las 3 predicciones de cada medición, mediana por compuesto). El umbral del dominio de aplicabilidad sale solo de la validación, que es la etapa 5 reentrenada por esqueleto (fold 0, semillas 0, 1 y 2, 159 compuestos de ThermoML al azar, ninguno de la prueba). Es el percentil 90 de la dispersión por molécula en esa validación. Una molécula de prueba se acepta en una propiedad si su dispersión no pasa el umbral.

El preregistro se escribió antes de la corrección de la raíz líquida (Fase 2), así que no dice cuál regla usar. Se informan las dos. La raíz corregida es la que se usa de aquí en adelante, y la regla original es la que existía cuando se escribió el preregistro. Los umbrales de cada regla salen de la validación con esa misma regla.

Desviaciones del preregistro. Los archivos de terpenos con la regla original se generaron antes de que calib.py guardara la predicción de la presión de vapor, así que con esa regla los terpenos no entran en la presión de vapor (con la raíz corregida sí entran, y la presión de vapor no depende de la regla de raíz). En la validación también se sacaron los fluidos de CoolProp, igual que en la prueba, para que la definición sea la misma. Además de lo preregistrado se informa el percentil 90 del error de aceptadas y rechazadas, por el pedido de reportar la cola de errores.

## 1. Error por familia y propiedad

Es la misma tabla de la Fase 6 (RESULTADOS_FAMILIAS_V2.md), con el error del ensamble, la media del error de las 3 semillas por separado y su desviación entre semillas. La lectura es la de la Fase 6 (Wilcoxon por molécula con Holm, y la diferencia tiene que superar la variabilidad entre semillas).

| Familia | Propiedad | Moléculas | Ensamble, raíz corregida (%) | Media de las 3 semillas (%) | DE entre semillas (%) | SPT + Tb (%) | Lectura (corregida) | Ensamble, regla original (%) | Lectura (original) |
|---|---|---|---|---|---|---|---|---|---|
| HC alifáticos | Presión de vapor | 14 | 1,79 | 1,74 | 0,51 | 1,22 | empate | 1,79 | empate |
| HC alifáticos | Densidad | 54 | 1,64 | 1,98 | 0,54 | 2,21 | empate | 2,01 | empate |
| HC alifáticos | Cp | 6 | 4,04 | 3,90 | 1,37 | 2,92 | solo descriptivo (n<10) | 4,40 | solo descriptivo (n<10) |
| HC alifáticos | Velocidad del sonido | 35 | 6,41 | 7,36 | 1,25 | 17,78 | gana | 7,66 | gana |
| Halogenados | Presión de vapor | 58 | 3,71 | 4,77 | 0,43 | 5,71 | empate | 3,71 | empate |
| Halogenados | Densidad | 111 | 4,07 | 4,50 | 0,45 | 2,86 | empate | 4,20 | pierde |
| Halogenados | Cp | 58 | 6,45 | 6,38 | 0,43 | 4,43 | empate | 6,30 | empate |
| Halogenados | Velocidad del sonido | 54 | 3,94 | 4,17 | 0,42 | 12,27 | gana | 3,94 | gana |
| HC aromáticos | Presión de vapor | 12 | 2,20 | 3,12 | 0,86 | 4,20 | empate | 2,20 | empate |
| HC aromáticos | Densidad | 27 | 1,28 | 1,60 | 0,35 | 1,98 | empate | 1,84 | empate |
| HC aromáticos | Cp | 12 | 2,86 | 3,61 | 1,37 | 3,06 | empate | 2,86 | empate |
| HC aromáticos | Velocidad del sonido | 14 | 2,98 | 2,95 | 0,25 | 15,31 | gana | 2,98 | gana |
| Nitrogenados | Presión de vapor | 91 | 10,44 | 10,21 | 1,74 | 8,01 | empate | 10,44 | empate |
| Nitrogenados | Densidad | 121 | 4,40 | 4,94 | 1,66 | 3,89 | empate | 4,54 | empate |
| Nitrogenados | Cp | 52 | 5,48 | 6,19 | 0,54 | 10,98 | gana | 5,48 | gana |
| Nitrogenados | Velocidad del sonido | 63 | 5,25 | 5,58 | 1,94 | 10,83 | gana | 5,25 | gana |
| Ésteres | Presión de vapor | 72 | 7,66 | 8,24 | 1,62 | 7,61 | empate | 7,66 | empate |
| Ésteres | Densidad | 112 | 2,21 | 2,20 | 0,59 | 1,94 | empate | 3,07 | pierde |
| Ésteres | Cp | 28 | 4,43 | 5,45 | 1,22 | 2,65 | empate | 5,22 | empate |
| Ésteres | Velocidad del sonido | 51 | 6,54 | 7,21 | 0,23 | 13,37 | gana | 6,89 | gana |
| Alcoholes | Presión de vapor | 70 | 8,90 | 9,31 | 0,56 | 4,99 | pierde | 8,90 | pierde |
| Alcoholes | Densidad | 85 | 2,62 | 3,32 | 1,02 | 2,03 | empate | 2,68 | empate |
| Alcoholes | Cp | 85 | 6,89 | 7,89 | 0,91 | 7,47 | empate | 6,89 | empate |
| Alcoholes | Velocidad del sonido | 63 | 4,58 | 5,13 | 1,60 | 8,49 | gana | 4,69 | empate |
| Cetonas y aldehídos | Presión de vapor | 29 | 2,51 | 2,16 | 0,79 | 1,54 | empate | 2,51 | empate |
| Cetonas y aldehídos | Densidad | 44 | 1,98 | 2,40 | 1,04 | 2,34 | empate | 2,02 | empate |
| Cetonas y aldehídos | Cp | 5 | 2,30 | 3,93 | 0,71 | 4,78 | solo descriptivo (n<10) | 2,30 | solo descriptivo (n<10) |
| Cetonas y aldehídos | Velocidad del sonido | 16 | 4,77 | 4,78 | 1,31 | 8,46 | empate | 5,51 | empate |
| Éteres | Presión de vapor | 24 | 2,58 | 2,79 | 0,51 | 1,99 | empate | 2,58 | empate |
| Éteres | Densidad | 41 | 1,55 | 1,84 | 0,31 | 1,52 | empate | 1,96 | empate |
| Éteres | Cp | 14 | 4,53 | 4,73 | 0,79 | 3,60 | empate | 3,90 | empate |
| Éteres | Velocidad del sonido | 20 | 6,27 | 6,36 | 0,55 | 12,89 | gana | 7,70 | empate |
| Terpenos | Presión de vapor | 17 | 9,28 | 7,04 | 2,02 | 8,76 | empate | 9,30 | empate |
| Terpenos | Densidad | 17 | 1,67 | 1,96 | 0,39 | 2,06 | empate | 1,75 | empate |
| Terpenos | Cp | 11 | 6,87 | 6,87 | 1,06 | 3,66 | empate | 6,25 | empate |
| Terpenos | Velocidad del sonido | 4 | 6,91 | 6,93 | 3,31 | 17,66 | solo descriptivo (n<10) | 6,91 | solo descriptivo (n<10) |

En 27 de las 36 combinaciones el ensamble queda igual o mejor que la media de las semillas por separado. En las otras 9 queda un poco peor, casi siempre por menos de 0,3 puntos, salvo la presión de vapor de cetonas y aldehídos (2,5 frente a 2,2 %) y la de terpenos (9,3 frente a 7,0 %). La lectura no cambia frente a la Fase 6. El modelo gana en velocidad del sonido en casi todas las familias, empata en densidad, empata en presión de vapor salvo en alcoholes, donde pierde, y en Cp gana solo en nitrogenados.

## 2. ¿La dispersión entre semillas avisa del error?

Correlación de Spearman entre la dispersión y el error del ensamble, juntando las 8 familias y los terpenos (una fila por molécula y familia).

| Propiedad | Moléculas (corregida) | ρ de Spearman, raíz corregida | p | ρ, regla original | p |
|---|---|---|---|---|---|
| Presión de vapor | 387 | 0,65 | 5e-48 | 0,65 | 5e-46 |
| Densidad | 612 | 0,24 | 3e-09 | 0,45 | 3e-31 |
| Cp | 271 | 0,07 | 0.2 | 0,17 | 0.006 |
| Velocidad del sonido | 320 | 0,28 | 3e-07 | 0,46 | 4e-18 |

En presión de vapor la dispersión avisa bien del error (ρ = 0,65 con las dos reglas). En densidad y velocidad del sonido avisa de forma moderada, y con la raíz corregida la relación se debilita (ρ de 0,45 a 0,24 en densidad), porque la regla original producía errores grandes de densidad que también hacían discrepar a las semillas. En Cp la dispersión casi no dice nada (ρ = 0,07 con la raíz corregida, no significativo).

## 3. Regla de dominio de aplicabilidad

| Regla | Propiedad | Umbral (%) | Moléculas de validación | Rechazadas | Error aceptadas (%) [IC 95 %] | Error rechazadas (%) [IC 95 %] | Percentil 90 aceptadas / rechazadas (%) |
|---|---|---|---|---|---|---|---|
| corregida | Presión de vapor | 18,05 | 84 | 37 de 387 (9,6 %) | 5,51 [4,30; 6,64] | 30,57 [20,46; 69,13] | 31,2 / 770,4 |
| corregida | Densidad | 3,80 | 134 | 79 de 612 (12,9 %) | 2,44 [2,23; 2,66] | 3,93 [3,09; 4,68] | 7,7 / 14,6 |
| corregida | Cp | 7,46 | 60 | 26 de 271 (9,6 %) | 5,52 [5,00; 6,24] | 8,94 [3,96; 19,42] | 13,4 / 32,1 |
| corregida | Velocidad del sonido | 9,58 | 69 | 19 de 320 (5,9 %) | 5,22 [4,50; 5,64] | 8,21 [6,55; 10,57] | 11,6 / 20,4 |
| original | Presión de vapor | 18,05 | 84 | 34 de 370 (9,2 %) | 5,51 [4,27; 6,64] | 36,01 [20,85; 87,78] | 31,4 / 953,0 |
| original | Densidad | 34,91 | 134 | 61 de 612 (10,0 %) | 2,68 [2,44; 3,05] | 20,23 [19,65; 21,40] | 9,7 / 36,6 |
| original | Cp | 9,36 | 60 | 16 de 271 (5,9 %) | 5,58 [5,06; 6,28] | 25,44 [4,85; 34,14] | 13,7 / 39,8 |
| original | Velocidad del sonido | 21,08 | 69 | 25 de 320 (7,8 %) | 5,06 [4,32; 5,61] | 22,72 [19,61; 29,73] | 11,9 / 45,0 |

Con la raíz corregida, la regla rechaza entre 6 y 13 % de las moléculas de prueba, cerca del 10 % que se espera si la prueba se parece a la validación. En las cuatro propiedades las moléculas rechazadas tienen más error que las aceptadas. La diferencia es clara en presión de vapor (5,5 % frente a 30,6 %) y en velocidad del sonido (5,2 % frente a 8,2 %), menor en densidad (2,4 % frente a 3,9 %) y dudosa en Cp, donde los intervalos se solapan (5,5 % frente a 8,9 %, IC de 4,0 a 19,4 %). Con la regla original la separación es mucho mayor en densidad, Cp y velocidad del sonido (por ejemplo 2,7 % frente a 20,2 % en densidad), porque los casos de raíz equivocada tenían a la vez error grande y semillas en desacuerdo.

Citral y carvona en densidad. Con la regla original quedan los dos RECHAZADOS (dispersión de 48,8 y 48,7 %, error de 32,7 y 35,8 %), así que la regla habría marcado los dos casos que motivaron la Fase 2. Con la raíz corregida la carvona (l y d agrupadas, porque comparten los 14 caracteres) queda aceptada con 0,1 % de error, y el citral queda rechazado por poco (dispersión de 4,4 % frente a un umbral de 3,8 %) con 3,0 % de error. En presión de vapor el citral también queda rechazado (dispersión de 31,7 %, error de 23,6 %).

## Cola de errores

La regla no atrapa toda la cola. Con la raíz corregida, de las 19 moléculas con más de 100 % de error en presión de vapor (amidas, lactonas y otros compuestos muy polares) quedan rechazadas 11, y de las 87 con más de 20 % quedan rechazadas 26. En densidad rechaza 16 de las 47 moléculas con más de 10 % de error, en Cp 9 de 25 con más de 15 % y en velocidad del sonido 4 de 17 con más de 15 %. El percentil 90 del error de las aceptadas sigue siendo alto en presión de vapor (31 %).

## Qué significa

El desacuerdo entre las 3 semillas es una señal útil y barata de que una predicción puede estar mal, sobre todo en presión de vapor. Con un umbral fijado antes, en datos que no son de prueba, separa un grupo pequeño de moléculas (alrededor de 1 de cada 10) cuyo error es varias veces mayor. No es una garantía. La mayoría de los errores grandes de densidad, Cp y velocidad del sonido pasan la regla, porque las 3 semillas se equivocan de la misma manera. Para Cp la dispersión no sirve como aviso. En la práctica, la regla sirve para avisar, por ejemplo con "predicción poco confiable, revisar", y no reemplaza la validación con datos.

## Límites

Hay una sola validación (fold 0 de la etapa 5, 3 semillas), y el umbral depende de ella. Con 60 a 134 moléculas de validación por propiedad, el percentil 90 tiene incertidumbre propia, que no se estimó porque no estaba preregistrado. Las moléculas rechazadas son pocas (16 a 79 por propiedad), así que sus intervalos son anchos. Tres semillas es el mínimo para medir una dispersión.
