# Familias escondidas sin fuga (Fase 6). Resultados

## Qué pregunta responde

Si el modelo se entrena sin ninguna molécula de una familia química, cuánto se equivoca en esa familia frente a SPT‑PC‑SAFT calibrado con el mismo dato (el punto de ebullición). Es la versión corregida de la etapa 6 de 03_resultados.md. Esa etapa se corrió una vez por familia, cuando realft5.py todavía no excluía la familia completa, así que podía haber fuga.

## Cómo se hizo

- Cada familia de families.csv se excluyó completa, con sus estereoisómeros (los mismos 14 primeros caracteres del InChIKey), de todas las fuentes de entrenamiento. Las fuentes son las mediciones de densidad, Cp y velocidad del sonido, la presión de vapor, los puntos de ebullición de Yaws y el conjunto de constantes críticas con que se entrena la GNN.
- Tres semillas por familia (0, 1 y 2), con la misma red preentrenada y las mismas opciones del modelo completo (TB=1 WTB=10 EMB=1 PSAT=1 ASSOC=1 WPS=25, 3000 iteraciones).
- Modo +Tb. El modelo ajusta un número por compuesto (su escala de temperatura) con el punto de ebullición de Yaws. SPT‑PC‑SAFT ajusta la escala de ε/k con el mismo dato.
- El error del modelo es el del ensamble, es decir el promedio de las predicciones de las 3 semillas en cada medición. Se toma el error relativo absoluto por medición, luego la mediana por compuesto, la mediana por molécula (14 caracteres) y la mediana entre moléculas. Se sacan las moléculas que son fluidos de CoolProp, porque la red de Helmholtz se preentrenó con ellos.
- Estadística. Wilcoxon pareada por molécula (ensamble frente a SPT + Tb), corrección de Holm sobre todas las pruebas con al menos 10 moléculas, intervalo de confianza bootstrap de la diferencia mediana (2000 remuestreos, semilla 0) y biserial de rangos.
- Lectura. Gana o pierde si p de Holm es menor que 0,05, la diferencia con SPT tiene el mismo signo en las 3 semillas y su promedio supera dos veces la desviación del error del modelo entre semillas. Si no, empate. Con menos de 10 moléculas solo se describe.
- Dos reglas de raíz líquida. La original y la corregida en la Fase 2 (la raíz líquida estable de mayor densidad). Se informan las dos. La corregida es la que se usa de aquí en adelante, pero el entrenamiento se hizo con la original.
- Código. analisis_familias.py (sin REGLA y con REGLA=mayor) y las tablas con informe_familias.py, que las arma directo desde familias_v2.csv y familias_v2_raiz.csv.


## Estado

Versión del 05/12/2026, 0 y 25. Terminaron las 8 familias (3 semillas y reevaluación de raíz cada una), todas con SPT‑PC‑SAFT + Tb. En éteres la semilla 0 divergió en el primer intento (la pérdida dio NaN en la iteración 2200) y se repitió una vez con la misma configuración; la repetición terminó bien.

Desde las 16 y 20 del 04/12, Windows (Control inteligente de aplicaciones) bloqueó en esta laptop la librería que usa SPT‑PC‑SAFT. A las 23 y 47 ya volvía a cargar, sin que se cambiara ninguna configuración, y no se sabe desde qué hora. SPT de cetonas y aldehídos y de éteres, y la confirmación de alcoholes, se calcularon entonces en la laptop con la carpeta spt_pendiente/ (los mismos scripts y entradas preparados para otra computadora) y se trajeron con traer_spt.py, que comprobó los hashes de las entradas. En alcoholes, el SPT de las semillas 1 y 2, que antes se había tomado de la semilla 0, salió idéntico al calculado, con las dos reglas de raíz. Ya no queda nada por confirmar.

Los p de Holm se corrigen sobre todas las pruebas de la tabla (8 familias y terpenos), así que algunos cambiaron un poco frente a la versión de 6 familias.


## Resultados frente a SPT‑PC‑SAFT + Tb

| Familia | Propiedad | Moléculas | Modelo, regla original (%) | Modelo, raíz corregida (%) | SPT + Tb (%) | DE entre semillas (%) | Diferencia mediana, raíz corregida [IC 95 %] | Diferencia por semilla, raíz corregida | p Holm original / corregida | Lectura original / corregida | Etapa 6 antigua, modelo / SPT (%) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| HC alifáticos | Presión de vapor | 14 | 1,79 | 1,79 | 1,22 | 0,51 | 0,14 [-0,35; 1,50] | +0,23;+0,21;+1,10 | 1,000 / 1,000 | empate / empate | 1,8 / 2,4 |
| HC alifáticos | Densidad | 54 | 2,01 | 1,64 | 2,21 | 0,54 | -0,27 [-0,51; 0,26] | -0,44;+0,38;-0,63 | 1,000 / 1,000 | empate / empate | 3,6 / 2,0 |
| HC alifáticos | Cp | 6 | 4,40 | 4,04 | 2,92 | 1,37 | 0,93 [; ] | +0,60;+2,49;-0,17 |  /  | descriptivo / descriptivo | 6,2 / 3,4 |
| HC alifáticos | Velocidad del sonido | 35 | 7,66 | 6,41 | 17,78 | 1,25 | -8,97 [-12,44; -7,73] | -10,63;-9,07;-11,55 | 0,000 / 0,000 | gana / gana | 5,3 / 18,0 |
| Halogenados | Presión de vapor | 58 | 3,71 | 3,71 | 5,71 | 0,43 | -0,39 [-2,53; 0,02] | -1,42;-0,58;-0,82 | 0,675 / 0,711 | empate / empate | 3,7 / 5,2 |
| Halogenados | Densidad | 111 | 4,20 | 4,07 | 2,86 | 0,45 | 1,63 [0,03; 2,36] | +2,08;+1,19;+1,67 | 0,041 / 0,325 | pierde / empate | 3,8 / 2,9 |
| Halogenados | Cp | 58 | 6,30 | 6,45 | 4,43 | 0,43 | 2,14 [-0,09; 4,09] | +1,51;+1,97;+2,37 | 0,671 / 0,494 | empate / empate | 4,1 / 4,3 |
| Halogenados | Velocidad del sonido | 54 | 3,94 | 3,94 | 12,27 | 0,42 | -8,29 [-9,39; -6,74] | -8,22;-8,46;-7,63 | 0,000 / 0,000 | gana / gana | 5,3 / 12,3 |
| HC aromáticos | Presión de vapor | 12 | 2,20 | 2,20 | 4,20 | 0,86 | -0,37 [-2,64; 2,22] | -0,72;-2,06;-0,46 | 1,000 / 1,000 | empate / empate | 4,2 / 4,2 |
| HC aromáticos | Densidad | 27 | 1,84 | 1,28 | 1,98 | 0,35 | -1,24 [-2,39; -0,53] | -0,73;-0,02;-0,38 | 1,000 / 0,213 | empate / empate | 1,3 / 1,9 |
| HC aromáticos | Cp | 12 | 2,86 | 2,86 | 3,06 | 1,37 | -0,97 [-2,22; 3,08] | -0,10;+2,12;-0,37 | 1,000 / 1,000 | empate / empate | 5,4 / 3,6 |
| HC aromáticos | Velocidad del sonido | 14 | 2,98 | 2,98 | 15,31 | 0,25 | -13,39 [-16,31; -10,86] | -12,08;-12,53;-12,48 | 0,003 / 0,003 | gana / gana | 2,0 / 15,3 |
| Nitrogenados | Presión de vapor | 91 | 10,44 | 10,44 | 8,01 | 1,74 | 0,50 [-0,79; 3,66] | +2,93;+0,21;+3,46 | 1,000 / 1,000 | empate / empate | 10,2 / 8,0 |
| Nitrogenados | Densidad | 121 | 4,54 | 4,40 | 3,89 | 1,66 | 0,44 [-0,37; 2,54] | -0,06;+2,96;+0,25 | 0,146 / 1,000 | empate / empate | 6,6 / 4,0 |
| Nitrogenados | Cp | 52 | 5,48 | 5,48 | 10,98 | 0,54 | -4,08 [-7,97; -2,43] | -5,38;-4,63;-4,35 | 0,013 / 0,014 | gana / gana | 5,2 / 11,0 |
| Nitrogenados | Velocidad del sonido | 63 | 5,25 | 5,25 | 10,83 | 1,94 | -5,40 [-7,10; -3,17] | -5,42;-7,09;-3,23 | 0,000 / 0,000 | gana / gana | 5,0 / 10,6 |
| Ésteres | Presión de vapor | 72 | 7,66 | 7,66 | 7,61 | 1,62 | -0,17 [-1,79; -0,01] | -0,32;+2,51;-0,27 | 1,000 / 1,000 | empate / empate | 7,3 / 7,1 |
| Ésteres | Densidad | 112 | 3,07 | 2,21 | 1,94 | 0,59 | 0,03 [-0,69; 0,52] | +0,42;-0,40;+0,75 | 0,002 / 1,000 | pierde / empate | 2,3 / 1,9 |
| Ésteres | Cp | 28 | 5,22 | 4,43 | 2,65 | 1,22 | 1,48 [-0,07; 2,14] | +2,86;+3,99;+1,56 | 0,859 / 1,000 | empate / empate | 7,0 / 2,7 |
| Ésteres | Velocidad del sonido | 51 | 6,89 | 6,54 | 13,37 | 0,23 | -6,91 [-8,46; -5,26] | -5,93;-6,20;-6,38 | 0,015 / 0,000 | gana / gana | 8,1 / 13,4 |
| Alcoholes | Presión de vapor | 70 | 8,90 | 8,90 | 4,99 | 0,56 | 4,42 [3,51; 6,19] | +4,73;+4,55;+3,68 | 0,000 / 0,000 | pierde / pierde | 8,5 / 5,5 |
| Alcoholes | Densidad | 85 | 2,68 | 2,62 | 2,03 | 1,02 | 0,34 [0,02; 1,18] | +0,21;+1,44;+2,22 | 0,398 / 1,000 | empate / empate | 6,6 / 2,1 |
| Alcoholes | Cp | 85 | 6,89 | 6,89 | 7,47 | 0,91 | 1,13 [0,41; 1,91] | -0,45;+1,36;+0,35 | 1,000 / 1,000 | empate / empate | 8,3 / 7,2 |
| Alcoholes | Velocidad del sonido | 63 | 4,69 | 4,58 | 8,49 | 1,60 | -2,79 [-5,29; -0,91] | -5,09;-1,94;-3,04 | 0,182 / 0,014 | empate / gana | 10,1 / 8,6 |
| Cetonas y aldehídos | Presión de vapor | 29 | 2,51 | 2,51 | 1,54 | 0,79 | 0,14 [-0,19; 1,18] | +0,94;-0,28;+1,20 | 1,000 / 1,000 | empate / empate | 3,7 / 1,6 |
| Cetonas y aldehídos | Densidad | 44 | 2,02 | 1,98 | 2,34 | 1,04 | -0,61 [-1,24; 0,31] | +0,10;-0,99;+1,09 | 1,000 / 1,000 | empate / empate | 2,0 / 2,3 |
| Cetonas y aldehídos | Cp | 5 | 2,30 | 2,30 | 4,78 | 0,71 | -3,75 [; ] | -1,55;-0,88;-0,12 |  /  | descriptivo / descriptivo | 4,0 / 4,3 |
| Cetonas y aldehídos | Velocidad del sonido | 16 | 5,51 | 4,77 | 8,46 | 1,31 | -3,97 [-10,32; 1,39] | -3,19;-5,16;-2,67 | 1,000 / 0,401 | empate / empate | 1,9 / 8,5 |
| Éteres | Presión de vapor | 24 | 2,58 | 2,58 | 1,99 | 0,51 | -0,02 [-0,66; 0,48] | +0,97;+0,22;+1,20 | 1,000 / 1,000 | empate / empate | 3,0 / 1,9 |
| Éteres | Densidad | 41 | 1,96 | 1,55 | 1,52 | 0,31 | -0,20 [-1,06; 0,17] | +0,58;+0,41;-0,03 | 1,000 / 1,000 | empate / empate | 1,2 / 1,6 |
| Éteres | Cp | 14 | 3,90 | 4,53 | 3,60 | 0,79 | 0,88 [-1,97; 3,11] | +1,34;+0,25;+1,80 | 1,000 / 1,000 | empate / empate | 4,7 / 3,4 |
| Éteres | Velocidad del sonido | 20 | 7,70 | 6,27 | 12,89 | 0,55 | -8,04 [-11,30; -1,50] | -7,15;-6,09;-6,35 | 0,404 / 0,018 | empate / gana | 4,9 / 13,4 |
| Terpenos (folds 9 a 11) | Presión de vapor | 17 | 9,30 | 9,28 | 8,76 | 2,02 | -0,51 [-4,76; 1,63] | +0,54;-2,31;-3,37 | 1,000 / 1,000 | empate / empate | — |
| Terpenos (folds 9 a 11) | Densidad | 17 | 1,75 | 1,67 | 2,06 | 0,39 | 0,05 [-2,60; 0,94] | +0,34;-0,41;-0,22 | 1,000 / 1,000 | empate / empate | — |
| Terpenos (folds 9 a 11) | Cp | 11 | 6,25 | 6,87 | 3,66 | 1,06 | 2,18 [-1,06; 5,98] | +4,16;+3,39;+2,08 | 1,000 / 1,000 | empate / empate | — |
| Terpenos (folds 9 a 11) | Velocidad del sonido | 4 | 6,91 | 6,91 | 17,66 | 3,31 | -13,08 [; ] | -12,08;-6,95;-13,14 |  /  | descriptivo / descriptivo | — |

| Propiedad | Gana (original / corregida) | Empate | Pierde | Solo descriptivo |
|---|---|---|---|---|
| Presión de vapor | 0 / 0 | 7 / 7 | 1 / 1 | 0 / 0 |
| Densidad | 0 / 0 | 6 / 8 | 2 / 0 | 0 / 0 |
| Cp | 1 / 1 | 5 / 5 | 0 / 0 | 2 / 2 |
| Velocidad del sonido | 5 / 7 | 3 / 1 | 0 / 0 | 0 / 0 |

Familias incluidas (8) HC alifáticos, Halogenados, HC aromáticos, Nitrogenados, Ésteres, Alcoholes, Cetonas y aldehídos, Éteres.


## Cola de errores (modelo / SPT + Tb)

Raíz corregida, sin CoolProp, ensamble. Los 10 peores casos de cada propiedad, con una explicación breve, están en COLAS_ERROR.md (colas_error.py).

| Propiedad | Familia | Moléculas | Mediana (%) | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|---|
| Presión de vapor | HC alifaticos | 14 | 1,8 / 1,2 | 6,0 / 15,0 | 18,9 / 30,5 | 14 / 21 | 7 / 14 |
| Presión de vapor | halogenados | 58 | 3,5 / 5,7 | 18,5 / 23,4 | 527,0 / 51,3 | 38 / 53 | 21 / 36 |
| Presión de vapor | HC aromaticos | 12 | 2,2 / 4,2 | 15,6 / 9,0 | 31,8 / 67,3 | 42 / 33 | 33 / 8 |
| Presión de vapor | nitrogenados | 91 | 10,4 / 8,0 | 87,8 / 39,5 | 1942,5 / 512,0 | 69 / 67 | 51 / 41 |
| Presión de vapor | esteres | 72 | 7,7 / 7,6 | 38,4 / 55,7 | 1135,5 / 303,6 | 61 / 56 | 42 / 44 |
| Presión de vapor | alcoholes | 70 | 8,9 / 5,0 | 58,3 / 19,5 | 88,3 / 71,7 | 80 / 50 | 47 / 26 |
| Presión de vapor | cetonas aldehidos | 29 | 2,5 / 1,5 | 36,3 / 35,4 | 330,5 / 40,3 | 31 / 38 | 24 / 17 |
| Presión de vapor | eteres | 24 | 2,6 / 2,0 | 13,1 / 12,0 | 22,9 / 31,7 | 25 / 17 | 17 / 12 |
| Presión de vapor | terpenos | 17 | 9,3 / 8,8 | 22,8 / 26,1 | 34,7 / 40,1 | 59 / 71 | 47 / 47 |
| Presión de vapor | todas | 370 | 6,2 / 5,2 | 41,2 / 32,0 | 1942,5 / 512,0 | 56 / 51 | 37 / 32 |
| Densidad | HC alifaticos | 54 | 1,6 / 2,2 | 3,1 / 3,9 | 6,5 / 11,0 | 2 / 2 | 0 / 2 |
| Densidad | halogenados | 111 | 4,1 / 2,9 | 11,1 / 8,6 | 22,1 / 955,3 | 41 / 26 | 12 / 6 |
| Densidad | HC aromaticos | 27 | 1,3 / 2,0 | 3,6 / 7,0 | 5,1 / 13,2 | 4 / 22 | 0 / 4 |
| Densidad | nitrogenados | 121 | 4,4 / 3,9 | 14,6 / 10,4 | 20,3 / 19,9 | 45 / 42 | 24 / 13 |
| Densidad | esteres | 112 | 2,2 / 1,9 | 5,8 / 5,9 | 8,5 / 13,2 | 14 / 13 | 0 / 4 |
| Densidad | alcoholes | 85 | 2,6 / 2,0 | 6,8 / 6,9 | 16,2 / 50,8 | 19 / 19 | 5 / 4 |
| Densidad | cetonas aldehidos | 44 | 2,0 / 2,3 | 4,9 / 8,4 | 11,1 / 17,5 | 11 / 20 | 2 / 7 |
| Densidad | eteres | 41 | 1,6 / 1,5 | 4,5 / 6,3 | 7,3 / 8,7 | 10 / 22 | 0 / 0 |
| Densidad | terpenos | 17 | 1,7 / 2,1 | 4,9 / 7,9 | 6,4 / 9,9 | 12 / 18 | 0 / 0 |
| Densidad | todas | 595 | 2,6 / 2,5 | 9,0 / 7,8 | 22,1 / 955,3 | 24 / 23 | 8 / 6 |
| Cp | HC alifaticos | 6 | 4,0 / 2,9 | 6,4 / 8,3 | 7,3 / 11,3 | 33 / 33 | 0 / 17 |
| Cp | halogenados | 58 | 6,5 / 4,4 | 10,5 / 9,3 | 32,2 / 26,6 | 64 / 45 | 12 / 7 |
| Cp | HC aromaticos | 12 | 2,9 / 3,1 | 5,8 / 7,4 | 13,2 / 12,0 | 25 / 25 | 8 / 8 |
| Cp | nitrogenados | 52 | 5,5 / 11,0 | 13,8 / 25,4 | 49,7 / 50,2 | 56 / 75 | 21 / 56 |
| Cp | esteres | 28 | 4,4 / 2,6 | 9,0 / 8,5 | 16,1 / 26,0 | 36 / 25 | 7 / 7 |
| Cp | alcoholes | 85 | 6,9 / 7,5 | 22,2 / 21,2 | 232,2 / 40,7 | 67 / 61 | 36 / 29 |
| Cp | cetonas aldehidos | 5 | 2,3 / 4,8 | 10,3 / 25,1 | 14,0 / 26,0 | 20 / 40 | 20 / 40 |
| Cp | eteres | 14 | 4,5 / 3,6 | 10,0 / 8,0 | 11,7 / 9,5 | 43 / 29 | 14 / 0 |
| Cp | terpenos | 11 | 6,9 / 3,7 | 11,7 / 7,2 | 12,7 / 11,6 | 73 / 27 | 18 / 9 |
| Cp | todas | 260 | 5,5 / 5,3 | 14,5 / 17,3 | 232,2 / 50,2 | 56 / 52 | 21 / 25 |
| Velocidad del sonido | HC alifaticos | 35 | 6,4 / 17,8 | 11,8 / 21,7 | 22,3 / 25,1 | 71 / 100 | 34 / 100 |
| Velocidad del sonido | halogenados | 54 | 3,9 / 12,3 | 9,0 / 14,9 | 13,3 / 236,6 | 37 / 100 | 6 / 85 |
| Velocidad del sonido | HC aromaticos | 14 | 3,0 / 15,3 | 5,6 / 23,3 | 5,8 / 24,4 | 21 / 100 | 0 / 100 |
| Velocidad del sonido | nitrogenados | 63 | 5,2 / 10,8 | 11,9 / 19,5 | 25,2 / 55,8 | 51 / 81 | 19 / 52 |
| Velocidad del sonido | esteres | 51 | 6,5 / 13,4 | 11,5 / 20,8 | 41,1 / 35,9 | 73 / 92 | 22 / 69 |
| Velocidad del sonido | alcoholes | 63 | 4,6 / 8,5 | 13,3 / 16,6 | 30,2 / 20,3 | 46 / 71 | 16 / 41 |
| Velocidad del sonido | cetonas aldehidos | 16 | 4,8 / 8,5 | 8,3 / 13,6 | 11,2 / 16,5 | 50 / 75 | 6 / 44 |
| Velocidad del sonido | eteres | 20 | 6,3 / 12,9 | 17,0 / 21,2 | 22,9 / 23,8 | 55 / 100 | 25 / 90 |
| Velocidad del sonido | terpenos | 4 | 6,9 / 17,7 | 9,9 / 20,8 | 11,1 / 21,8 | 75 / 100 | 25 / 100 |
| Velocidad del sonido | todas | 316 | 5,4 / 12,4 | 11,8 / 20,2 | 41,1 / 236,6 | 52 / 88 | 17 / 68 |


## Lectura

Con las 8 familias comparadas frente a SPT‑PC‑SAFT + Tb, y con la raíz corregida, que es la que se usa de aquí en adelante, el resultado es el siguiente.

- Velocidad del sonido. Gana en 7 de 8 familias y empata en cetonas y aldehídos (4,8 % frente a 8,5 %, 16 moléculas, las 3 semillas mejor, p de Holm 0,40). Con la regla original gana en 5 y empata en alcoholes, cetonas y éteres. El modelo está entre 3 y 13 puntos por debajo de SPT y la diferencia tiene el mismo signo en las 3 semillas de cada familia. Es la ventaja más sólida del modelo.
- Presión de vapor. Empata en 7 familias y pierde en alcoholes (8,9 % frente a 5,0 %, las 3 semillas peor). En nitrogenados (10,4 % frente a 8,0 %), cetonas (2,5 % frente a 1,5 %) y éteres (2,6 % frente a 2,0 %) el modelo también queda detrás de SPT, pero sin significancia. La pérdida clara aparece en la familia con puentes de hidrógeno más fuertes, igual que en la etapa 6 antigua.
- Densidad. Con la raíz corregida empata en las 8 familias. Con la regla original pierde en halogenados y en ésteres. En halogenados el modelo queda detrás de SPT en las 3 semillas (4,1 % frente a 2,9 %, de 1,2 a 2,1 puntos) aunque no sea significativo, así que conviene leerlo como una desventaja.
- Cp. Gana en nitrogenados (5,5 % frente a 11,0 %), empata en 5 familias y en HC alifáticos (6 moléculas) y cetonas y aldehídos (5) solo se puede describir. En halogenados, ésteres y éteres el modelo está detrás de SPT en las 3 semillas, sin significancia.

Frente a la etapa 6 antigua, que se corrió sin la exclusión completa de estereoisómeros, las conclusiones generales no cambian. La velocidad del sonido gana casi siempre, y la presión de vapor y la densidad son las propiedades débiles en familias polares. Con la exclusión completa y 3 semillas, varias pérdidas antiguas pasan a empate (densidad de HC alifáticos y nitrogenados, presión de vapor de nitrogenados). La etapa antigua usaba otro conjunto de moléculas, así que esa comparación es orientativa.

Límites. Algunas propiedades tienen pocas moléculas (Cp de HC alifáticos 6, de cetonas 5, presión de vapor de HC aromáticos 12). Con menos de 10 moléculas solo se describe. La regla de raíz cambia la lectura de densidad en 2 familias y la de velocidad del sonido en 2, y por eso se informan las dos. La cola de errores (abajo y en COLAS_ERROR.md) muestra que la mediana esconde errores grandes de presión de vapor en compuestos muy polares, como amidas y lactonas.
