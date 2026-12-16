# Prueba final de terpenos escondidos (Fase 4)

Armado con armar_fase45.py el 05/12/2026. Las tablas salen de analisis_modos.py y cola_fase4.py, sin cifras copiadas a mano.

## Qué se probó

Ningún terpeno (54 compuestos de families.csv, con sus estereoisómeros) estuvo en el entrenamiento. Se compara nuestro modelo con SPT‑PC‑SAFT cuando los dos reciben el mismo dato del compuesto, en tres modos. En +Tb el dato es el punto de ebullición de Yaws. En +1 densidad es la medición de densidad líquida más cercana a 298,15 K. En +1 presión de vapor es la medición de presión de vapor más cercana a 298,15 K. El punto usado para calibrar no se evalúa.

Todo sigue PREREGISTRO.md (hash SHA‑256 5b77b10f796cccac4c94afb1038aa1ddb0476734bf1923cda85a4e67ace405cf, comprobado contra BITACORA V17 antes de analizar). El resultado principal usa semillas nuevas (3, 4 y 5, folds 12, 13 y 14), cuyos modelos nadie había visto. El modelo es el ensamble de las 3 semillas (promedio de predicciones por medición). La evaluación usa la raíz líquida corregida. El error es la mediana por compuesto, luego por molécula (14 caracteres del InChIKey) y luego entre moléculas.

La regla de lectura es la preregistrada. Gana o pierde solo si p de Holm < 0,05 y la diferencia entre cada semilla y SPT tiene el mismo signo en las 3 semillas. Con menos de 10 moléculas es solo descriptivo.

## Verificación de fuga

verificar_fuga.py se corrió antes de analizar (verificar_fuga_f4_salida.txt). Después de la exclusión por esqueleto quedan 0 compuestos con esqueleto de terpeno en densidad, Cp y velocidad del sonido, 0 en presión de vapor, 0 en los puntos de ebullición de Yaws y 0 en el pool de constantes críticas de la GNN, que queda con 6137 compuestos. Ningún fluido de CoolProp es terpeno. Los registros de las semillas 3, 4 y 5 dicen pool GNN 6137 y Yaws 11 495, como fija el preregistro.

## Resultado principal (semillas 3, 4 y 5)

| Modo | Propiedad | Moléculas | Nuestro modelo, ensamble (%) | SPT con el mismo dato (%) | Gana nuestra (%) | Diferencia mediana (pp) [IC 95 %] | p Holm | Biserial | Diferencia por semilla (pp) | Lectura |
|---|---|---|---|---|---|---|---|---|---|---|
| +Tb | Presión de vapor | 17 | 11,42 | 8,76 | 41 | +0,64 [-4,20; +7,89] | 1 | +0,16 | -0,53;+12,16;+2,38 | empate |
| +Tb | Densidad | 17 | 0,95 | 2,06 | 65 | -0,44 [-3,18; +0,15] | 0,398 | -0,53 | -0,93;-0,05;-0,72 | empate |
| +Tb | Cp | 11 | 4,64 | 3,66 | 36 | +0,55 [-0,16; +4,38] | 1 | +0,48 | +0,70;+2,46;+0,93 | empate |
| +Tb | Velocidad del sonido | 4 | 6,39 | 17,66 | 100 | -13,18  |  |  | -10,88;-11,05;-11,65 | solo descriptivo (n<10) |
| +1 densidad | Presión de vapor | 10 | 18,39 | 9,41 | 30 | +1,26 [-2,88; +44,55] | 1 | +0,38 | +19,80;+10,53;+17,25 | empate |
| +1 densidad | Densidad | 11 | 0,19 | 0,44 | 55 | -0,03 [-0,36; +0,06] | 1 | -0,30 | -0,19;-0,24;-0,28 | empate |
| +1 densidad | Cp | 5 | 4,79 | 3,54 | 40 | +0,61  |  |  | +0,29;+1,34;+1,98 | solo descriptivo (n<10) |
| +1 densidad | Velocidad del sonido | 4 | 6,89 | 18,64 | 100 | -12,31  |  |  | -11,77;-11,48;-13,17 | solo descriptivo (n<10) |
| +1 presión de vapor | Presión de vapor | 26 | 3,43 | 2,46 | 42 | +0,70 [-0,76; +2,86] | 1 | +0,30 | +0,06;+3,79;+1,04 | empate |
| +1 presión de vapor | Densidad | 10 | 1,08 | 1,79 | 60 | -0,38 [-1,86; +0,78] | 1 | -0,35 | -0,47;+0,22;-0,61 | empate |
| +1 presión de vapor | Cp | 8 | 4,21 | 3,41 | 38 | +0,18  |  |  | +0,71;+0,06;+0,56 | solo descriptivo (n<10) |
| +1 presión de vapor | Velocidad del sonido | 3 | 8,97 | 16,88 | 100 | -8,28  |  |  | -6,34;-8,90;-8,43 | solo descriptivo (n<10) |

La columna "Gana nuestra" es el porcentaje de moléculas en que el error del ensamble es menor que el de SPT. Una diferencia negativa favorece a nuestro modelo. La última cifra por semilla va en el orden 3, 4 y 5.

## Resultado secundario (6 semillas, 0 a 5, descriptivo)

Las semillas 0, 1 y 2 ya se habían visto en el modo +Tb, por eso este conjunto no cambia la lectura principal.

| Modo | Propiedad | Moléculas | Nuestro modelo, ensamble (%) | SPT con el mismo dato (%) | Gana nuestra (%) | Diferencia mediana (pp) [IC 95 %] | p Holm | Biserial | Diferencia por semilla (pp) | Lectura |
|---|---|---|---|---|---|---|---|---|---|---|
| +Tb | Presión de vapor | 17 | 6,00 | 8,76 | 47 | +0,34 [-4,45; +6,44] | 1 | +0,03 | +0,54;-2,31;-3,37;-0,53;+12,16;+2,38 | empate |
| +Tb | Densidad | 17 | 1,31 | 2,06 | 53 | -0,06 [-2,62; +0,13] | 0,824 | -0,35 | +0,34;-0,41;-0,22;-0,93;-0,05;-0,72 | empate |
| +Tb | Cp | 11 | 5,72 | 3,66 | 27 | +1,09 [-0,58; +5,14] | 0,557 | +0,61 | +4,16;+3,39;+2,08;+0,70;+2,46;+0,93 | empate |
| +Tb | Velocidad del sonido | 4 | 6,63 | 17,66 | 100 | -13,15  |  |  | -12,08;-6,95;-13,14;-10,88;-11,05;-11,65 | solo descriptivo (n<10) |
| +1 densidad | Presión de vapor | 10 | 24,58 | 9,41 | 20 | +7,92 [+0,04; +40,11] | 0,557 | +0,60 | +10,69;+24,94;+12,96;+19,80;+10,53;+17,25 | empate |
| +1 densidad | Densidad | 11 | 0,20 | 0,44 | 64 | -0,02 [-0,32; +0,04] | 0,824 | -0,45 | -0,10;-0,21;-0,15;-0,19;-0,24;-0,28 | empate |
| +1 densidad | Cp | 5 | 5,62 | 3,54 | 40 | +0,83  |  |  | +2,59;+2,94;+2,00;+0,29;+1,34;+1,98 | solo descriptivo (n<10) |
| +1 densidad | Velocidad del sonido | 4 | 6,88 | 18,64 | 100 | -12,18  |  |  | -13,04;-7,97;-15,02;-11,77;-11,48;-13,17 | solo descriptivo (n<10) |
| +1 presión de vapor | Presión de vapor | 26 | 4,17 | 2,46 | 38 | +0,89 [-0,26; +2,69] | 0,557 | +0,40 | +0,68;+0,52;+1,52;+0,06;+3,79;+1,04 | empate |
| +1 presión de vapor | Densidad | 10 | 1,13 | 1,79 | 50 | -0,04 [-1,65; +1,19] | 1 | -0,09 | +0,05;-0,76;+0,20;-0,47;+0,22;-0,61 | empate |
| +1 presión de vapor | Cp | 8 | 4,38 | 3,41 | 50 | +0,12  |  |  | +2,46;+0,17;+0,70;+0,71;+0,06;+0,56 | solo descriptivo (n<10) |
| +1 presión de vapor | Velocidad del sonido | 3 | 8,52 | 16,88 | 100 | -10,90  |  |  | -10,67;-6,27;-8,39;-6,34;-8,90;-8,43 | solo descriptivo (n<10) |

## Cola de errores, conjunto principal (modelo / SPT)

| Modo y propiedad | Moléculas | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| +Tb, Presión de vapor | 17 | 11,4 / 8,8 | 28,4 / 26,1 | 83,4 / 40,1 | 59 / 71 | 59 / 47 |
| +Tb, Densidad | 17 | 1,0 / 2,1 | 2,0 / 7,9 | 4,6 / 9,9 | 0 / 18 | 0 / 0 |
| +Tb, Cp | 11 | 4,6 / 3,7 | 12,3 / 7,2 | 12,8 / 11,6 | 45 / 27 | 18 / 9 |
| +Tb, Velocidad del sonido | 4 | 6,4 / 17,7 | 12,1 / 20,8 | 14,1 / 21,8 | 75 / 100 | 25 / 100 |
| +1 densidad, Presión de vapor | 10 | 18,4 / 9,4 | 74,3 / 26,6 | 108,4 / 59,7 | 80 / 80 | 70 / 50 |
| +1 densidad, Densidad | 11 | 0,2 / 0,4 | 0,4 / 0,8 | 0,8 / 0,9 | 0 / 0 | 0 / 0 |
| +1 densidad, Cp | 5 | 4,8 / 3,5 | 8,3 / 8,4 | 10,7 / 11,4 | 20 / 20 | 20 / 20 |
| +1 densidad, Velocidad del sonido | 4 | 6,9 / 18,6 | 10,1 / 21,4 | 11,2 / 22,2 | 100 / 100 | 25 / 100 |
| +1 presión de vapor, Presión de vapor | 26 | 3,4 / 2,5 | 50,3 / 7,5 | 185,0 / 20,1 | 42 / 19 | 23 / 4 |
| +1 presión de vapor, Densidad | 10 | 1,1 / 1,8 | 2,5 / 4,8 | 5,3 / 9,0 | 10 / 10 | 0 / 0 |
| +1 presión de vapor, Cp | 8 | 4,2 / 3,4 | 7,2 / 7,7 | 9,7 / 11,5 | 25 / 25 | 0 / 12 |
| +1 presión de vapor, Velocidad del sonido | 3 | 9,0 / 16,9 | 12,6 / 21,4 | 13,5 / 22,5 | 100 / 100 | 33 / 100 |

### Cola de errores, 6 semillas (modelo / SPT)

| Modo y propiedad | Moléculas | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| +Tb, Presión de vapor | 17 | 6,0 / 8,8 | 24,0 / 26,1 | 59,1 / 40,1 | 53 / 71 | 41 / 47 |
| +Tb, Densidad | 17 | 1,3 / 2,1 | 3,4 / 7,9 | 5,5 / 9,9 | 6 / 18 | 0 / 0 |
| +Tb, Cp | 11 | 5,7 / 3,7 | 12,0 / 7,2 | 12,8 / 11,6 | 73 / 27 | 18 / 9 |
| +Tb, Velocidad del sonido | 4 | 6,6 / 17,7 | 11,0 / 20,8 | 12,6 / 21,8 | 75 / 100 | 25 / 100 |
| +1 densidad, Presión de vapor | 10 | 24,6 / 9,4 | 52,1 / 26,6 | 89,0 / 59,7 | 90 / 80 | 90 / 50 |
| +1 densidad, Densidad | 11 | 0,2 / 0,4 | 0,4 / 0,8 | 0,8 / 0,9 | 0 / 0 | 0 / 0 |
| +1 densidad, Cp | 5 | 5,6 / 3,5 | 8,0 / 8,4 | 9,6 / 11,4 | 60 / 20 | 0 / 20 |
| +1 densidad, Velocidad del sonido | 4 | 6,9 / 18,6 | 7,2 / 21,4 | 7,3 / 22,2 | 100 / 100 | 0 / 100 |
| +1 presión de vapor, Presión de vapor | 26 | 4,2 / 2,5 | 24,1 / 7,5 | 153,3 / 20,1 | 42 / 19 | 27 / 4 |
| +1 presión de vapor, Densidad | 10 | 1,1 / 1,8 | 3,5 / 4,8 | 5,7 / 9,0 | 10 / 10 | 0 / 0 |
| +1 presión de vapor, Cp | 8 | 4,4 / 3,4 | 7,4 / 7,7 | 8,5 / 11,5 | 50 / 25 | 0 / 12 |
| +1 presión de vapor, Velocidad del sonido | 3 | 8,5 / 16,9 | 11,9 / 21,4 | 12,7 / 22,5 | 100 / 100 | 33 / 100 |

## Los 10 peores casos del conjunto principal

Para cada modo y propiedad, los peores del modelo y los peores de SPT, con la explicación que genera cola_fase4.py (dirección del error, rango de temperatura reducida, número de mediciones y si el otro método también falla).

#### +Tb, Presión de vapor

Peores del modelo.

| # | Molécula | Familia | Error modelo (%) | Error SPT (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | (E)-1-(4-methoxyphenyl)propene | terpenos | 83,4 | 26,8 | sobreestima; Tr 0,47 a 0,48 (lejos de Tb); 4 mediciones; SPT también falla (26,8 %), posible dato dudoso o compuesto difícil |
| 2 | 3,7-dimethyl-2,6-octadienal (cis+trans) | terpenos | 32,1 | 4,6 | sobreestima; Tr 0,55 a 0,70; 9 mediciones; SPT da 4,6 % |
| 3 | 2-methyl-6-methylene-2,7-octadiene | terpenos | 25,8 | 18,3 | sobreestima; Tr 0,49 a 0,73; 12 mediciones; SPT también falla (18,3 %), posible dato dudoso o compuesto difícil |
| 4 | 3,7-dimethyl-1,6-octadien-3-ol | terpenos | 20,7 | 12,8 | subestima; Tr 0,45 a 0,67; 12 mediciones; SPT también falla (12,8 %), posible dato dudoso o compuesto difícil |
| 5 | 1-allyl-4-methoxybenzene | terpenos | 20,3 | 13,8 | sobreestima; Tr 0,46 a 0,47 (lejos de Tb); 3 mediciones; SPT también falla (13,8 %), posible dato dudoso o compuesto difícil |
| 6 | 3,7-dimethyl-1,6-octadiene | terpenos | 20,0 | 8,5 | sobreestima; Tr 0,49 a 0,61; 12 mediciones; SPT da 8,5 % |
| 7 | (R)-1-methyl-4-(1-methylethenyl)cyclohexene | terpenos | 16,9 | 8,8 | sobreestima; Tr 0,43 a 0,68; 36 mediciones; SPT da 8,8 % |
| 8 | 2-hydroxy-5-allylanisole | terpenos | 13,8 | 22,7 | sobreestima; Tr 0,44 a 0,44 (lejos de Tb); 1 mediciones (muy pocas); SPT también falla (22,7 %), posible dato dudoso o compuesto difícil |
| 9 | (Z)-caryophyllene | terpenos | 11,4 | 40,1 | subestima; Tr 0,42 a 0,56; 12 mediciones; SPT también falla (40,1 %), posible dato dudoso o compuesto difícil |
| 10 | (S)-3,7-dimethyl-6-octen-1-ol | terpenos | 10,7 | 8,3 | sobreestima; Tr 0,51 a 0,55; 12 mediciones; SPT da 8,3 % |

Peores de SPT con el mismo criterio.

| # | Molécula | Familia | Error SPT (%) | Error modelo (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | (Z)-caryophyllene | terpenos | 40,1 | 11,4 | subestima; Tr 0,42 a 0,56; 12 mediciones; el modelo también falla (11,4 %), posible dato dudoso o compuesto difícil |
| 2 | (E)-1-(4-methoxyphenyl)propene | terpenos | 26,8 | 83,4 | sobreestima; Tr 0,47 a 0,48 (lejos de Tb); 4 mediciones; el modelo también falla (83,4 %), posible dato dudoso o compuesto difícil |
| 3 | (1S,5S)-6,6-dimethyl-2-methylenebicyclo[3.1.1]heptane | terpenos | 25,7 | 3,5 | subestima; Tr 0,42 a 0,48 (lejos de Tb); 12 mediciones; el modelo da 3,5 % |
| 4 | 2-hydroxy-5-allylanisole | terpenos | 22,7 | 13,8 | subestima; Tr 0,44 a 0,44 (lejos de Tb); 1 mediciones (muy pocas); el modelo también falla (13,8 %), posible dato dudoso o compuesto difícil |
| 5 | 2-methyl-6-methylene-2,7-octadiene | terpenos | 18,3 | 25,8 | sobreestima; Tr 0,49 a 0,73; 12 mediciones; el modelo también falla (25,8 %), posible dato dudoso o compuesto difícil |
| 6 | 1-allyl-4-methoxybenzene | terpenos | 13,8 | 20,3 | sobreestima; Tr 0,46 a 0,47 (lejos de Tb); 3 mediciones; el modelo también falla (20,3 %), posible dato dudoso o compuesto difícil |
| 7 | 3,7-dimethyl-1,6-octadien-3-ol | terpenos | 12,8 | 20,7 | sobreestima; Tr 0,45 a 0,67; 12 mediciones; el modelo también falla (20,7 %), posible dato dudoso o compuesto difícil |
| 8 | (S)-2-pinene | terpenos | 11,6 | 2,4 | subestima; Tr 0,42 a 0,68; 24 mediciones; el modelo da 2,4 % |
| 9 | (R)-1-methyl-4-(1-methylethenyl)cyclohexene | terpenos | 8,8 | 16,9 | subestima; Tr 0,43 a 0,68; 36 mediciones; el modelo también falla (16,9 %), posible dato dudoso o compuesto difícil |
| 10 | 3,7-dimethyl-1,6-octadiene | terpenos | 8,5 | 20,0 | sobreestima; Tr 0,49 a 0,61; 12 mediciones; el modelo también falla (20,0 %), posible dato dudoso o compuesto difícil |

#### +Tb, Densidad

Peores del modelo.

| # | Molécula | Familia | Error modelo (%) | Error SPT (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 3,7-dimethyl-1,6-octadien-3-ol | terpenos | 4,6 | 4,2 | sobreestima; Tr 0,41 a 0,49 (lejos de Tb); 25 mediciones; SPT da 4,2 % |
| 2 | 3,7-dimethyl-1,6-octadiene | terpenos | 2,2 | 1,4 | sobreestima; Tr 0,46 a 0,46 (lejos de Tb); 1 mediciones (muy pocas); SPT da 1,4 % |
| 3 | 3,7-dimethyl-6-octen-1-ol | terpenos | 1,9 | 1,8 | sobreestima; Tr 0,45 a 0,45 (lejos de Tb); 1 mediciones (muy pocas); SPT da 1,8 % |
| 4 | 2-hydroxy-5-allylanisole | terpenos | 1,9 | 0,7 | sobreestima; Tr 0,37 a 0,61; 20 mediciones; SPT da 0,7 % |
| 5 | 1-methyl-4-(1-methylethyl)-1,4-cyclohexadiene | terpenos | 1,8 | 1,7 | subestima; Tr 0,45 a 0,45 (lejos de Tb); 2 mediciones (muy pocas); SPT da 1,7 % |
| 6 | linalool acetate | terpenos | 1,8 | 7,3 | sobreestima; Tr 0,41 a 0,41 (lejos de Tb); 3 mediciones; SPT da 7,3 % |
| 7 | (1S,5S)-6,6-dimethyl-2-methylenebicyclo[3.1.1]heptane | terpenos | 1,2 | 0,7 | subestima; Tr 0,44 a 0,56; 50 mediciones; SPT da 0,7 % |
| 8 | 3,7-dimethyl-2,6-octadienal (cis+trans) | terpenos | 1,0 | 2,1 | sobreestima; Tr 0,42 a 0,52; 11 mediciones; SPT da 2,1 % |
| 9 | l-carvone | terpenos | 1,0 | 9,9 | sobreestima; Tr 0,40 a 0,40 (lejos de Tb); 1 mediciones (muy pocas); SPT da 9,9 % |
| 10 | 3,7,7-trimethylbicyclo[4.1.0]hept-3-ene | terpenos | 0,9 | 1,3 | subestima; Tr 0,45 a 0,45 (lejos de Tb); 1 mediciones (muy pocas); SPT da 1,3 % |

Peores de SPT con el mismo criterio.

| # | Molécula | Familia | Error SPT (%) | Error modelo (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | l-carvone | terpenos | 9,9 | 1,0 | sobreestima; Tr 0,40 a 0,40 (lejos de Tb); 1 mediciones (muy pocas); el modelo da 1,0 % |
| 2 | 1,3,3-trimethyl-2-oxabicyclo[2.2.2]octane | terpenos | 8,8 | 0,9 | subestima; Tr 0,41 a 0,47 (lejos de Tb); 25 mediciones; el modelo da 0,9 % |
| 3 | linalool acetate | terpenos | 7,3 | 1,8 | sobreestima; Tr 0,41 a 0,41 (lejos de Tb); 3 mediciones; el modelo da 1,8 % |
| 4 | methyleugenol | terpenos | 4,4 | 0,2 | subestima; Tr 0,41 a 0,41 (lejos de Tb); 1 mediciones (muy pocas); el modelo da 0,2 % |
| 5 | 3,7-dimethyl-1,6-octadien-3-ol | terpenos | 4,2 | 4,6 | sobreestima; Tr 0,41 a 0,49 (lejos de Tb); 25 mediciones; el modelo da 4,6 % |
| 6 | .alpha.,.alpha.,4-trimethyl-3-cyclohexene-1-methanol | terpenos | 4,0 | 0,9 | sobreestima; Tr 0,44 a 0,44 (lejos de Tb); 1 mediciones (muy pocas); el modelo da 0,9 % |
| 7 | (S)-2-pinene | terpenos | 2,8 | 0,2 | sobreestima; Tr 0,44 a 0,56; 40 mediciones; el modelo da 0,2 % |
| 8 | (R)-1-methyl-4-(1-methylethenyl)cyclohexene | terpenos | 2,2 | 0,3 | subestima; Tr 0,43 a 0,57; 28 mediciones; el modelo da 0,3 % |
| 9 | 3,7-dimethyl-2,6-octadienal (cis+trans) | terpenos | 2,1 | 1,0 | sobreestima; Tr 0,42 a 0,52; 11 mediciones; el modelo da 1,0 % |
| 10 | 3,7-dimethyl-6-octen-1-ol | terpenos | 1,8 | 1,9 | subestima; Tr 0,45 a 0,45 (lejos de Tb); 1 mediciones (muy pocas); el modelo da 1,9 % |

#### +Tb, Cp

Peores del modelo.

| # | Molécula | Familia | Error modelo (%) | Error SPT (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | DL-menthol | terpenos | 12,8 | 4,5 | subestima; Tr 0,48 a 0,56; 25 mediciones; SPT da 4,5 % |
| 2 | 3-methyl-6-isopropylphenol | terpenos | 12,3 | 7,2 | subestima; Tr 0,49 a 0,52; 5 mediciones; SPT da 7,2 % |
| 3 | 2-hydroxy-5-allylanisole | terpenos | 9,3 | 11,6 | subestima; Tr 0,34 a 0,46 (lejos de Tb); 19 mediciones; SPT también falla (11,6 %), posible dato dudoso o compuesto difícil |
| 4 | 2,2-dimethyl-3-methylenebicyclo[2.2.1]heptane | terpenos | 6,1 | 6,1 | sobreestima; Tr 0,51 a 0,56; 7 mediciones; SPT da 6,1 % |
| 5 | d-carvone | terpenos | 5,6 | 1,4 | subestima; Tr 0,36 a 0,48 (lejos de Tb); 19 mediciones; SPT da 1,4 % |
| 6 | (S)-1-methyl-4-(1-methylethenyl)cyclohexene | terpenos | 4,6 | 0,3 | subestima; Tr 0,39 a 0,47 (lejos de Tb); 11 mediciones; SPT da 0,3 % |
| 7 | (S)-2-pinene | terpenos | 4,5 | 3,2 | sobreestima; Tr 0,42 a 0,65; 25 mediciones; SPT da 3,2 % |
| 8 | (1S,5S)-6,6-dimethyl-2-methylenebicyclo[3.1.1]heptane | terpenos | 4,2 | 4,1 | sobreestima; Tr 0,42 a 0,65; 39 mediciones; SPT da 4,1 % |
| 9 | (S)-3,7-dimethyl-6-octen-1-ol | terpenos | 3,5 | 3,7 | subestima; Tr 0,40 a 0,54; 20 mediciones; SPT da 3,7 % |
| 10 | 1-(1-methylethyl)-4-methylbenzene | terpenos | 1,8 | 3,6 | sobreestima; Tr 0,46 a 0,50; 8 mediciones; SPT da 3,6 % |

Peores de SPT con el mismo criterio.

| # | Molécula | Familia | Error SPT (%) | Error modelo (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 2-hydroxy-5-allylanisole | terpenos | 11,6 | 9,3 | sobreestima; Tr 0,34 a 0,46 (lejos de Tb); 19 mediciones; el modelo da 9,3 % |
| 2 | 3-methyl-6-isopropylphenol | terpenos | 7,2 | 12,3 | sobreestima; Tr 0,49 a 0,52; 5 mediciones; el modelo también falla (12,3 %), posible dato dudoso o compuesto difícil |
| 3 | 2,2-dimethyl-3-methylenebicyclo[2.2.1]heptane | terpenos | 6,1 | 6,1 | sobreestima; Tr 0,51 a 0,56; 7 mediciones; el modelo da 6,1 % |
| 4 | DL-menthol | terpenos | 4,5 | 12,8 | subestima; Tr 0,48 a 0,56; 25 mediciones; el modelo también falla (12,8 %), posible dato dudoso o compuesto difícil |
| 5 | (1S,5S)-6,6-dimethyl-2-methylenebicyclo[3.1.1]heptane | terpenos | 4,1 | 4,2 | sobreestima; Tr 0,42 a 0,65; 39 mediciones; el modelo da 4,2 % |
| 6 | (S)-3,7-dimethyl-6-octen-1-ol | terpenos | 3,7 | 3,5 | sobreestima; Tr 0,40 a 0,54; 20 mediciones; el modelo da 3,5 % |
| 7 | 1-(1-methylethyl)-4-methylbenzene | terpenos | 3,6 | 1,8 | sobreestima; Tr 0,46 a 0,50; 8 mediciones; el modelo da 1,8 % |
| 8 | (S)-2-pinene | terpenos | 3,2 | 4,5 | sobreestima; Tr 0,42 a 0,65; 25 mediciones; el modelo da 4,5 % |
| 9 | d-carvone | terpenos | 1,4 | 5,6 | subestima; Tr 0,36 a 0,48 (lejos de Tb); 19 mediciones; el modelo da 5,6 % |
| 10 | 1,3,3-trimethyl-2-oxabicyclo[2.2.2]octane | terpenos | 0,6 | 1,2 | subestima; Tr 0,42 a 0,49 (lejos de Tb); 11 mediciones; el modelo da 1,2 % |

#### +Tb, Velocidad del sonido

Peores del modelo.

| # | Molécula | Familia | Error modelo (%) | Error SPT (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 2-hydroxy-5-allylanisole | terpenos | 14,1 | 15,9 | subestima; Tr 0,37 a 0,44 (lejos de Tb); 12 mediciones; SPT también falla (15,9 %), posible dato dudoso o compuesto difícil |
| 2 | 1,3,3-trimethyl-2-oxabicyclo[2.2.2]octane | terpenos | 7,5 | 21,8 | subestima; Tr 0,43 a 0,45 (lejos de Tb); 2 mediciones (muy pocas); SPT también falla (21,8 %), posible dato dudoso o compuesto difícil |
| 3 | .beta.-pinene | terpenos | 5,3 | 18,2 | subestima; Tr 0,44 a 0,50; 13 mediciones; SPT también falla (18,2 %), posible dato dudoso o compuesto difícil |
| 4 | 3,7-dimethyl-1,6-octadien-3-ol | terpenos | 3,7 | 17,1 | subestima; Tr 0,41 a 0,47 (lejos de Tb); 7 mediciones; SPT también falla (17,1 %), posible dato dudoso o compuesto difícil |

Peores de SPT con el mismo criterio.

| # | Molécula | Familia | Error SPT (%) | Error modelo (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 1,3,3-trimethyl-2-oxabicyclo[2.2.2]octane | terpenos | 21,8 | 7,5 | subestima; Tr 0,43 a 0,45 (lejos de Tb); 2 mediciones (muy pocas); el modelo da 7,5 % |
| 2 | .beta.-pinene | terpenos | 18,2 | 5,3 | subestima; Tr 0,44 a 0,50; 13 mediciones; el modelo da 5,3 % |
| 3 | 3,7-dimethyl-1,6-octadien-3-ol | terpenos | 17,1 | 3,7 | subestima; Tr 0,41 a 0,47 (lejos de Tb); 7 mediciones; el modelo da 3,7 % |
| 4 | 2-hydroxy-5-allylanisole | terpenos | 15,9 | 14,1 | subestima; Tr 0,37 a 0,44 (lejos de Tb); 12 mediciones; el modelo también falla (14,1 %), posible dato dudoso o compuesto difícil |

#### +1 densidad, Presión de vapor

Peores del modelo.

| # | Molécula | Familia | Error modelo (%) | Error SPT (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 3,7-dimethyl-2,6-octadienal (cis+trans) | terpenos | 108,4 | 4,2 | sobreestima; Tr 0,55 a 0,70; 9 mediciones; SPT da 4,2 % |
| 2 | 3,7-dimethyl-1,6-octadien-3-ol | terpenos | 70,5 | 7,9 | subestima; Tr 0,45 a 0,67; 12 mediciones; SPT da 7,9 % |
| 3 | (S)-2-pinene | terpenos | 37,7 | 10,9 | subestima; Tr 0,42 a 0,68; 24 mediciones; SPT también falla (10,9 %), posible dato dudoso o compuesto difícil |
| 4 | (R)-1-methyl-4-(1-methylethenyl)cyclohexene | terpenos | 32,9 | 6,4 | sobreestima; Tr 0,44 a 0,68; 24 mediciones; SPT da 6,4 % |
| 5 | 2-hydroxy-5-allylanisole | terpenos | 24,0 | 22,9 | subestima; Tr 0,44 a 0,44 (lejos de Tb); 1 mediciones (muy pocas); SPT también falla (22,9 %), posible dato dudoso o compuesto difícil |
| 6 | 3,7-dimethyl-1,6-octadiene | terpenos | 12,8 | 11,9 | subestima; Tr 0,49 a 0,61; 12 mediciones; SPT también falla (11,9 %), posible dato dudoso o compuesto difícil |
| 7 | 3,7,7-trimethylbicyclo[4.1.0]hept-3-ene | terpenos | 12,3 | 59,7 | sobreestima; Tr 0,54 a 0,67; 12 mediciones; SPT también falla (59,7 %), posible dato dudoso o compuesto difícil |
| 8 | 1,3,3-trimethyl-2-oxabicyclo[2.2.2]octane | terpenos | 7,5 | 14,2 | subestima; Tr 0,43 a 0,64; 12 mediciones; SPT también falla (14,2 %), posible dato dudoso o compuesto difícil |
| 9 | (1S,5S)-6,6-dimethyl-2-methylenebicyclo[3.1.1]heptane | terpenos | 4,5 | 6,1 | subestima; Tr 0,42 a 0,48 (lejos de Tb); 12 mediciones; SPT da 6,1 % |
| 10 | 1-(1-methylethyl)-4-methylbenzene | terpenos | 4,5 | 3,0 | subestima; Tr 0,69 a 0,69; 3 mediciones; SPT da 3,0 % |

Peores de SPT con el mismo criterio.

| # | Molécula | Familia | Error SPT (%) | Error modelo (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 3,7,7-trimethylbicyclo[4.1.0]hept-3-ene | terpenos | 59,7 | 12,3 | sobreestima; Tr 0,54 a 0,67; 12 mediciones; el modelo también falla (12,3 %), posible dato dudoso o compuesto difícil |
| 2 | 2-hydroxy-5-allylanisole | terpenos | 22,9 | 24,0 | sobreestima; Tr 0,44 a 0,44 (lejos de Tb); 1 mediciones (muy pocas); el modelo también falla (24,0 %), posible dato dudoso o compuesto difícil |
| 3 | 1,3,3-trimethyl-2-oxabicyclo[2.2.2]octane | terpenos | 14,2 | 7,5 | sobreestima; Tr 0,43 a 0,64; 12 mediciones; el modelo da 7,5 % |
| 4 | 3,7-dimethyl-1,6-octadiene | terpenos | 11,9 | 12,8 | subestima; Tr 0,49 a 0,61; 12 mediciones; el modelo también falla (12,8 %), posible dato dudoso o compuesto difícil |
| 5 | (S)-2-pinene | terpenos | 10,9 | 37,7 | subestima; Tr 0,42 a 0,68; 24 mediciones; el modelo también falla (37,7 %), posible dato dudoso o compuesto difícil |
| 6 | 3,7-dimethyl-1,6-octadien-3-ol | terpenos | 7,9 | 70,5 | subestima; Tr 0,45 a 0,67; 12 mediciones; el modelo también falla (70,5 %), posible dato dudoso o compuesto difícil |
| 7 | (R)-1-methyl-4-(1-methylethenyl)cyclohexene | terpenos | 6,4 | 32,9 | subestima; Tr 0,44 a 0,68; 24 mediciones; el modelo también falla (32,9 %), posible dato dudoso o compuesto difícil |
| 8 | (1S,5S)-6,6-dimethyl-2-methylenebicyclo[3.1.1]heptane | terpenos | 6,1 | 4,5 | sobreestima; Tr 0,42 a 0,48 (lejos de Tb); 12 mediciones; el modelo da 4,5 % |
| 9 | 3,7-dimethyl-2,6-octadienal (cis+trans) | terpenos | 4,2 | 108,4 | sobreestima; Tr 0,55 a 0,70; 9 mediciones; el modelo también falla (108,4 %), posible dato dudoso o compuesto difícil |
| 10 | 1-(1-methylethyl)-4-methylbenzene | terpenos | 3,0 | 4,5 | sobreestima; Tr 0,69 a 0,69; 3 mediciones; el modelo da 4,5 % |

#### +1 densidad, Densidad

Peores del modelo.

| # | Molécula | Familia | Error modelo (%) | Error SPT (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | (.+-.)-citronellal | terpenos | 0,8 | 0,7 | subestima; Tr 0,45 a 0,45 (lejos de Tb); 1 mediciones (muy pocas); SPT da 0,7 % |
| 2 | 2-hydroxy-5-allylanisole | terpenos | 0,4 | 0,2 | sobreestima; Tr 0,37 a 0,61; 19 mediciones; SPT da 0,2 % |
| 3 | linalool acetate | terpenos | 0,4 | 0,4 | sobreestima; Tr 0,41 a 0,41 (lejos de Tb); 2 mediciones (muy pocas); SPT da 0,4 % |
| 4 | 3,7-dimethyl-1,6-octadien-3-ol | terpenos | 0,2 | 0,5 | sobreestima; Tr 0,41 a 0,49 (lejos de Tb); 24 mediciones; SPT da 0,5 % |
| 5 | 1,3,3-trimethyl-2-oxabicyclo[2.2.2]octane | terpenos | 0,2 | 0,9 | sobreestima; Tr 0,41 a 0,47 (lejos de Tb); 24 mediciones; SPT da 0,9 % |
| 6 | (1S,5S)-6,6-dimethyl-2-methylenebicyclo[3.1.1]heptane | terpenos | 0,2 | 0,8 | sobreestima; Tr 0,44 a 0,56; 48 mediciones; SPT da 0,8 % |
| 7 | (R)-1-methyl-4-(1-methylethenyl)cyclohexene | terpenos | 0,2 | 0,2 | subestima; Tr 0,43 a 0,57; 26 mediciones; SPT da 0,2 % |
| 8 | 1-(1-methylethyl)-4-methylbenzene | terpenos | 0,1 | 0,1 | subestima; Tr 0,46 a 0,50; 12 mediciones; SPT da 0,1 % |
| 9 | (S)-2-pinene | terpenos | 0,1 | 0,5 | subestima; Tr 0,44 a 0,56; 37 mediciones; SPT da 0,5 % |
| 10 | 1-methyl-4-(1-methylethyl)-1,4-cyclohexadiene | terpenos | 0,1 | 0,0 | subestima; Tr 0,45 a 0,45 (lejos de Tb); 1 mediciones (muy pocas); SPT da 0,0 % |

Peores de SPT con el mismo criterio.

| # | Molécula | Familia | Error SPT (%) | Error modelo (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 1,3,3-trimethyl-2-oxabicyclo[2.2.2]octane | terpenos | 0,9 | 0,2 | sobreestima; Tr 0,41 a 0,47 (lejos de Tb); 24 mediciones; el modelo da 0,2 % |
| 2 | (1S,5S)-6,6-dimethyl-2-methylenebicyclo[3.1.1]heptane | terpenos | 0,8 | 0,2 | sobreestima; Tr 0,44 a 0,56; 48 mediciones; el modelo da 0,2 % |
| 3 | (.+-.)-citronellal | terpenos | 0,7 | 0,8 | subestima; Tr 0,45 a 0,45 (lejos de Tb); 1 mediciones (muy pocas); el modelo da 0,8 % |
| 4 | 3,7-dimethyl-1,6-octadien-3-ol | terpenos | 0,5 | 0,2 | sobreestima; Tr 0,41 a 0,49 (lejos de Tb); 24 mediciones; el modelo da 0,2 % |
| 5 | (S)-2-pinene | terpenos | 0,5 | 0,1 | sobreestima; Tr 0,44 a 0,56; 37 mediciones; el modelo da 0,1 % |
| 6 | linalool acetate | terpenos | 0,4 | 0,4 | sobreestima; Tr 0,41 a 0,41 (lejos de Tb); 2 mediciones (muy pocas); el modelo da 0,4 % |
| 7 | (R)-1-methyl-4-(1-methylethenyl)cyclohexene | terpenos | 0,2 | 0,2 | sobreestima; Tr 0,43 a 0,57; 26 mediciones; el modelo da 0,2 % |
| 8 | 2-hydroxy-5-allylanisole | terpenos | 0,2 | 0,4 | subestima; Tr 0,37 a 0,61; 19 mediciones; el modelo da 0,4 % |
| 9 | 1-(1-methylethyl)-4-methylbenzene | terpenos | 0,1 | 0,1 | subestima; Tr 0,46 a 0,50; 12 mediciones; el modelo da 0,1 % |
| 10 | 1-methyl-4-(1-methylethyl)-1,4-cyclohexadiene | terpenos | 0,0 | 0,1 | subestima; Tr 0,45 a 0,45 (lejos de Tb); 1 mediciones (muy pocas); el modelo da 0,1 % |

#### +1 densidad, Cp

Peores del modelo.

| # | Molécula | Familia | Error modelo (%) | Error SPT (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 2-hydroxy-5-allylanisole | terpenos | 10,7 | 11,4 | subestima; Tr 0,34 a 0,46 (lejos de Tb); 19 mediciones; SPT también falla (11,4 %), posible dato dudoso o compuesto difícil |
| 2 | (1S,5S)-6,6-dimethyl-2-methylenebicyclo[3.1.1]heptane | terpenos | 4,8 | 3,9 | sobreestima; Tr 0,42 a 0,65; 39 mediciones; SPT da 3,9 % |
| 3 | (S)-2-pinene | terpenos | 4,8 | 3,2 | sobreestima; Tr 0,42 a 0,65; 25 mediciones; SPT da 3,2 % |
| 4 | 1-(1-methylethyl)-4-methylbenzene | terpenos | 1,7 | 3,5 | sobreestima; Tr 0,46 a 0,50; 8 mediciones; SPT da 3,5 % |
| 5 | 1,3,3-trimethyl-2-oxabicyclo[2.2.2]octane | terpenos | 1,2 | 0,6 | subestima; Tr 0,42 a 0,49 (lejos de Tb); 11 mediciones; SPT da 0,6 % |

Peores de SPT con el mismo criterio.

| # | Molécula | Familia | Error SPT (%) | Error modelo (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 2-hydroxy-5-allylanisole | terpenos | 11,4 | 10,7 | sobreestima; Tr 0,34 a 0,46 (lejos de Tb); 19 mediciones; el modelo también falla (10,7 %), posible dato dudoso o compuesto difícil |
| 2 | (1S,5S)-6,6-dimethyl-2-methylenebicyclo[3.1.1]heptane | terpenos | 3,9 | 4,8 | sobreestima; Tr 0,42 a 0,65; 39 mediciones; el modelo da 4,8 % |
| 3 | 1-(1-methylethyl)-4-methylbenzene | terpenos | 3,5 | 1,7 | sobreestima; Tr 0,46 a 0,50; 8 mediciones; el modelo da 1,7 % |
| 4 | (S)-2-pinene | terpenos | 3,2 | 4,8 | sobreestima; Tr 0,42 a 0,65; 25 mediciones; el modelo da 4,8 % |
| 5 | 1,3,3-trimethyl-2-oxabicyclo[2.2.2]octane | terpenos | 0,6 | 1,2 | subestima; Tr 0,42 a 0,49 (lejos de Tb); 11 mediciones; el modelo da 1,2 % |

#### +1 densidad, Velocidad del sonido

Peores del modelo.

| # | Molécula | Familia | Error modelo (%) | Error SPT (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 2-hydroxy-5-allylanisole | terpenos | 11,2 | 17,6 | subestima; Tr 0,37 a 0,44 (lejos de Tb); 12 mediciones; SPT también falla (17,6 %), posible dato dudoso o compuesto difícil |
| 2 | 1,3,3-trimethyl-2-oxabicyclo[2.2.2]octane | terpenos | 7,7 | 22,2 | subestima; Tr 0,43 a 0,45 (lejos de Tb); 2 mediciones (muy pocas); SPT también falla (22,2 %), posible dato dudoso o compuesto difícil |
| 3 | .beta.-pinene | terpenos | 6,1 | 19,7 | subestima; Tr 0,44 a 0,50; 13 mediciones; SPT también falla (19,7 %), posible dato dudoso o compuesto difícil |
| 4 | 3,7-dimethyl-1,6-octadien-3-ol | terpenos | 5,3 | 16,3 | subestima; Tr 0,41 a 0,47 (lejos de Tb); 7 mediciones; SPT también falla (16,3 %), posible dato dudoso o compuesto difícil |

Peores de SPT con el mismo criterio.

| # | Molécula | Familia | Error SPT (%) | Error modelo (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 1,3,3-trimethyl-2-oxabicyclo[2.2.2]octane | terpenos | 22,2 | 7,7 | subestima; Tr 0,43 a 0,45 (lejos de Tb); 2 mediciones (muy pocas); el modelo da 7,7 % |
| 2 | .beta.-pinene | terpenos | 19,7 | 6,1 | subestima; Tr 0,44 a 0,50; 13 mediciones; el modelo da 6,1 % |
| 3 | 2-hydroxy-5-allylanisole | terpenos | 17,6 | 11,2 | subestima; Tr 0,37 a 0,44 (lejos de Tb); 12 mediciones; el modelo también falla (11,2 %), posible dato dudoso o compuesto difícil |
| 4 | 3,7-dimethyl-1,6-octadien-3-ol | terpenos | 16,3 | 5,3 | subestima; Tr 0,41 a 0,47 (lejos de Tb); 7 mediciones; el modelo da 5,3 % |

#### +1 presión de vapor, Presión de vapor

Peores del modelo.

| # | Molécula | Familia | Error modelo (%) | Error SPT (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | (E)-1-(4-methoxyphenyl)propene | terpenos | 185,0 | 3,2 | sobreestima; Tr 0,47 a 0,48 (lejos de Tb); 3 mediciones; SPT da 3,2 % |
| 2 | 2-methoxy-4-(1E)-1-propen-1-yl-phenol | terpenos | 66,5 | 1,5 | sobreestima; Tr 0,45 a 0,45 (lejos de Tb); 2 mediciones (muy pocas); SPT da 1,5 % |
| 3 | (R)-menthofuran | terpenos | 50,8 | 1,4 | sobreestima; 4 mediciones; SPT da 1,4 % |
| 4 | (E,E,E)-2,6,6,9-tetramethyl-1,4,8-cycloundecatriene | terpenos | 49,7 | 7,0 | sobreestima; 11 mediciones; SPT da 7,0 % |
| 5 | 3,7-dimethyl-2,6-octadienal (cis+trans) | terpenos | 35,3 | 7,8 | sobreestima; Tr 0,56 a 0,70; 8 mediciones; SPT da 7,8 % |
| 6 | 2,6-dimethyl-7-octen-2-ol | terpenos | 14,6 | 20,1 | subestima; Tr 0,52 a 0,61; 11 mediciones; SPT también falla (20,1 %), posible dato dudoso o compuesto difícil |
| 7 | rel-(1R,2R,4R)-1,7,7-trimethylbicyclo[2.2.1]heptan-2-yl acetate | terpenos | 9,2 | 4,3 | sobreestima; 11 mediciones; SPT da 4,3 % |
| 8 | 1,3,3-trimethyl-2-oxabicyclo[2.2.2]octane | terpenos | 8,0 | 7,3 | sobreestima; Tr 0,45 a 0,64; 11 mediciones; SPT da 7,3 % |
| 9 | 2,2-dimethyl-3-methylenebicyclo[2.2.1]heptane | terpenos | 6,9 | 1,5 | subestima; Tr 0,59 a 0,68; 11 mediciones; SPT da 1,5 % |
| 10 | (-)-exo-.alpha.-bergamotene | terpenos | 6,6 | 8,7 | subestima; 11 mediciones; SPT da 8,7 % |

Peores de SPT con el mismo criterio.

| # | Molécula | Familia | Error SPT (%) | Error modelo (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 2,6-dimethyl-7-octen-2-ol | terpenos | 20,1 | 14,6 | subestima; Tr 0,52 a 0,61; 11 mediciones; el modelo también falla (14,6 %), posible dato dudoso o compuesto difícil |
| 2 | (-)-exo-.alpha.-bergamotene | terpenos | 8,7 | 6,6 | subestima; 11 mediciones; el modelo da 6,6 % |
| 3 | 3,7-dimethyl-2,6-octadienal (cis+trans) | terpenos | 7,8 | 35,3 | subestima; Tr 0,56 a 0,70; 8 mediciones; el modelo también falla (35,3 %), posible dato dudoso o compuesto difícil |
| 4 | 1,3,3-trimethyl-2-oxabicyclo[2.2.2]octane | terpenos | 7,3 | 8,0 | sobreestima; Tr 0,45 a 0,64; 11 mediciones; el modelo da 8,0 % |
| 5 | (E,E,E)-2,6,6,9-tetramethyl-1,4,8-cycloundecatriene | terpenos | 7,0 | 49,7 | sobreestima; 11 mediciones; el modelo también falla (49,7 %), posible dato dudoso o compuesto difícil |
| 6 | (S)-2-pinene | terpenos | 5,0 | 2,2 | subestima; Tr 0,42 a 0,68; 22 mediciones; el modelo da 2,2 % |
| 7 | rel-(1R,2R,4R)-1,7,7-trimethylbicyclo[2.2.1]heptan-2-yl acetate | terpenos | 4,3 | 9,2 | sobreestima; 11 mediciones; el modelo da 9,2 % |
| 8 | (Z)-caryophyllene | terpenos | 4,3 | 1,6 | sobreestima; Tr 0,44 a 0,56; 11 mediciones; el modelo da 1,6 % |
| 9 | .beta.-sesquiphellandrene | terpenos | 4,3 | 2,1 | sobreestima; 11 mediciones; el modelo da 2,1 % |
| 10 | (E)-1-(4-methoxyphenyl)propene | terpenos | 3,2 | 185,0 | subestima; Tr 0,47 a 0,48 (lejos de Tb); 3 mediciones; el modelo también falla (185,0 %), posible dato dudoso o compuesto difícil |

#### +1 presión de vapor, Densidad

Peores del modelo.

| # | Molécula | Familia | Error modelo (%) | Error SPT (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 3,7-dimethyl-1,6-octadien-3-ol | terpenos | 5,3 | 4,4 | sobreestima; Tr 0,41 a 0,49 (lejos de Tb); 25 mediciones; SPT da 4,4 % |
| 2 | 3,7-dimethyl-1,6-octadiene | terpenos | 2,2 | 1,5 | sobreestima; Tr 0,46 a 0,46 (lejos de Tb); 1 mediciones (muy pocas); SPT da 1,5 % |
| 3 | 2-hydroxy-5-allylanisole | terpenos | 1,9 | 1,0 | sobreestima; Tr 0,37 a 0,61; 20 mediciones; SPT da 1,0 % |
| 4 | (1S,5S)-6,6-dimethyl-2-methylenebicyclo[3.1.1]heptane | terpenos | 1,3 | 0,6 | subestima; Tr 0,44 a 0,55; 25 mediciones; SPT da 0,6 % |
| 5 | 3,7-dimethyl-2,6-octadienal (cis+trans) | terpenos | 1,2 | 2,3 | sobreestima; Tr 0,42 a 0,52; 11 mediciones; SPT da 2,3 % |
| 6 | 3,7,7-trimethylbicyclo[4.1.0]hept-3-ene | terpenos | 1,0 | 1,2 | subestima; Tr 0,45 a 0,45 (lejos de Tb); 1 mediciones (muy pocas); SPT da 1,2 % |
| 7 | 1,3,3-trimethyl-2-oxabicyclo[2.2.2]octane | terpenos | 0,9 | 9,0 | sobreestima; Tr 0,41 a 0,47 (lejos de Tb); 25 mediciones; SPT da 9,0 % |
| 8 | (R)-1-methyl-4-(1-methylethenyl)cyclohexene | terpenos | 0,3 | 2,1 | subestima; Tr 0,43 a 0,57; 28 mediciones; SPT da 2,1 % |
| 9 | (S)-2-pinene | terpenos | 0,2 | 2,0 | subestima; Tr 0,44 a 0,56; 39 mediciones; SPT da 2,0 % |
| 10 | 1-(1-methylethyl)-4-methylbenzene | terpenos | 0,1 | 0,6 | sobreestima; Tr 0,46 a 0,50; 13 mediciones; SPT da 0,6 % |

Peores de SPT con el mismo criterio.

| # | Molécula | Familia | Error SPT (%) | Error modelo (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 1,3,3-trimethyl-2-oxabicyclo[2.2.2]octane | terpenos | 9,0 | 0,9 | subestima; Tr 0,41 a 0,47 (lejos de Tb); 25 mediciones; el modelo da 0,9 % |
| 2 | 3,7-dimethyl-1,6-octadien-3-ol | terpenos | 4,4 | 5,3 | sobreestima; Tr 0,41 a 0,49 (lejos de Tb); 25 mediciones; el modelo da 5,3 % |
| 3 | 3,7-dimethyl-2,6-octadienal (cis+trans) | terpenos | 2,3 | 1,2 | sobreestima; Tr 0,42 a 0,52; 11 mediciones; el modelo da 1,2 % |
| 4 | (R)-1-methyl-4-(1-methylethenyl)cyclohexene | terpenos | 2,1 | 0,3 | subestima; Tr 0,43 a 0,57; 28 mediciones; el modelo da 0,3 % |
| 5 | (S)-2-pinene | terpenos | 2,0 | 0,2 | sobreestima; Tr 0,44 a 0,56; 39 mediciones; el modelo da 0,2 % |
| 6 | 3,7-dimethyl-1,6-octadiene | terpenos | 1,5 | 2,2 | sobreestima; Tr 0,46 a 0,46 (lejos de Tb); 1 mediciones (muy pocas); el modelo da 2,2 % |
| 7 | 3,7,7-trimethylbicyclo[4.1.0]hept-3-ene | terpenos | 1,2 | 1,0 | subestima; Tr 0,45 a 0,45 (lejos de Tb); 1 mediciones (muy pocas); el modelo da 1,0 % |
| 8 | 2-hydroxy-5-allylanisole | terpenos | 1,0 | 1,9 | subestima; Tr 0,37 a 0,61; 20 mediciones; el modelo da 1,9 % |
| 9 | 1-(1-methylethyl)-4-methylbenzene | terpenos | 0,6 | 0,1 | subestima; Tr 0,46 a 0,50; 13 mediciones; el modelo da 0,1 % |
| 10 | (1S,5S)-6,6-dimethyl-2-methylenebicyclo[3.1.1]heptane | terpenos | 0,6 | 1,3 | subestima; Tr 0,44 a 0,55; 25 mediciones; el modelo da 1,3 % |

#### +1 presión de vapor, Cp

Peores del modelo.

| # | Molécula | Familia | Error modelo (%) | Error SPT (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 2-hydroxy-5-allylanisole | terpenos | 9,7 | 11,5 | subestima; Tr 0,34 a 0,46 (lejos de Tb); 19 mediciones; SPT también falla (11,5 %), posible dato dudoso o compuesto difícil |
| 2 | 2,2-dimethyl-3-methylenebicyclo[2.2.1]heptane | terpenos | 6,2 | 6,1 | sobreestima; Tr 0,51 a 0,56; 7 mediciones; SPT da 6,1 % |
| 3 | (S)-1-methyl-4-(1-methylethenyl)cyclohexene | terpenos | 4,5 | 0,4 | subestima; Tr 0,39 a 0,47 (lejos de Tb); 11 mediciones; SPT da 0,4 % |
| 4 | (S)-2-pinene | terpenos | 4,5 | 3,1 | sobreestima; Tr 0,42 a 0,65; 25 mediciones; SPT da 3,1 % |
| 5 | (S)-3,7-dimethyl-6-octen-1-ol | terpenos | 4,0 | 3,7 | subestima; Tr 0,40 a 0,54; 20 mediciones; SPT da 3,7 % |
| 6 | (1S,5S)-6,6-dimethyl-2-methylenebicyclo[3.1.1]heptane | terpenos | 2,1 | 3,2 | sobreestima; Tr 0,42 a 0,55; 17 mediciones; SPT da 3,2 % |
| 7 | 1-(1-methylethyl)-4-methylbenzene | terpenos | 1,8 | 3,6 | sobreestima; Tr 0,46 a 0,50; 8 mediciones; SPT da 3,6 % |
| 8 | 1,3,3-trimethyl-2-oxabicyclo[2.2.2]octane | terpenos | 0,9 | 0,6 | subestima; Tr 0,42 a 0,49 (lejos de Tb); 11 mediciones; SPT da 0,6 % |

Peores de SPT con el mismo criterio.

| # | Molécula | Familia | Error SPT (%) | Error modelo (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 2-hydroxy-5-allylanisole | terpenos | 11,5 | 9,7 | sobreestima; Tr 0,34 a 0,46 (lejos de Tb); 19 mediciones; el modelo da 9,7 % |
| 2 | 2,2-dimethyl-3-methylenebicyclo[2.2.1]heptane | terpenos | 6,1 | 6,2 | sobreestima; Tr 0,51 a 0,56; 7 mediciones; el modelo da 6,2 % |
| 3 | (S)-3,7-dimethyl-6-octen-1-ol | terpenos | 3,7 | 4,0 | sobreestima; Tr 0,40 a 0,54; 20 mediciones; el modelo da 4,0 % |
| 4 | 1-(1-methylethyl)-4-methylbenzene | terpenos | 3,6 | 1,8 | sobreestima; Tr 0,46 a 0,50; 8 mediciones; el modelo da 1,8 % |
| 5 | (1S,5S)-6,6-dimethyl-2-methylenebicyclo[3.1.1]heptane | terpenos | 3,2 | 2,1 | sobreestima; Tr 0,42 a 0,55; 17 mediciones; el modelo da 2,1 % |
| 6 | (S)-2-pinene | terpenos | 3,1 | 4,5 | sobreestima; Tr 0,42 a 0,65; 25 mediciones; el modelo da 4,5 % |
| 7 | 1,3,3-trimethyl-2-oxabicyclo[2.2.2]octane | terpenos | 0,6 | 0,9 | subestima; Tr 0,42 a 0,49 (lejos de Tb); 11 mediciones; el modelo da 0,9 % |
| 8 | (S)-1-methyl-4-(1-methylethenyl)cyclohexene | terpenos | 0,4 | 4,5 | subestima; Tr 0,39 a 0,47 (lejos de Tb); 11 mediciones; el modelo da 4,5 % |

#### +1 presión de vapor, Velocidad del sonido

Peores del modelo.

| # | Molécula | Familia | Error modelo (%) | Error SPT (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 2-hydroxy-5-allylanisole | terpenos | 13,5 | 16,9 | subestima; Tr 0,37 a 0,44 (lejos de Tb); 12 mediciones; SPT también falla (16,9 %), posible dato dudoso o compuesto difícil |
| 2 | 1,3,3-trimethyl-2-oxabicyclo[2.2.2]octane | terpenos | 9,0 | 22,5 | subestima; Tr 0,43 a 0,45 (lejos de Tb); 2 mediciones (muy pocas); SPT también falla (22,5 %), posible dato dudoso o compuesto difícil |
| 3 | 3,7-dimethyl-1,6-octadien-3-ol | terpenos | 8,2 | 16,5 | subestima; Tr 0,41 a 0,47 (lejos de Tb); 7 mediciones; SPT también falla (16,5 %), posible dato dudoso o compuesto difícil |

Peores de SPT con el mismo criterio.

| # | Molécula | Familia | Error SPT (%) | Error modelo (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 1,3,3-trimethyl-2-oxabicyclo[2.2.2]octane | terpenos | 22,5 | 9,0 | subestima; Tr 0,43 a 0,45 (lejos de Tb); 2 mediciones (muy pocas); el modelo da 9,0 % |
| 2 | 2-hydroxy-5-allylanisole | terpenos | 16,9 | 13,5 | subestima; Tr 0,37 a 0,44 (lejos de Tb); 12 mediciones; el modelo también falla (13,5 %), posible dato dudoso o compuesto difícil |
| 3 | 3,7-dimethyl-1,6-octadien-3-ol | terpenos | 16,5 | 8,2 | subestima; Tr 0,41 a 0,47 (lejos de Tb); 7 mediciones; el modelo da 8,2 % |


## Desviaciones del preregistro

- La parte final de verificar_fuga.py, solo informativa (cuenta compuestos con fórmula típica de terpenoide que no están en la lista), no corrió. Smart App Control de Windows bloqueó la DLL rdkit.Chem.rdMolDescriptors. La verificación de fuga en sí terminó antes y pasó. No se tocó la configuración de Windows.
- La cola de errores (percentil 90, máximo, porcentajes sobre 5 y 10 % y los 10 peores) no estaba en el preregistro. Se agregó por pedido del 04/12 y es descriptiva.
- No hubo otras desviaciones. Cada análisis se corrió una sola vez.

## Lectura

- En el conjunto principal las 7 comparaciones con al menos 10 moléculas salen empate. Nuestro modelo no gana ni pierde ninguna frente a SPT‑PC‑SAFT con el mismo dato.
- Densidad. Nuestro error mediano es menor en los tres modos (0,95 frente a 2,06 % en +Tb, 0,19 frente a 0,44 % en +1 densidad, 1,08 frente a 1,79 % en +1 presión de vapor) y en +Tb y +1 densidad las 3 semillas van en la misma dirección. Pero p de Holm no baja de 0,05 con 10 a 17 moléculas, así que no es una mejora demostrada.
- Presión de vapor. Nuestro error mediano es mayor en los tres modos. En +Tb es 11,42 frente a 8,76 %, con una semilla casi igual a SPT y otra 12 puntos peor, así que la dispersión entre semillas es mayor que la diferencia. En +1 densidad el modelo pierde en la mediana (18,39 frente a 9,41 %), lo que se esperaba porque en ese modo no recibe ningún dato de volatilidad; no llega a ser una pérdida significativa. Con un dato de presión de vapor los dos quedan cerca en la mediana (3,43 frente a 2,46 %), pero la cola del modelo es mucho más pesada (percentil 90 de 50,3 frente a 7,5 %, máximo 185,0 % en el anetol).
- Cp. Empate en +Tb (4,64 frente a 3,66 %). En los otros modos hay menos de 10 moléculas.
- Velocidad del sonido. Solo 3 o 4 moléculas, así que es descriptivo. El modelo tiene menos error que SPT en todas las semillas y modos (por ejemplo 6,39 frente a 17,66 % en +Tb), igual que en el resto de la tesis, pero con tan pocos compuestos no se puede concluir.
- Con 6 semillas también todo es empate. La mediana de +Tb en presión de vapor baja a 6,00 % porque las semillas 0 a 2 salieron mejores que la 4, otra señal de que la diferencia con SPT está dentro de la variabilidad entre semillas.
- Qué significa para el caso de aceites esenciales. Con lo medido no se puede decir que el modelo sea mejor que SPT‑PC‑SAFT en terpenos. Es comparable en la mediana, algo mejor en densidad sin significancia, y peor en la cola de presión de vapor, que es la propiedad que más pesa en una destilación de aceites esenciales. Si se usa como caso aplicativo, conviene presentarlo como demostración de que el modelo sirve en una familia que nunca vio, con un dato de presión de vapor por compuesto cuando exista, y no como una ventaja sobre SPT. Los datos de Cp y velocidad del sonido de terpenos son demasiado pocos para concluir.
