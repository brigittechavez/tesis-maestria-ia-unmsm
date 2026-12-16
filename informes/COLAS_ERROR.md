# Cola de errores de los resultados ya calculados

Pedido del 04/12/2026. Además de la mediana se informan el percentil 90, el error máximo, el porcentaje de moléculas con error mayor a 5 % y a 10 %, y los 10 peores casos, para el modelo y para SPT‑PC‑SAFT + Tb con el mismo criterio. El error de cada molécula es la mediana de sus errores por medición (ensamble de 3 semillas). La explicación breve se arma desde los datos (sesgo, rango de Tr de las mediciones, número de mediciones y si el otro método también falla). No es un diagnóstico caso por caso. Archivo generado por colas_error.py.

## A. Familias sin fuga (Fase 6) y terpenos

Raíz corregida, sin fluidos de CoolProp. Cetonas y aldehídos y éteres no entran hasta tener SPT. En alcoholes el SPT de las semillas 1 y 2 está por confirmar fuera de la laptop.

### Presión de vapor

| Conjunto | Moléculas | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| HC alifaticos | 14 | 1,8 / 1,2 | 6,0 / 15,0 | 18,9 / 30,5 | 14 / 21 | 7 / 14 |
| halogenados | 58 | 3,5 / 5,7 | 18,5 / 23,4 | 527,0 / 51,3 | 38 / 53 | 21 / 36 |
| HC aromaticos | 12 | 2,2 / 4,2 | 15,6 / 9,0 | 31,8 / 67,3 | 42 / 33 | 33 / 8 |
| nitrogenados | 91 | 10,4 / 8,0 | 87,8 / 39,5 | 1942,5 / 512,0 | 69 / 67 | 51 / 41 |
| esteres | 72 | 7,7 / 7,6 | 38,4 / 55,7 | 1135,5 / 303,6 | 61 / 56 | 42 / 44 |
| alcoholes | 70 | 8,9 / 5,0 | 58,3 / 19,5 | 88,3 / 71,7 | 80 / 50 | 47 / 26 |
| cetonas aldehidos | 29 | 2,5 / 1,5 | 36,3 / 35,4 | 330,5 / 40,3 | 31 / 38 | 24 / 17 |
| eteres | 24 | 2,6 / 2,0 | 13,1 / 12,0 | 22,9 / 31,7 | 25 / 17 | 17 / 12 |
| terpenos | 17 | 9,3 / 8,8 | 22,8 / 26,1 | 34,7 / 40,1 | 59 / 71 | 47 / 47 |
| **todas las familias con SPT** | 370 | 6,2 / 5,2 | 41,2 / 32,0 | 1942,5 / 512,0 | 56 / 51 | 37 / 32 |

Los 10 peores del modelo (presión de vapor, todas las familias con SPT)

| # | Molécula | Familia | Error modelo (%) | Error SPT (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | formamide | nitrogenados | 1942,5 | 15,7 | sobreestima; Tr 0,43 a 0,58; 12 mediciones; SPT también falla (15,7 %), posible dato dudoso o compuesto difícil; error mayor que 3 veces el valor medido, causa no revisada a mano |
| 2 | 1-aza-2-cycloheptanone | nitrogenados | 1742,2 | 53,8 | sobreestima; Tr 0,44 a 0,46 (lejos de Tb); 12 mediciones; SPT también falla (53,8 %), posible dato dudoso o compuesto difícil; error mayor que 3 veces el valor medido, causa no revisada a mano |
| 3 | N-methylformamide | nitrogenados | 1531,6 | 17,7 | sobreestima; Tr 0,46 a 0,65; 8 mediciones; SPT también falla (17,7 %), posible dato dudoso o compuesto difícil; error mayor que 3 veces el valor medido, causa no revisada a mano |
| 4 | 1-oxacyclohexan-2-one | esteres | 1135,5 | 3,9 | sobreestima; Tr 0,55 a 0,60; 12 mediciones; SPT da 3,9 %; error mayor que 3 veces el valor medido, causa no revisada a mano |
| 5 | N,N-dimethylethanamide | nitrogenados | 981,2 | 8,0 | sobreestima; Tr 0,49 a 0,68; 12 mediciones; SPT da 8,0 %; error mayor que 3 veces el valor medido, causa no revisada a mano |
| 6 | 2,2,2-trifluoroethanol | halogenados | 527,0 | 1,0 | sobreestima; Tr 0,59 a 0,69; 12 mediciones; SPT da 1,0 %; error mayor que 3 veces el valor medido, causa no revisada a mano |
| 7 | .gamma.-valerolactone | esteres | 439,3 | 17,3 | sobreestima; Tr 0,42 a 0,64; 12 mediciones; SPT también falla (17,3 %), posible dato dudoso o compuesto difícil; error mayor que 3 veces el valor medido, causa no revisada a mano |
| 8 | propanamide | nitrogenados | 405,3 | 49,4 | sobreestima; Tr 0,63 a 0,80; 11 mediciones; SPT también falla (49,4 %), posible dato dudoso o compuesto difícil; error mayor que 3 veces el valor medido, causa no revisada a mano |
| 9 | methyl isocyanate | nitrogenados | 349,1 | 2,8 | sobreestima; Tr 0,42 a 0,60; 12 mediciones; SPT da 2,8 %; error mayor que 3 veces el valor medido, causa no revisada a mano |
| 10 | .gamma.-butyrolactone | esteres | 337,5 | 4,6 | sobreestima; Tr 0,55 a 0,73; 12 mediciones; SPT da 4,6 %; error mayor que 3 veces el valor medido, causa no revisada a mano |

Los 10 peores de SPT + Tb (presión de vapor)

| # | Molécula | Familia | Error SPT (%) | Error modelo (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 3-dimethylamino-1-propanol | nitrogenados | 512,0 | 327,9 | sobreestima; Tr 0,50 a 0,60; 6 mediciones; el modelo también falla (327,9 %), posible dato dudoso o compuesto difícil; error mayor que 3 veces el valor medido, causa no revisada a mano |
| 2 | bis(2-ethylhexyl) 1,2-benzenedicarboxylate | esteres | 303,6 | 256,0 | sobreestima; Tr 0,54 a 0,57; 3 mediciones; el modelo también falla (256,0 %), posible dato dudoso o compuesto difícil; error mayor que 3 veces el valor medido, causa no revisada a mano |
| 3 | 3-methoxybutyl acetate | esteres | 238,3 | 234,8 | sobreestima; Tr 0,53 a 0,72; 8 mediciones; el modelo también falla (234,8 %), posible dato dudoso o compuesto difícil; error mayor que 3 veces el valor medido, causa no revisada a mano |
| 4 | ethyl tetradecanoate | esteres | 127,1 | 29,0 | sobreestima; Tr 0,51 a 0,66; 12 mediciones; el modelo también falla (29,0 %), posible dato dudoso o compuesto difícil |
| 5 | diethyl hexanedioate | esteres | 98,4 | 8,8 | sobreestima; Tr 0,48 a 0,49 (lejos de Tb); 4 mediciones; el modelo da 8,8 % |
| 6 | 6-hexanolactone | esteres | 92,3 | 112,7 | subestima; Tr 0,38 a 0,45 (lejos de Tb); 6 mediciones; el modelo también falla (112,7 %), posible dato dudoso o compuesto difícil |
| 7 | triethanolamine | nitrogenados | 79,1 | 162,0 | sobreestima; Tr 0,55 a 0,66; 12 mediciones; el modelo también falla (162,0 %), posible dato dudoso o compuesto difícil |
| 8 | triethylene glycol | alcoholes | 71,7 | 72,0 | sobreestima; Tr 0,62 a 0,72; 7 mediciones; el modelo también falla (72,0 %), posible dato dudoso o compuesto difícil |
| 9 | methyl tetradecanoate | esteres | 70,6 | 24,3 | sobreestima; Tr 0,51 a 0,61; 12 mediciones; el modelo también falla (24,3 %), posible dato dudoso o compuesto difícil |
| 10 | acridine | nitrogenados | 67,9 | 30,5 | subestima; Tr 0,43 a 0,48 (lejos de Tb); 12 mediciones; el modelo también falla (30,5 %), posible dato dudoso o compuesto difícil |

### Densidad

| Conjunto | Moléculas | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| HC alifaticos | 54 | 1,6 / 2,2 | 3,1 / 3,9 | 6,5 / 11,0 | 2 / 2 | 0 / 2 |
| halogenados | 111 | 4,1 / 2,9 | 11,1 / 8,6 | 22,1 / 955,3 | 41 / 26 | 12 / 6 |
| HC aromaticos | 27 | 1,3 / 2,0 | 3,6 / 7,0 | 5,1 / 13,2 | 4 / 22 | 0 / 4 |
| nitrogenados | 121 | 4,4 / 3,9 | 14,6 / 10,4 | 20,3 / 19,9 | 45 / 42 | 24 / 13 |
| esteres | 112 | 2,2 / 1,9 | 5,8 / 5,9 | 8,5 / 13,2 | 14 / 13 | 0 / 4 |
| alcoholes | 85 | 2,6 / 2,0 | 6,8 / 6,9 | 16,2 / 50,8 | 19 / 19 | 5 / 4 |
| cetonas aldehidos | 44 | 2,0 / 2,3 | 4,9 / 8,4 | 11,1 / 17,5 | 11 / 20 | 2 / 7 |
| eteres | 41 | 1,6 / 1,5 | 4,5 / 6,3 | 7,3 / 8,7 | 10 / 22 | 0 / 0 |
| terpenos | 17 | 1,7 / 2,1 | 4,9 / 7,9 | 6,4 / 9,9 | 12 / 18 | 0 / 0 |
| **todas las familias con SPT** | 595 | 2,6 / 2,5 | 9,0 / 7,8 | 22,1 / 955,3 | 24 / 23 | 8 / 6 |

Los 10 peores del modelo (densidad, todas las familias con SPT)

| # | Molécula | Familia | Error modelo (%) | Error SPT (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 1-chloro-2-ethylhexane | halogenados | 22,1 | 5,4 | subestima; Tr 0,46 a 0,46 (lejos de Tb); 2 mediciones (muy pocas); fases gas, liquido; SPT da 5,4 % |
| 2 | pentanedinitrile | nitrogenados | 20,3 | 6,0 | subestima; Tr 0,37 a 0,43 (lejos de Tb); 6 mediciones; SPT da 6,0 % |
| 3 | 2,2,3,3-tetrafluoro-1-propanol | halogenados | 20,1 | 9,7 | subestima; Tr 0,53 a 0,62; 13 mediciones; SPT da 9,7 % |
| 4 | 1,1,1,3,3,3-hexafluoro-2-propanol | halogenados | 20,0 | 6,7 | subestima; Tr 0,61 a 0,61; 1 mediciones (muy pocas); SPT da 6,7 % |
| 5 | ethane-1,2-diamine | nitrogenados | 18,7 | 0,8 | subestima; Tr 0,47 a 0,61; 25 mediciones; SPT da 0,8 % |
| 6 | propanenitrile | nitrogenados | 18,2 | 1,8 | subestima; Tr 0,53 a 0,55; 8 mediciones; SPT da 1,8 % |
| 7 | acetonitrile | nitrogenados | 18,2 | 0,2 | subestima; Tr 0,53 a 0,72; 25 mediciones; SPT da 0,2 % |
| 8 | 2,2,2-trifluoroethanol | halogenados | 17,0 | 1,4 | subestima; Tr 0,55 a 0,67; 25 mediciones; SPT da 1,4 % |
| 9 | hexanedinitrile | nitrogenados | 16,9 | 7,6 | subestima; Tr 0,38 a 0,43 (lejos de Tb); 7 mediciones; SPT da 7,6 % |
| 10 | 2,2,3,3,4,4,5,5-octafluoro-1-pentanol | halogenados | 16,6 | 0,2 | subestima; Tr 0,51 a 0,60; 13 mediciones; SPT da 0,2 % |

Los 10 peores de SPT + Tb (densidad)

| # | Molécula | Familia | Error SPT (%) | Error modelo (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | hexafluoropropene | halogenados | 955,3 | 11,1 | sobreestima; Tr 0,73 a 0,85; 50 mediciones; fases fluido, liquido; el modelo también falla (11,1 %), posible dato dudoso o compuesto difícil; error mayor que 3 veces el valor medido, causa no revisada a mano |
| 2 | 1,4-benzenediol | alcoholes | 50,8 | 13,8 | sobreestima; Tr 0,36 a 0,36 (lejos de Tb); 1 mediciones (muy pocas); el modelo también falla (13,8 %), posible dato dudoso o compuesto difícil |
| 3 | (R)-(+)-.alpha.-methylbenzylamine | nitrogenados | 19,9 | 4,2 | subestima; Tr 0,42 a 0,42 (lejos de Tb); 3 mediciones; el modelo da 4,2 % |
| 4 | ethyl trifluoroacetate | halogenados | 19,9 | 0,8 | sobreestima; Tr 0,55 a 0,64; 11 mediciones; el modelo da 0,8 % |
| 5 | cyclohexylamine | nitrogenados | 17,7 | 3,4 | subestima; Tr 0,46 a 0,51; 25 mediciones; el modelo da 3,4 % |
| 6 | 2,3-pentanedione | cetonas_aldehidos | 17,5 | 0,6 | sobreestima; Tr 0,48 a 0,48 (lejos de Tb); 1 mediciones (muy pocas); el modelo da 0,6 % |
| 7 | 2-chlorobenzeneamine | halogenados | 15,9 | 4,1 | subestima; Tr 0,42 a 0,44 (lejos de Tb); 8 mediciones; el modelo da 4,1 % |
| 8 | 1-naphthol | alcoholes | 15,2 | 6,4 | subestima; Tr 0,48 a 0,48 (lejos de Tb); 1 mediciones (muy pocas); el modelo da 6,4 % |
| 9 | 1H-indole | nitrogenados | 15,0 | 16,2 | subestima; Tr 0,38 a 0,38 (lejos de Tb); 1 mediciones (muy pocas); el modelo también falla (16,2 %), posible dato dudoso o compuesto difícil |
| 10 | 3-ethoxy-1-propanamine | nitrogenados | 14,4 | 1,6 | subestima; Tr 0,48 a 0,51; 5 mediciones; el modelo da 1,6 % |

### Cp

| Conjunto | Moléculas | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| HC alifaticos | 6 | 4,0 / 2,9 | 6,4 / 8,3 | 7,3 / 11,3 | 33 / 33 | 0 / 17 |
| halogenados | 58 | 6,5 / 4,4 | 10,5 / 9,3 | 32,2 / 26,6 | 64 / 45 | 12 / 7 |
| HC aromaticos | 12 | 2,9 / 3,1 | 5,8 / 7,4 | 13,2 / 12,0 | 25 / 25 | 8 / 8 |
| nitrogenados | 52 | 5,5 / 11,0 | 13,8 / 25,4 | 49,7 / 50,2 | 56 / 75 | 21 / 56 |
| esteres | 28 | 4,4 / 2,6 | 9,0 / 8,5 | 16,1 / 26,0 | 36 / 25 | 7 / 7 |
| alcoholes | 85 | 6,9 / 7,5 | 22,2 / 21,2 | 232,2 / 40,7 | 67 / 61 | 36 / 29 |
| cetonas aldehidos | 5 | 2,3 / 4,8 | 10,3 / 25,1 | 14,0 / 26,0 | 20 / 40 | 20 / 40 |
| eteres | 14 | 4,5 / 3,6 | 10,0 / 8,0 | 11,7 / 9,5 | 43 / 29 | 14 / 0 |
| terpenos | 11 | 6,9 / 3,7 | 11,7 / 7,2 | 12,7 / 11,6 | 73 / 27 | 18 / 9 |
| **todas las familias con SPT** | 260 | 5,5 / 5,3 | 14,5 / 17,3 | 232,2 / 50,2 | 56 / 52 | 21 / 25 |

Los 10 peores del modelo (cp, todas las familias con SPT)

| # | Molécula | Familia | Error modelo (%) | Error SPT (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 3-methylbutan-1-ol | alcoholes | 232,2 | 4,5 | sobreestima; Tr 0,21 a 0,52; 25 mediciones; SPT da 4,5 %; error mayor que 3 veces el valor medido, causa no revisada a mano |
| 2 | acetonitrile | nitrogenados | 49,7 | 5,3 | sobreestima; Tr 0,55 a 0,57; 8 mediciones; SPT da 5,3 % |
| 3 | 2-methyl-1-butanol | alcoholes | 34,2 | 14,7 | sobreestima; Tr 0,23 a 0,52; 25 mediciones; SPT también falla (14,7 %), posible dato dudoso o compuesto difícil |
| 4 | pentan-2-ol | alcoholes | 32,5 | 8,8 | sobreestima; Tr 0,24 a 0,54; 25 mediciones; SPT da 8,8 % |
| 5 | 2-(chloromethyl)benzonitrile | halogenados | 32,2 | 20,7 | subestima; Tr 0,38 a 0,44 (lejos de Tb); 17 mediciones; SPT también falla (20,7 %), posible dato dudoso o compuesto difícil |
| 6 | D-fructose | alcoholes | 30,3 | 18,9 | subestima; Tr 0,19 a 0,58; 10 mediciones; SPT también falla (18,9 %), posible dato dudoso o compuesto difícil |
| 7 | propan-1,3-diol | alcoholes | 30,1 | 29,9 | sobreestima; Tr 0,39 a 0,49 (lejos de Tb); 25 mediciones; SPT también falla (29,9 %), posible dato dudoso o compuesto difícil |
| 8 | 1,2-ethanediol | alcoholes | 29,9 | 40,7 | sobreestima; Tr 0,37 a 0,52; 25 mediciones; SPT también falla (40,7 %), posible dato dudoso o compuesto difícil |
| 9 | 1,4-butanediol | alcoholes | 28,3 | 22,6 | sobreestima; Tr 0,40 a 0,48 (lejos de Tb); 25 mediciones; SPT también falla (22,6 %), posible dato dudoso o compuesto difícil |
| 10 | 3-methyl-2-butanol | alcoholes | 24,0 | 9,1 | sobreestima; Tr 0,24 a 0,54; 25 mediciones; SPT da 9,1 % |

Los 10 peores de SPT + Tb (cp)

| # | Molécula | Familia | Error SPT (%) | Error modelo (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | N-methylformamide | nitrogenados | 50,2 | 11,8 | sobreestima; Tr 0,41 a 0,43 (lejos de Tb); 3 mediciones; el modelo también falla (11,8 %), posible dato dudoso o compuesto difícil |
| 2 | formamide | nitrogenados | 45,5 | 4,8 | sobreestima; Tr 0,39 a 0,40 (lejos de Tb); 3 mediciones; el modelo da 4,8 % |
| 3 | 2-pyrrolidinone | nitrogenados | 42,4 | 6,9 | sobreestima; Tr 0,37 a 0,39 (lejos de Tb); 8 mediciones; el modelo da 6,9 % |
| 4 | 1,2-ethanediol | alcoholes | 40,7 | 29,9 | sobreestima; Tr 0,37 a 0,52; 25 mediciones; el modelo también falla (29,9 %), posible dato dudoso o compuesto difícil |
| 5 | cyclobutanol | alcoholes | 34,6 | 13,7 | sobreestima; Tr 0,45 a 0,61; 25 mediciones; el modelo también falla (13,7 %), posible dato dudoso o compuesto difícil |
| 6 | propan-2-ol | alcoholes | 32,1 | 20,3 | sobreestima; Tr 0,37 a 0,75; 25 mediciones; el modelo también falla (20,3 %), posible dato dudoso o compuesto difícil |
| 7 | propan-1-ol | alcoholes | 31,3 | 22,5 | sobreestima; Tr 0,30 a 0,64; 25 mediciones; el modelo también falla (22,5 %), posible dato dudoso o compuesto difícil |
| 8 | 2-propenol | alcoholes | 30,1 | 12,8 | sobreestima; Tr 0,50 a 0,60; 22 mediciones; el modelo también falla (12,8 %), posible dato dudoso o compuesto difícil |
| 9 | propan-1,3-diol | alcoholes | 29,9 | 30,1 | sobreestima; Tr 0,39 a 0,49 (lejos de Tb); 25 mediciones; el modelo también falla (30,1 %), posible dato dudoso o compuesto difícil |
| 10 | 3-chlorobenzenamine | halogenados | 26,6 | 11,5 | sobreestima; Tr 0,37 a 0,46 (lejos de Tb); 20 mediciones; el modelo también falla (11,5 %), posible dato dudoso o compuesto difícil |

### Velocidad del sonido

| Conjunto | Moléculas | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| HC alifaticos | 35 | 6,4 / 17,8 | 11,8 / 21,7 | 22,3 / 25,1 | 71 / 100 | 34 / 100 |
| halogenados | 54 | 3,9 / 12,3 | 9,0 / 14,9 | 13,3 / 236,6 | 37 / 100 | 6 / 85 |
| HC aromaticos | 14 | 3,0 / 15,3 | 5,6 / 23,3 | 5,8 / 24,4 | 21 / 100 | 0 / 100 |
| nitrogenados | 63 | 5,2 / 10,8 | 11,9 / 19,5 | 25,2 / 55,8 | 51 / 81 | 19 / 52 |
| esteres | 51 | 6,5 / 13,4 | 11,5 / 20,8 | 41,1 / 35,9 | 73 / 92 | 22 / 69 |
| alcoholes | 63 | 4,6 / 8,5 | 13,3 / 16,6 | 30,2 / 20,3 | 46 / 71 | 16 / 41 |
| cetonas aldehidos | 16 | 4,8 / 8,5 | 8,3 / 13,6 | 11,2 / 16,5 | 50 / 75 | 6 / 44 |
| eteres | 20 | 6,3 / 12,9 | 17,0 / 21,2 | 22,9 / 23,8 | 55 / 100 | 25 / 90 |
| terpenos | 4 | 6,9 / 17,7 | 9,9 / 20,8 | 11,1 / 21,8 | 75 / 100 | 25 / 100 |
| **todas las familias con SPT** | 316 | 5,4 / 12,4 | 11,8 / 20,2 | 41,1 / 236,6 | 52 / 88 | 17 / 68 |

Los 10 peores del modelo (velocidad del sonido, todas las familias con SPT)

| # | Molécula | Familia | Error modelo (%) | Error SPT (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | ethyl nonanoate | esteres | 41,1 | 5,0 | subestima; Tr 0,45 a 0,85; 25 mediciones; SPT da 5,0 % |
| 2 | tetraethylene glycol | alcoholes | 30,2 | 20,3 | subestima; Tr 0,35 a 0,43 (lejos de Tb); 17 mediciones; SPT también falla (20,3 %), posible dato dudoso o compuesto difícil |
| 3 | triethylene glycol | alcoholes | 27,5 | 17,5 | subestima; Tr 0,36 a 0,44 (lejos de Tb); 23 mediciones; SPT también falla (17,5 %), posible dato dudoso o compuesto difícil |
| 4 | triethanolamine | nitrogenados | 25,2 | 6,0 | subestima; Tr 0,37 a 0,42 (lejos de Tb); 25 mediciones; SPT da 6,0 % |
| 5 | 2,5,8,11-tetraoxadodecane | eteres | 22,9 | 21,2 | subestima; Tr 0,43 a 0,54; 25 mediciones; SPT también falla (21,2 %), posible dato dudoso o compuesto difícil |
| 6 | 2,2,4,4,6,8,8-heptamethylnonane | HC_alifaticos | 22,3 | 25,1 | subestima; Tr 0,42 a 0,50 (lejos de Tb); 22 mediciones; SPT también falla (25,1 %), posible dato dudoso o compuesto difícil |
| 7 | dioctyl 1,2-benzenedicarboxylate | esteres | 22,3 | 35,9 | subestima; Tr 0,35 a 0,35 (lejos de Tb); 1 mediciones (muy pocas); SPT también falla (35,9 %), posible dato dudoso o compuesto difícil |
| 8 | 2,5,8-trioxanonane | eteres | 20,5 | 15,3 | subestima; Tr 0,46 a 0,57; 25 mediciones; SPT también falla (15,3 %), posible dato dudoso o compuesto difícil |
| 9 | 2-methyl-2-propanamine | nitrogenados | 20,5 | 23,6 | subestima; Tr 0,62 a 0,62; 1 mediciones (muy pocas); SPT también falla (23,6 %), posible dato dudoso o compuesto difícil |
| 10 | acetonitrile | nitrogenados | 19,9 | 39,0 | sobreestima; Tr 0,51 a 0,59; 25 mediciones; SPT también falla (39,0 %), posible dato dudoso o compuesto difícil |

Los 10 peores de SPT + Tb (velocidad del sonido)

| # | Molécula | Familia | Error SPT (%) | Error modelo (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | heptafluoropropyl methyl ether | halogenados | 236,6 | 9,7 | sobreestima; Tr 0,74 a 0,86; 25 mediciones; fases gas; el modelo da 9,7 %; error mayor que 3 veces el valor medido, causa no revisada a mano |
| 2 | formamide | nitrogenados | 55,8 | 19,6 | sobreestima; Tr 0,38 a 0,42 (lejos de Tb); 16 mediciones; el modelo también falla (19,6 %), posible dato dudoso o compuesto difícil |
| 3 | N-methylformamide | nitrogenados | 40,2 | 6,5 | sobreestima; Tr 0,41 a 0,43 (lejos de Tb); 8 mediciones; el modelo da 6,5 % |
| 4 | acetonitrile | nitrogenados | 39,0 | 19,9 | sobreestima; Tr 0,51 a 0,59; 25 mediciones; el modelo también falla (19,9 %), posible dato dudoso o compuesto difícil |
| 5 | dioctyl 1,2-benzenedicarboxylate | esteres | 35,9 | 22,3 | subestima; Tr 0,35 a 0,35 (lejos de Tb); 1 mediciones (muy pocas); el modelo también falla (22,3 %), posible dato dudoso o compuesto difícil |
| 6 | N-methylacetamide | nitrogenados | 27,7 | 0,8 | sobreestima; Tr 0,41 a 0,45 (lejos de Tb); 10 mediciones; el modelo da 0,8 % |
| 7 | 3-methylnonyl 1,2-benzenedioate | esteres | 27,3 | 9,8 | subestima; Tr 0,33 a 0,46 (lejos de Tb); 25 mediciones; el modelo da 9,8 % |
| 8 | 2,2,4,4,6,8,8-heptamethylnonane | HC_alifaticos | 25,1 | 22,3 | subestima; Tr 0,42 a 0,50 (lejos de Tb); 22 mediciones; el modelo también falla (22,3 %), posible dato dudoso o compuesto difícil |
| 9 | octadecylbenzene | HC_aromaticos | 24,4 | 5,8 | subestima; Tr 0,39 a 0,45 (lejos de Tb); 25 mediciones; el modelo da 5,8 % |
| 10 | 2,2,2-trifluoroethanol | halogenados | 24,2 | 4,1 | sobreestima; Tr 0,57 a 0,63; 6 mediciones; el modelo da 4,1 % |

## B. Validación de halogenados (M1 a M3)

Las 127 moléculas de validación (modelos de halogenados de la Fase 6, folds 23 a 25). Sin el punto de M2 en ningún modo. SPT con el mismo dato que el modelo en cada modo.

### +Tb

| Conjunto | Moléculas | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| Cp | 58 | 6,5 / 4,4 | 10,5 / 9,3 | 32,2 / 26,6 | 64 / 45 | 12 / 7 |

Los 10 peores del modelo, cp (+Tb)

| # | Molécula | Familia | Error modelo (%) | Error SPT (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 2-(chloromethyl)benzonitrile | halogenados | 32,2 | 20,7 | subestima; Tr 0,38 a 0,44 (lejos de Tb); 17 mediciones; SPT también falla (20,7 %), posible dato dudoso o compuesto difícil |
| 2 | dichloromethane | halogenados | 23,2 | 1,2 | sobreestima; Tr 0,59 a 0,59; 2 mediciones (muy pocas); SPT da 1,2 % |
| 3 | trichloromethane | halogenados | 17,6 | 2,1 | sobreestima; Tr 0,56 a 0,56; 2 mediciones (muy pocas); SPT da 2,1 % |
| 4 | trichloroethene | halogenados | 14,2 | 5,0 | sobreestima; Tr 0,46 a 0,58; 25 mediciones; SPT da 5,0 % |
| 5 | 1H-perfluorooctane | halogenados | 13,7 | 16,8 | subestima; Tr 0,57 a 0,82; 5 mediciones; SPT también falla (16,8 %), posible dato dudoso o compuesto difícil |
| 6 | 3-chlorobenzenamine | halogenados | 11,5 | 26,6 | subestima; Tr 0,37 a 0,46 (lejos de Tb); 20 mediciones; SPT también falla (26,6 %), posible dato dudoso o compuesto difícil |
| 7 | 1,2-dibromoethane | halogenados | 10,1 | 7,3 | sobreestima; Tr 0,45 a 0,55; 25 mediciones; SPT da 7,3 % |
| 8 | bromoethane | halogenados | 9,6 | 2,1 | sobreestima; Tr 0,53 a 0,59; 13 mediciones; SPT da 2,1 % |
| 9 | 1,1-dichloropropane | halogenados | 9,4 | 0,5 | sobreestima; Tr 0,48 a 0,61; 23 mediciones; SPT da 0,5 % |
| 10 | hexafluorobenzene | halogenados | 9,1 | 2,1 | sobreestima; Tr 0,58 a 0,58; 1 mediciones (muy pocas); SPT da 2,1 % |

Los 10 peores de SPT, cp (+Tb)

| # | Molécula | Familia | Error SPT (%) | Error modelo (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 3-chlorobenzenamine | halogenados | 26,6 | 11,5 | sobreestima; Tr 0,37 a 0,46 (lejos de Tb); 20 mediciones; el modelo también falla (11,5 %), posible dato dudoso o compuesto difícil |
| 2 | 2-chlorobenzeneamine | halogenados | 22,0 | 5,7 | sobreestima; Tr 0,35 a 0,48 (lejos de Tb); 24 mediciones; el modelo da 5,7 % |
| 3 | 2-(chloromethyl)benzonitrile | halogenados | 20,7 | 32,2 | subestima; Tr 0,38 a 0,44 (lejos de Tb); 17 mediciones; el modelo también falla (32,2 %), posible dato dudoso o compuesto difícil |
| 4 | 1H-perfluorooctane | halogenados | 16,8 | 13,7 | subestima; Tr 0,57 a 0,82; 5 mediciones; el modelo también falla (13,7 %), posible dato dudoso o compuesto difícil |
| 5 | 1,3-dibromobenzene | halogenados | 9,9 | 0,9 | sobreestima; Tr 0,37 a 0,46 (lejos de Tb); 25 mediciones; el modelo da 0,9 % |
| 6 | 1,2-dibromobenzene | halogenados | 9,9 | 0,5 | sobreestima; Tr 0,37 a 0,46 (lejos de Tb); 25 mediciones; el modelo da 0,5 % |
| 7 | 1,4-dibromobenzene | halogenados | 9,0 | 6,7 | sobreestima; Tr 0,49 a 0,52; 14 mediciones; el modelo da 6,7 % |
| 8 | 1,3,5-tribromobenzene | halogenados | 8,3 | 6,5 | sobreestima; Tr 0,47 a 0,49 (lejos de Tb); 9 mediciones; el modelo da 6,5 % |
| 9 | 1,3,5-trichlorobenzene | halogenados | 7,8 | 7,0 | sobreestima; Tr 0,47 a 0,53; 25 mediciones; el modelo da 7,0 % |
| 10 | 1,4-dichlorobenzene | halogenados | 7,6 | 8,5 | sobreestima; Tr 0,49 a 0,56; 25 mediciones; el modelo da 8,5 % |

| Conjunto | Moléculas | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| Presión de vapor | 49 | 4,3 / 7,3 | 20,2 / 27,5 | 571,0 / 53,5 | 45 / 57 | 24 / 39 |

Los 10 peores del modelo, presión de vapor (+Tb)

| # | Molécula | Familia | Error modelo (%) | Error SPT (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 2,2,2-trifluoroethanol | halogenados | 571,0 | 1,0 | sobreestima; Tr 0,59 a 0,67; 11 mediciones; SPT da 1,0 %; error mayor que 3 veces el valor medido, causa no revisada a mano |
| 2 | 2,2,3,3,3-pentafluoropropanol | halogenados | 202,6 | 7,3 | sobreestima; Tr 0,56 a 0,60; 6 mediciones; SPT da 7,3 %; error mayor que 3 veces el valor medido, causa no revisada a mano |
| 3 | 2,2,3,3,4,4,4-heptafluorobutanol | halogenados | 68,3 | 16,3 | sobreestima; Tr 0,55 a 0,64; 10 mediciones; SPT también falla (16,3 %), posible dato dudoso o compuesto difícil |
| 4 | 1,3-dibromobenzene | halogenados | 25,4 | 38,9 | subestima; Tr 0,40 a 0,41 (lejos de Tb); 6 mediciones; SPT también falla (38,9 %), posible dato dudoso o compuesto difícil |
| 5 | eicosafluorononane | halogenados | 20,8 | 53,5 | sobreestima; Tr 0,55 a 0,63; 9 mediciones; SPT también falla (53,5 %), posible dato dudoso o compuesto difícil |
| 6 | bromobenzene | halogenados | 20,0 | 21,9 | subestima; Tr 0,41 a 0,64; 11 mediciones; SPT también falla (21,9 %), posible dato dudoso o compuesto difícil |
| 7 | 1,4-dichlorobutane | halogenados | 19,0 | 25,4 | sobreestima; Tr 0,46 a 0,55; 6 mediciones; SPT también falla (25,4 %), posible dato dudoso o compuesto difícil |
| 8 | perfluorodecalin | halogenados | 15,3 | 7,7 | subestima; Tr 0,51 a 0,58; 9 mediciones; SPT da 7,7 % |
| 9 | 2,3-dichloro-1,1,1-trifluoropropane | halogenados | 14,4 | 16,6 | subestima; Tr 0,57 a 0,75; 11 mediciones; SPT también falla (16,6 %), posible dato dudoso o compuesto difícil |
| 10 | bromocyclohexane | halogenados | 12,1 | 38,2 | subestima; Tr 0,43 a 0,46 (lejos de Tb); 11 mediciones; SPT también falla (38,2 %), posible dato dudoso o compuesto difícil |

Los 10 peores de SPT, presión de vapor (+Tb)

| # | Molécula | Familia | Error SPT (%) | Error modelo (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | eicosafluorononane | halogenados | 53,5 | 20,8 | sobreestima; Tr 0,55 a 0,63; 9 mediciones; el modelo también falla (20,8 %), posible dato dudoso o compuesto difícil |
| 2 | 1-bromoperfluorooctane | halogenados | 42,2 | 5,1 | sobreestima; Tr 0,54 a 0,61; 9 mediciones; el modelo da 5,1 % |
| 3 | 1,3-dibromobenzene | halogenados | 38,9 | 25,4 | subestima; Tr 0,40 a 0,41 (lejos de Tb); 6 mediciones; el modelo también falla (25,4 %), posible dato dudoso o compuesto difícil |
| 4 | bromocyclohexane | halogenados | 38,2 | 12,1 | subestima; Tr 0,43 a 0,46 (lejos de Tb); 11 mediciones; el modelo también falla (12,1 %), posible dato dudoso o compuesto difícil |
| 5 | 1,2-dibromobenzene | halogenados | 31,6 | 3,6 | subestima; Tr 0,41 a 0,43 (lejos de Tb); 8 mediciones; el modelo da 3,6 % |
| 6 | 4-chlorotoluene | halogenados | 26,5 | 8,3 | subestima; Tr 0,45 a 0,69; 11 mediciones; el modelo da 8,3 % |
| 7 | 1,4-dichlorobutane | halogenados | 25,4 | 19,0 | subestima; Tr 0,46 a 0,55; 6 mediciones; el modelo también falla (19,0 %), posible dato dudoso o compuesto difícil |
| 8 | 3-chlorotoluene | halogenados | 22,5 | 3,7 | subestima; Tr 0,42 a 0,46 (lejos de Tb); 11 mediciones; el modelo da 3,7 % |
| 9 | bromobenzene | halogenados | 21,9 | 20,0 | subestima; Tr 0,41 a 0,64; 11 mediciones; el modelo también falla (20,0 %), posible dato dudoso o compuesto difícil |
| 10 | 1H-perfluorooctane | halogenados | 21,2 | 0,9 | sobreestima; Tr 0,63 a 0,72; 9 mediciones; el modelo da 0,9 % |

| Conjunto | Moléculas | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| Densidad | 111 | 4,1 / 2,9 | 11,1 / 8,6 | 22,1 / 955,3 | 41 / 26 | 12 / 6 |
| Velocidad del sonido | 54 | 3,9 / 12,3 | 9,0 / 14,9 | 13,3 / 236,6 | 37 / 100 | 6 / 85 |

Los 10 peores del modelo, velocidad del sonido (+Tb)

| # | Molécula | Familia | Error modelo (%) | Error SPT (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | hexafluoropropene | halogenados | 13,3 | 13,3 | subestima; Tr 0,71 a 0,84; 25 mediciones; SPT también falla (13,3 %), posible dato dudoso o compuesto difícil |
| 2 | 1,6-dichlorohexane | halogenados | 11,9 | 14,7 | subestima; Tr 0,40 a 0,47 (lejos de Tb); 16 mediciones; SPT también falla (14,7 %), posible dato dudoso o compuesto difícil |
| 3 | 1,3-dichloropropane | halogenados | 10,3 | 11,1 | subestima; Tr 0,48 a 0,56; 25 mediciones; SPT también falla (11,1 %), posible dato dudoso o compuesto difícil |
| 4 | heptafluoropropyl methyl ether | halogenados | 9,7 | 236,6 | subestima; Tr 0,74 a 0,86; 25 mediciones; fases gas; SPT también falla (236,6 %), posible dato dudoso o compuesto difícil |
| 5 | octadecafluorooctane | halogenados | 9,5 | 22,3 | subestima; Tr 0,56 a 0,68; 7 mediciones; SPT también falla (22,3 %), posible dato dudoso o compuesto difícil |
| 6 | 1,5-dichloropentane | halogenados | 9,1 | 14,3 | subestima; Tr 0,41 a 0,49 (lejos de Tb); 11 mediciones; SPT también falla (14,3 %), posible dato dudoso o compuesto difícil |
| 7 | 1-chlorohexane | halogenados | 8,7 | 10,3 | subestima; Tr 0,49 a 0,69; 25 mediciones; SPT también falla (10,3 %), posible dato dudoso o compuesto difícil |
| 8 | 1,2-dichloropropane | halogenados | 8,4 | 11,8 | subestima; Tr 0,49 a 0,59; 25 mediciones; SPT también falla (11,8 %), posible dato dudoso o compuesto difícil |
| 9 | 1-iodohexane | halogenados | 8,3 | 10,5 | subestima; Tr 0,44 a 0,62; 25 mediciones; SPT también falla (10,5 %), posible dato dudoso o compuesto difícil |
| 10 | hexadecafluoroheptane | halogenados | 7,8 | 20,4 | subestima; Tr 0,58 a 0,70; 7 mediciones; SPT también falla (20,4 %), posible dato dudoso o compuesto difícil |

Los 10 peores de SPT, velocidad del sonido (+Tb)

| # | Molécula | Familia | Error SPT (%) | Error modelo (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | heptafluoropropyl methyl ether | halogenados | 236,6 | 9,7 | sobreestima; Tr 0,74 a 0,86; 25 mediciones; fases gas; el modelo da 9,7 %; error mayor que 3 veces el valor medido, causa no revisada a mano |
| 2 | 2,2,2-trifluoroethanol | halogenados | 24,2 | 4,1 | sobreestima; Tr 0,57 a 0,63; 6 mediciones; el modelo da 4,1 % |
| 3 | octadecafluorooctane | halogenados | 22,3 | 9,5 | subestima; Tr 0,56 a 0,68; 7 mediciones; el modelo da 9,5 % |
| 4 | hexadecafluoroheptane | halogenados | 20,4 | 7,8 | subestima; Tr 0,58 a 0,70; 7 mediciones; el modelo da 7,8 % |
| 5 | 1,1,2,2-tetrachloroethane | halogenados | 16,8 | 3,5 | subestima; Tr 0,46 a 0,49 (lejos de Tb); 9 mediciones; el modelo da 3,5 % |
| 6 | 1-bromononane | halogenados | 15,0 | 4,2 | subestima; Tr 0,37 a 0,62; 8 mediciones; el modelo da 4,2 % |
| 7 | 1,6-dichlorohexane | halogenados | 14,7 | 11,9 | subestima; Tr 0,40 a 0,47 (lejos de Tb); 16 mediciones; el modelo también falla (11,9 %), posible dato dudoso o compuesto difícil |
| 8 | 1,2,4-trichlorobenzene | halogenados | 14,5 | 1,3 | subestima; Tr 0,41 a 0,43 (lejos de Tb); 4 mediciones; el modelo da 1,3 % |
| 9 | 1,5-dichloropentane | halogenados | 14,3 | 9,1 | subestima; Tr 0,41 a 0,49 (lejos de Tb); 11 mediciones; el modelo da 9,1 % |
| 10 | 4'-chloroacetophenone | halogenados | 14,0 | 5,2 | subestima; Tr 0,42 a 0,42 (lejos de Tb); 2 mediciones (muy pocas); el modelo da 5,2 % |

| Conjunto | Moléculas | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|

### M1

| Conjunto | Moléculas | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| Cp | 58 | 7,1 / 24,3 | 21,1 / 44,7 | 47,5 / 55,6 | 72 / 90 | 31 / 84 |
| Presión de vapor | 49 | 8,7 / 9,5 | 54,3 / 69,4 | 571,0 / 113,4 | 61 / 63 | 45 / 49 |
| Densidad | 111 | 4,4 / 69,5 | 10,3 / 203,5 | 22,1 / 273,0 | 47 / 97 | 13 / 92 |
| Velocidad del sonido | 54 | 4,3 / 11,5 | 10,4 / 23,4 | 16,8 / 282,9 | 46 / 89 | 11 / 63 |

### M2

| Conjunto | Moléculas | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| Cp | 58 | 6,2 / 4,9 | 11,2 / 23,3 | 32,2 / 48,5 | 67 / 50 | 12 / 21 |
| Presión de vapor | 49 | 3,2 / 2,9 | 16,9 / 16,2 | 571,0 / 57,3 | 37 / 35 | 20 / 20 |
| Densidad | 111 | 4,1 / 6,7 | 10,5 / 110,8 | 22,1 / 437,1 | 41 / 55 | 12 / 43 |
| Velocidad del sonido | 54 | 4,3 / 12,1 | 10,4 / 16,4 | 20,6 / 236,5 | 43 / 91 | 13 / 76 |

### M3 +Tb

| Conjunto | Moléculas | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| Cp | 58 | 6,1 / 4,4 | 9,0 / 9,3 | 30,7 / 26,6 | 59 / 45 | 9 / 7 |

Los 10 peores del modelo, cp (+Tb)

| # | Molécula | Familia | Error modelo (%) | Error SPT (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 2-(chloromethyl)benzonitrile | halogenados | 30,7 | 20,7 | subestima; Tr 0,38 a 0,44 (lejos de Tb); 17 mediciones; SPT también falla (20,7 %), posible dato dudoso o compuesto difícil |
| 2 | dichloromethane | halogenados | 14,7 | 1,2 | sobreestima; Tr 0,59 a 0,59; 2 mediciones (muy pocas); SPT da 1,2 % |
| 3 | 1H-perfluorooctane | halogenados | 14,3 | 16,8 | subestima; Tr 0,57 a 0,82; 5 mediciones; SPT también falla (16,8 %), posible dato dudoso o compuesto difícil |
| 4 | trichloromethane | halogenados | 13,0 | 2,1 | sobreestima; Tr 0,56 a 0,56; 2 mediciones (muy pocas); SPT da 2,1 % |
| 5 | trichloroethene | halogenados | 12,2 | 5,0 | sobreestima; Tr 0,46 a 0,58; 25 mediciones; SPT da 5,0 % |
| 6 | bromoethane | halogenados | 9,3 | 2,1 | sobreestima; Tr 0,53 a 0,59; 13 mediciones; SPT da 2,1 % |
| 7 | 1-chloropropane | halogenados | 8,9 | 1,3 | sobreestima; Tr 0,34 a 0,62; 19 mediciones; SPT da 1,3 % |
| 8 | 1-bromopropane | halogenados | 8,2 | 2,6 | sobreestima; Tr 0,50 a 0,61; 24 mediciones; SPT da 2,6 % |
| 9 | chlorobenzene | halogenados | 8,2 | 4,7 | sobreestima; Tr 0,45 a 0,56; 25 mediciones; SPT da 4,7 % |
| 10 | 1,2-dibromoethane | halogenados | 8,1 | 7,3 | sobreestima; Tr 0,45 a 0,55; 25 mediciones; SPT da 7,3 % |

Los 10 peores de SPT, cp (+Tb)

| # | Molécula | Familia | Error SPT (%) | Error modelo (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 3-chlorobenzenamine | halogenados | 26,6 | 7,5 | sobreestima; Tr 0,37 a 0,46 (lejos de Tb); 20 mediciones; el modelo da 7,5 % |
| 2 | 2-chlorobenzeneamine | halogenados | 22,0 | 6,2 | sobreestima; Tr 0,35 a 0,48 (lejos de Tb); 24 mediciones; el modelo da 6,2 % |
| 3 | 2-(chloromethyl)benzonitrile | halogenados | 20,7 | 30,7 | subestima; Tr 0,38 a 0,44 (lejos de Tb); 17 mediciones; el modelo también falla (30,7 %), posible dato dudoso o compuesto difícil |
| 4 | 1H-perfluorooctane | halogenados | 16,8 | 14,3 | subestima; Tr 0,57 a 0,82; 5 mediciones; el modelo también falla (14,3 %), posible dato dudoso o compuesto difícil |
| 5 | 1,3-dibromobenzene | halogenados | 9,9 | 1,2 | sobreestima; Tr 0,37 a 0,46 (lejos de Tb); 25 mediciones; el modelo da 1,2 % |
| 6 | 1,2-dibromobenzene | halogenados | 9,9 | 0,4 | sobreestima; Tr 0,37 a 0,46 (lejos de Tb); 25 mediciones; el modelo da 0,4 % |
| 7 | 1,4-dibromobenzene | halogenados | 9,0 | 6,3 | sobreestima; Tr 0,49 a 0,52; 14 mediciones; el modelo da 6,3 % |
| 8 | 1,3,5-tribromobenzene | halogenados | 8,3 | 5,2 | sobreestima; Tr 0,47 a 0,49 (lejos de Tb); 9 mediciones; el modelo da 5,2 % |
| 9 | 1,3,5-trichlorobenzene | halogenados | 7,8 | 7,1 | sobreestima; Tr 0,47 a 0,53; 25 mediciones; el modelo da 7,1 % |
| 10 | 1,4-dichlorobenzene | halogenados | 7,6 | 7,8 | sobreestima; Tr 0,49 a 0,56; 25 mediciones; el modelo da 7,8 % |

| Conjunto | Moléculas | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| Presión de vapor | 49 | 5,5 / 7,3 | 34,4 / 27,5 | 681,8 / 53,5 | 55 / 57 | 35 / 39 |

Los 10 peores del modelo, presión de vapor (+Tb)

| # | Molécula | Familia | Error modelo (%) | Error SPT (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | 2,2,2-trifluoroethanol | halogenados | 681,8 | 1,0 | sobreestima; Tr 0,59 a 0,67; 11 mediciones; SPT da 1,0 %; error mayor que 3 veces el valor medido, causa no revisada a mano |
| 2 | 2,2,3,3,3-pentafluoropropanol | halogenados | 602,8 | 7,3 | sobreestima; Tr 0,56 a 0,60; 6 mediciones; SPT da 7,3 %; error mayor que 3 veces el valor medido, causa no revisada a mano |
| 3 | 2,2,3,3-tetrafluoro-1-propanol | halogenados | 83,1 | 1,4 | sobreestima; Tr 0,66 a 0,69; 5 mediciones; SPT da 1,4 % |
| 4 | 2,2,3,3,4,4,4-heptafluorobutanol | halogenados | 77,0 | 16,3 | sobreestima; Tr 0,55 a 0,64; 10 mediciones; SPT también falla (16,3 %), posible dato dudoso o compuesto difícil |
| 5 | eicosafluorononane | halogenados | 52,0 | 53,5 | sobreestima; Tr 0,55 a 0,63; 9 mediciones; SPT también falla (53,5 %), posible dato dudoso o compuesto difícil |
| 6 | 1-bromoperfluorooctane | halogenados | 30,1 | 42,2 | sobreestima; Tr 0,54 a 0,61; 9 mediciones; SPT también falla (42,2 %), posible dato dudoso o compuesto difícil |
| 7 | perfluorodecalin | halogenados | 28,8 | 7,7 | sobreestima; Tr 0,51 a 0,58; 9 mediciones; SPT da 7,7 % |
| 8 | octafluorotoluene | halogenados | 26,6 | 5,8 | sobreestima; Tr 0,54 a 0,61; 9 mediciones; SPT da 5,8 % |
| 9 | 1H-perfluorooctane | halogenados | 19,9 | 21,2 | sobreestima; Tr 0,63 a 0,72; 9 mediciones; SPT también falla (21,2 %), posible dato dudoso o compuesto difícil |
| 10 | octadecafluorooctane | halogenados | 19,2 | 19,6 | sobreestima; Tr 0,57 a 0,70; 11 mediciones; SPT también falla (19,6 %), posible dato dudoso o compuesto difícil |

Los 10 peores de SPT, presión de vapor (+Tb)

| # | Molécula | Familia | Error SPT (%) | Error modelo (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | eicosafluorononane | halogenados | 53,5 | 52,0 | sobreestima; Tr 0,55 a 0,63; 9 mediciones; el modelo también falla (52,0 %), posible dato dudoso o compuesto difícil |
| 2 | 1-bromoperfluorooctane | halogenados | 42,2 | 30,1 | sobreestima; Tr 0,54 a 0,61; 9 mediciones; el modelo también falla (30,1 %), posible dato dudoso o compuesto difícil |
| 3 | 1,3-dibromobenzene | halogenados | 38,9 | 15,3 | subestima; Tr 0,40 a 0,41 (lejos de Tb); 6 mediciones; el modelo también falla (15,3 %), posible dato dudoso o compuesto difícil |
| 4 | bromocyclohexane | halogenados | 38,2 | 10,5 | subestima; Tr 0,43 a 0,46 (lejos de Tb); 11 mediciones; el modelo también falla (10,5 %), posible dato dudoso o compuesto difícil |
| 5 | 1,2-dibromobenzene | halogenados | 31,6 | 2,8 | subestima; Tr 0,41 a 0,43 (lejos de Tb); 8 mediciones; el modelo da 2,8 % |
| 6 | 4-chlorotoluene | halogenados | 26,5 | 8,3 | subestima; Tr 0,45 a 0,69; 11 mediciones; el modelo da 8,3 % |
| 7 | 1,4-dichlorobutane | halogenados | 25,4 | 17,5 | subestima; Tr 0,46 a 0,55; 6 mediciones; el modelo también falla (17,5 %), posible dato dudoso o compuesto difícil |
| 8 | 3-chlorotoluene | halogenados | 22,5 | 3,5 | subestima; Tr 0,42 a 0,46 (lejos de Tb); 11 mediciones; el modelo da 3,5 % |
| 9 | bromobenzene | halogenados | 21,9 | 17,0 | subestima; Tr 0,41 a 0,64; 11 mediciones; el modelo también falla (17,0 %), posible dato dudoso o compuesto difícil |
| 10 | 1H-perfluorooctane | halogenados | 21,2 | 19,9 | sobreestima; Tr 0,63 a 0,72; 9 mediciones; el modelo también falla (19,9 %), posible dato dudoso o compuesto difícil |

| Conjunto | Moléculas | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| Densidad | 111 | 5,1 / 2,9 | 12,7 / 8,6 | 20,9 / 955,3 | 50 / 26 | 15 / 6 |
| Velocidad del sonido | 54 | 4,4 / 12,3 | 8,0 / 14,9 | 13,4 / 236,6 | 39 / 100 | 7 / 85 |

Los 10 peores del modelo, velocidad del sonido (+Tb)

| # | Molécula | Familia | Error modelo (%) | Error SPT (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | octadecafluorooctane | halogenados | 13,4 | 22,3 | subestima; Tr 0,56 a 0,68; 7 mediciones; SPT también falla (22,3 %), posible dato dudoso o compuesto difícil |
| 2 | hexadecafluoroheptane | halogenados | 12,6 | 20,4 | subestima; Tr 0,58 a 0,70; 7 mediciones; SPT también falla (20,4 %), posible dato dudoso o compuesto difícil |
| 3 | bromotrichloromethane | halogenados | 12,3 | 12,6 | sobreestima; Tr 0,48 a 0,52; 5 mediciones; SPT también falla (12,6 %), posible dato dudoso o compuesto difícil |
| 4 | heptafluoropropyl methyl ether | halogenados | 10,1 | 236,6 | subestima; Tr 0,74 a 0,86; 25 mediciones; fases gas; SPT también falla (236,6 %), posible dato dudoso o compuesto difícil |
| 5 | 1-chlorohexane | halogenados | 8,8 | 10,3 | subestima; Tr 0,49 a 0,69; 25 mediciones; SPT también falla (10,3 %), posible dato dudoso o compuesto difícil |
| 6 | 1-iodohexane | halogenados | 8,1 | 10,5 | subestima; Tr 0,44 a 0,62; 25 mediciones; SPT también falla (10,5 %), posible dato dudoso o compuesto difícil |
| 7 | 1,3-dichloropropane | halogenados | 7,9 | 11,1 | subestima; Tr 0,48 a 0,56; 25 mediciones; SPT también falla (11,1 %), posible dato dudoso o compuesto difícil |
| 8 | bromobenzene | halogenados | 7,6 | 11,8 | sobreestima; Tr 0,44 a 0,47 (lejos de Tb); 12 mediciones; SPT también falla (11,8 %), posible dato dudoso o compuesto difícil |
| 9 | 1-chlorononane | halogenados | 7,3 | 13,9 | subestima; Tr 0,45 a 0,63; 25 mediciones; SPT también falla (13,9 %), posible dato dudoso o compuesto difícil |
| 10 | 1,3-dichlorobenzene | halogenados | 7,2 | 12,4 | sobreestima; Tr 0,43 a 0,45 (lejos de Tb); 4 mediciones; SPT también falla (12,4 %), posible dato dudoso o compuesto difícil |

Los 10 peores de SPT, velocidad del sonido (+Tb)

| # | Molécula | Familia | Error SPT (%) | Error modelo (%) | Explicación breve |
|---|---|---|---|---|---|
| 1 | heptafluoropropyl methyl ether | halogenados | 236,6 | 10,1 | sobreestima; Tr 0,74 a 0,86; 25 mediciones; fases gas; el modelo también falla (10,1 %), posible dato dudoso o compuesto difícil; error mayor que 3 veces el valor medido, causa no revisada a mano |
| 2 | 2,2,2-trifluoroethanol | halogenados | 24,2 | 3,0 | sobreestima; Tr 0,57 a 0,63; 6 mediciones; el modelo da 3,0 % |
| 3 | octadecafluorooctane | halogenados | 22,3 | 13,4 | subestima; Tr 0,56 a 0,68; 7 mediciones; el modelo también falla (13,4 %), posible dato dudoso o compuesto difícil |
| 4 | hexadecafluoroheptane | halogenados | 20,4 | 12,6 | subestima; Tr 0,58 a 0,70; 7 mediciones; el modelo también falla (12,6 %), posible dato dudoso o compuesto difícil |
| 5 | 1,1,2,2-tetrachloroethane | halogenados | 16,8 | 2,4 | subestima; Tr 0,46 a 0,49 (lejos de Tb); 9 mediciones; el modelo da 2,4 % |
| 6 | 1-bromononane | halogenados | 15,0 | 6,3 | subestima; Tr 0,37 a 0,62; 8 mediciones; el modelo da 6,3 % |
| 7 | 1,6-dichlorohexane | halogenados | 14,7 | 7,1 | subestima; Tr 0,40 a 0,47 (lejos de Tb); 16 mediciones; el modelo da 7,1 % |
| 8 | 1,2,4-trichlorobenzene | halogenados | 14,5 | 2,0 | subestima; Tr 0,41 a 0,43 (lejos de Tb); 4 mediciones; el modelo da 2,0 % |
| 9 | 1,5-dichloropentane | halogenados | 14,3 | 3,9 | subestima; Tr 0,41 a 0,49 (lejos de Tb); 11 mediciones; el modelo da 3,9 % |
| 10 | 4'-chloroacetophenone | halogenados | 14,0 | 4,6 | subestima; Tr 0,42 a 0,42 (lejos de Tb); 2 mediciones (muy pocas); el modelo da 4,6 % |

| Conjunto | Moléculas | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|

### M3 M2

| Conjunto | Moléculas | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| Cp | 58 | 5,9 / 4,9 | 11,2 / 23,3 | 30,7 / 48,5 | 59 / 50 | 12 / 21 |
| Presión de vapor | 49 | 3,6 / 2,9 | 20,2 / 16,2 | 681,8 / 57,3 | 33 / 35 | 24 / 20 |
| Densidad | 111 | 4,8 / 6,7 | 12,5 / 110,8 | 20,9 / 437,1 | 49 / 55 | 14 / 43 |
| Velocidad del sonido | 54 | 4,4 / 12,1 | 8,7 / 16,4 | 17,3 / 236,5 | 43 / 91 | 9 / 76 |

## C. Caso de refrigeración V1

COP y capacidad volumétrica del ensamble (promedio de las 3 semillas, solo ciclos válidos en las 3) frente a CoolProp. Evaluación de la V1 ya hecha, descriptiva.

### COP, T_evap_C = -10

| Conjunto | Fluidos | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| COP | 33 | 3,6 / 0,5 | 7,0 / 3,7 | 21,1 / 14,7 | 24 / 3 | 6 / 3 |

| # | Fluido | Error modelo (%) | Error SPT (%) | Modelo / referencia | Nota |
|---|---|---|---|---|---|
| 1 | R218 | 21,1 | 1,3 | 1,618 / 2,051 | subestima |
| 2 | R1123 | 11,0 | 14,7 | 2,758 / 2,485 | sobreestima; SPT también falla |
| 3 | R227EA | 9,2 | 0,4 | 2,437 / 2,685 | subestima |
| 4 | R115 | 7,1 | 0,3 | 2,346 / 2,525 | subestima |
| 5 | n-Propane | 6,4 | 0,0 | 2,785 / 2,974 | subestima |
| 6 | Propylene | 6,2 | 0,0 | 2,790 / 2,974 | subestima |
| 7 | R236FA | 5,7 | 0,8 | 2,790 / 2,959 | subestima |
| 8 | R1234yf | 5,4 | 0,5 | 2,665 / 2,819 | subestima |
| 9 | R1234ze(E) | 5,0 | 0,7 | 2,834 / 2,982 | subestima |
| 10 | R236EA | 4,9 | 0,3 | 2,864 / 3,012 | subestima |

| # | Fluido (peores de SPT) | Error SPT (%) | Error modelo (%) |
|---|---|---|---|
| 1 | R1123 | 14,7 | 11,0 |
| 2 | R1243zf | 4,0 | 0,8 |
| 3 | R1336mzz(E) | 3,8 | 1,1 |
| 4 | R32 | 3,8 | 0,7 |
| 5 | R125 | 3,5 | 2,7 |
| 6 | R143a | 2,6 | 1,7 |
| 7 | R161 | 1,7 | 1,3 |
| 8 | R134a | 1,3 | 3,6 |
| 9 | R218 | 1,3 | 21,1 |
| 10 | HFE143m | 1,3 | 4,5 |

### COP, T_evap_C = 5

| Conjunto | Fluidos | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| COP | 33 | 2,5 / 0,5 | 5,1 / 3,1 | 18,4 / 13,5 | 15 / 3 | 6 / 3 |

| # | Fluido | Error modelo (%) | Error SPT (%) | Modelo / referencia | Nota |
|---|---|---|---|---|---|
| 1 | R218 | 18,4 | 1,5 | 3,099 / 3,797 | subestima |
| 2 | R1123 | 10,9 | 13,5 | 4,537 / 4,091 | sobreestima; SPT también falla |
| 3 | R227EA | 6,3 | 0,6 | 4,284 / 4,573 | subestima |
| 4 | n-Propane | 5,2 | 0,1 | 4,573 / 4,822 | subestima |
| 5 | Propylene | 5,0 | 0,0 | 4,560 / 4,801 | subestima |
| 6 | R115 | 4,4 | 0,4 | 4,129 / 4,317 | subestima |
| 7 | R236FA | 3,9 | 0,7 | 4,703 / 4,895 | subestima |
| 8 | R1234yf | 3,5 | 0,5 | 4,515 / 4,679 | subestima |
| 9 | R1234ze(E) | 3,4 | 0,6 | 4,722 / 4,888 | subestima |
| 10 | R236EA | 3,3 | 0,2 | 4,798 / 4,965 | subestima |

| # | Fluido (peores de SPT) | Error SPT (%) | Error modelo (%) |
|---|---|---|---|
| 1 | R1123 | 13,5 | 10,9 |
| 2 | R32 | 3,4 | 0,3 |
| 3 | R125 | 3,4 | 0,7 |
| 4 | R1243zf | 3,2 | 0,4 |
| 5 | R143a | 2,5 | 0,8 |
| 6 | R1336mzz(E) | 2,4 | 1,0 |
| 7 | R218 | 1,5 | 18,4 |
| 8 | R161 | 1,4 | 0,9 |
| 9 | R134a | 1,1 | 2,5 |
| 10 | HFE143m | 1,1 | 3,2 |

### VCC_kJ_m3, T_evap_C = -10

| Conjunto | Fluidos | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| VCC_kJ_m3 | 33 | 7,0 / 1,6 | 21,0 / 5,0 | 27,1 / 17,4 | 64 / 12 | 30 / 6 |

| # | Fluido | Error modelo (%) | Error SPT (%) | Modelo / referencia | Nota |
|---|---|---|---|---|---|
| 1 | R1130(E) | 27,1 | 5,1 | 74,094 / 101,594 | subestima; SPT también falla |
| 2 | R218 | 22,6 | 4,7 | 833,412 / 1077,094 | subestima |
| 3 | R1243zf | 22,4 | 17,4 | 926,815 / 1194,232 | subestima; SPT también falla |
| 4 | R1123 | 22,3 | 17,0 | 2790,205 / 3589,895 | subestima; SPT también falla |
| 5 | R227EA | 15,7 | 5,2 | 655,527 / 777,183 | subestima; SPT también falla |
| 6 | R125 | 15,2 | 4,4 | 1887,733 / 2227,114 | subestima |
| 7 | R236FA | 14,4 | 4,7 | 443,124 / 517,685 | subestima |
| 8 | R1234ze(E) | 12,2 | 2,5 | 872,624 / 993,709 | subestima |
| 9 | R115 | 12,0 | 0,4 | 1297,691 / 1474,757 | subestima |
| 10 | R134a | 11,1 | 4,2 | 1216,489 / 1368,164 | subestima |

| # | Fluido (peores de SPT) | Error SPT (%) | Error modelo (%) |
|---|---|---|---|
| 1 | R1243zf | 17,4 | 22,4 |
| 2 | R1123 | 17,0 | 22,3 |
| 3 | R227EA | 5,2 | 15,7 |
| 4 | R1130(E) | 5,1 | 27,1 |
| 5 | R236FA | 4,7 | 14,4 |
| 6 | R218 | 4,7 | 22,6 |
| 7 | R125 | 4,4 | 15,2 |
| 8 | R1336mzz(E) | 4,3 | 3,7 |
| 9 | R134a | 4,2 | 11,1 |
| 10 | R32 | 3,9 | 7,0 |

### VCC_kJ_m3, T_evap_C = 5

| Conjunto | Fluidos | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| VCC_kJ_m3 | 33 | 7,5 / 1,5 | 17,7 / 6,7 | 26,0 / 16,8 | 61 / 24 | 30 / 6 |

| # | Fluido | Error modelo (%) | Error SPT (%) | Modelo / referencia | Nota |
|---|---|---|---|---|---|
| 1 | R1130(E) | 26,0 | 3,2 | 157,801 / 213,138 | subestima |
| 2 | R1123 | 23,2 | 16,8 | 4618,745 / 6010,930 | subestima; SPT también falla |
| 3 | R1243zf | 20,4 | 16,3 | 1692,535 / 2126,575 | subestima; SPT también falla |
| 4 | R218 | 17,9 | 5,2 | 1791,061 / 2180,941 | subestima; SPT también falla |
| 5 | R125 | 16,8 | 5,7 | 3312,951 / 3982,721 | subestima; SPT también falla |
| 6 | R227EA | 13,7 | 6,9 | 1319,786 / 1528,727 | subestima; SPT también falla |
| 7 | R236FA | 13,6 | 6,9 | 894,898 / 1035,193 | subestima; SPT también falla |
| 8 | R1234ze(E) | 13,4 | 3,8 | 1598,355 / 1845,995 | subestima |
| 9 | R134a | 12,4 | 5,9 | 2178,410 / 2485,397 | subestima; SPT también falla |
| 10 | R115 | 11,3 | 0,1 | 2376,274 / 2678,583 | subestima |

| # | Fluido (peores de SPT) | Error SPT (%) | Error modelo (%) |
|---|---|---|---|
| 1 | R1123 | 16,8 | 23,2 |
| 2 | R1243zf | 16,3 | 20,4 |
| 3 | R236FA | 6,9 | 13,6 |
| 4 | R227EA | 6,9 | 13,7 |
| 5 | R134a | 5,9 | 12,4 |
| 6 | R125 | 5,7 | 16,8 |
| 7 | R32 | 5,3 | 9,1 |
| 8 | R218 | 5,2 | 17,9 |
| 9 | R1234ze(E) | 3,8 | 13,4 |
| 10 | R236EA | 3,8 | 9,8 |

### Elección del mejor refrigerante (aciertos y fallos)

| T de evaporación (°C) | Métrica | Conjunto | Mejor según la referencia | Modelo (ensamble) | SPT | Semillas que aciertan |
|---|---|---|---|---|---|---|
| -10 | COP | todos | R1130(E) | acierta | acierta | 3 de 3 |
| -10 | COP | 7 pedidos | R152A | acierta | acierta | 3 de 3 |
| -10 | VCC_kJ_m3 | todos | R32 | acierta | acierta | 3 de 3 |
| -10 | VCC_kJ_m3 | 7 pedidos | R32 | acierta | acierta | 3 de 3 |
| 5 | COP | todos | R1130(E) | acierta | acierta | 3 de 3 |
| 5 | COP | 7 pedidos | R152A | acierta | acierta | 3 de 3 |
| 5 | VCC_kJ_m3 | todos | R32 | acierta | acierta | 3 de 3 |
| 5 | VCC_kJ_m3 | 7 pedidos | R32 | acierta | acierta | 3 de 3 |

Aciertos del modelo (ensamble) 8 de 8, de SPT 8 de 8.

## D. Caso ORC V1

Eficiencia térmica y trabajo neto por kg de salmuera del ensamble frente a CoolProp. Evaluación de la V1 ya hecha, descriptiva. Los aciertos del mejor fluido están en CASO_ORC.md (el modelo no acierta en ninguna de las 3 fuentes y SPT en una).

### eta_pct, T_src_C = 120

| Conjunto | Fluidos | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| eta_pct | 29 | 1,2 / 0,4 | 5,6 / 3,3 | 15,2 / 11,4 | 10 / 7 | 10 / 7 |

| # | Fluido | Error modelo (%) | Error SPT (%) | Modelo / referencia | Nota |
|---|---|---|---|---|---|
| 1 | R227EA | 15,2 | 11,4 | 7,433 / 8,764 | subestima; SPT también falla |
| 2 | R134a | 13,0 | 10,8 | 7,840 / 9,014 | subestima; SPT también falla |
| 3 | n-Propane | 11,0 | 2,9 | 7,413 / 8,329 | subestima |
| 4 | R1234ze(E) | 4,3 | 0,1 | 7,702 / 8,045 | subestima |
| 5 | R1336mzz(Z) | 3,9 | 0,0 | 8,357 / 8,042 | sobreestima |
| 6 | R1234yf | 3,9 | 5,0 | 7,744 / 8,054 | subestima |
| 7 | R236FA | 3,2 | 0,9 | 7,701 / 7,958 | subestima |
| 8 | IsoButene | 2,5 | 0,5 | 7,986 / 8,189 | subestima |
| 9 | R236EA | 2,2 | 0,1 | 7,793 / 7,973 | subestima |
| 10 | R1224YDZ | 2,2 | 1,2 | 8,023 / 8,205 | subestima |

| # | Fluido (peores de SPT) | Error SPT (%) | Error modelo (%) |
|---|---|---|---|
| 1 | R227EA | 11,4 | 15,2 |
| 2 | R134a | 10,8 | 13,0 |
| 3 | R1234yf | 5,0 | 3,9 |
| 4 | n-Propane | 2,9 | 11,0 |
| 5 | n-Butane | 1,8 | 2,1 |
| 6 | 1-Butene | 1,6 | 0,7 |
| 7 | R245fa | 1,6 | 1,7 |
| 8 | R1224YDZ | 1,2 | 2,2 |
| 9 | Novec649 | 1,0 | 1,2 |
| 10 | MM | 0,9 | 0,6 |

### eta_pct, T_src_C = 150

| Conjunto | Fluidos | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| eta_pct | 29 | 1,9 / 1,1 | 6,1 / 6,4 | 15,4 / 9,2 | 21 / 14 | 3 / 0 |

| # | Fluido | Error modelo (%) | Error SPT (%) | Modelo / referencia | Nota |
|---|---|---|---|---|---|
| 1 | R236FA | 15,4 | 9,2 | 9,650 / 11,407 | subestima; SPT también falla |
| 2 | R1336mzz(E) | 7,6 | 2,2 | 9,846 / 10,655 | subestima |
| 3 | R236EA | 6,6 | 1,7 | 9,734 / 10,418 | subestima |
| 4 | R1234yf | 6,0 | 5,0 | 8,536 / 8,054 | sobreestima |
| 5 | R152A | 6,0 | 6,9 | 9,999 / 10,635 | subestima; SPT también falla |
| 6 | n-Propane | 5,5 | 2,9 | 7,874 / 8,329 | subestima |
| 7 | R227EA | 4,3 | 3,6 | 8,383 / 8,764 | subestima |
| 8 | R1224YDZ | 3,5 | 0,2 | 10,147 / 10,514 | subestima |
| 9 | R1233zd(E) | 2,9 | 1,1 | 10,370 / 10,683 | subestima |
| 10 | R134a | 2,6 | 8,4 | 9,248 / 9,014 | sobreestima; SPT también falla |

| # | Fluido (peores de SPT) | Error SPT (%) | Error modelo (%) |
|---|---|---|---|
| 1 | R236FA | 9,2 | 15,4 |
| 2 | R134a | 8,4 | 2,6 |
| 3 | R152A | 6,9 | 6,0 |
| 4 | R1234ze(E) | 6,2 | 1,9 |
| 5 | R1234yf | 5,0 | 6,0 |
| 6 | R227EA | 3,6 | 4,3 |
| 7 | n-Propane | 2,9 | 5,5 |
| 8 | MM | 2,2 | 0,4 |
| 9 | R1336mzz(E) | 2,2 | 7,6 |
| 10 | Novec649 | 2,1 | 0,5 |

### eta_pct, T_src_C = 180

| Conjunto | Fluidos | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| eta_pct | 29 | 4,3 / 2,9 | 14,0 / 9,6 | 17,6 / 11,8 | 48 / 31 | 21 / 10 |

| # | Fluido | Error modelo (%) | Error SPT (%) | Modelo / referencia | Nota |
|---|---|---|---|---|---|
| 1 | R1224YDZ | 17,6 | 11,8 | 11,885 / 14,430 | subestima; SPT también falla |
| 2 | trans-2-Butene | 14,7 | 11,4 | 12,546 / 14,713 | subestima; SPT también falla |
| 3 | R1234ze(Z) | 14,0 | 9,2 | 12,318 / 14,326 | subestima; SPT también falla |
| 4 | R245fa | 14,0 | 11,5 | 12,334 / 14,341 | subestima; SPT también falla |
| 5 | n-Butane | 12,9 | 7,3 | 12,367 / 14,194 | subestima; SPT también falla |
| 6 | 1-Butene | 11,0 | 2,8 | 12,248 / 13,766 | subestima |
| 7 | R236EA | 8,2 | 2,5 | 11,746 / 12,797 | subestima |
| 8 | IsoButene | 7,5 | 3,6 | 12,561 / 13,580 | subestima |
| 9 | R1234yf | 6,0 | 5,0 | 8,536 / 8,054 | sobreestima |
| 10 | R1233zd(E) | 5,7 | 1,3 | 12,269 / 13,010 | subestima |

| # | Fluido (peores de SPT) | Error SPT (%) | Error modelo (%) |
|---|---|---|---|
| 1 | R1224YDZ | 11,8 | 17,6 |
| 2 | R245fa | 11,5 | 14,0 |
| 3 | trans-2-Butene | 11,4 | 14,7 |
| 4 | R1234ze(Z) | 9,2 | 14,0 |
| 5 | R134a | 8,4 | 2,6 |
| 6 | n-Butane | 7,3 | 12,9 |
| 7 | R152A | 6,9 | 0,7 |
| 8 | R1234ze(E) | 6,2 | 5,1 |
| 9 | R1336mzz(E) | 6,2 | 1,6 |
| 10 | R1234yf | 5,0 | 6,0 |

### W_kJ_kg_salmuera, T_src_C = 120

| Conjunto | Fluidos | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| W_kJ_kg_salmuera | 29 | 3,5 / 0,7 | 7,7 / 4,9 | 16,7 / 11,9 | 28 / 10 | 3 / 3 |

| # | Fluido | Error modelo (%) | Error SPT (%) | Modelo / referencia | Nota |
|---|---|---|---|---|---|
| 1 | R1234yf | 16,7 | 11,9 | 19,372 / 23,248 | subestima; SPT también falla |
| 2 | R152A | 9,4 | 1,4 | 19,739 / 18,043 | sobreestima |
| 3 | R134a | 8,1 | 5,1 | 21,219 / 19,631 | sobreestima; SPT también falla |
| 4 | Novec649 | 7,5 | 1,3 | 19,940 / 18,540 | sobreestima |
| 5 | R236FA | 6,9 | 2,3 | 20,114 / 18,821 | sobreestima |
| 6 | R1234ze(Z) | 6,6 | 0,9 | 19,018 / 17,838 | sobreestima |
| 7 | R1336mzz(Z) | 6,3 | 1,1 | 19,159 / 18,029 | sobreestima |
| 8 | IsoButane | 5,6 | 0,6 | 19,242 / 18,213 | sobreestima |
| 9 | 1-Butene | 4,7 | 0,4 | 18,634 / 17,806 | sobreestima |
| 10 | R245fa | 4,6 | 1,1 | 18,874 / 18,042 | sobreestima |

| # | Fluido (peores de SPT) | Error SPT (%) | Error modelo (%) |
|---|---|---|---|
| 1 | R1234yf | 11,9 | 16,7 |
| 2 | R227EA | 8,2 | 1,9 |
| 3 | R134a | 5,1 | 8,1 |
| 4 | n-Propane | 4,9 | 3,3 |
| 5 | R1336mzz(E) | 2,9 | 2,2 |
| 6 | R236FA | 2,3 | 6,9 |
| 7 | R1234ze(E) | 2,1 | 1,8 |
| 8 | R152A | 1,4 | 9,4 |
| 9 | Novec649 | 1,3 | 7,5 |
| 10 | R236EA | 1,2 | 4,0 |

### W_kJ_kg_salmuera, T_src_C = 150

| Conjunto | Fluidos | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| W_kJ_kg_salmuera | 29 | 5,5 / 1,6 | 15,8 / 7,0 | 20,3 / 18,3 | 59 / 14 | 24 / 7 |

| # | Fluido | Error modelo (%) | Error SPT (%) | Modelo / referencia | Nota |
|---|---|---|---|---|---|
| 1 | IsoButane | 20,3 | 1,6 | 44,608 / 37,094 | sobreestima |
| 2 | 1-Butene | 17,0 | 0,6 | 41,153 / 35,178 | sobreestima |
| 3 | R1234ze(Z) | 16,0 | 2,0 | 40,707 / 35,093 | sobreestima |
| 4 | R1234ze(E) | 15,8 | 8,4 | 38,438 / 45,647 | subestima; SPT también falla |
| 5 | R1336mzz(Z) | 15,8 | 1,9 | 40,779 / 35,217 | sobreestima |
| 6 | R152A | 13,8 | 18,3 | 39,116 / 45,357 | subestima; SPT también falla |
| 7 | Novec649 | 12,3 | 2,1 | 41,147 / 36,652 | sobreestima |
| 8 | R134a | 9,6 | 2,4 | 37,632 / 41,645 | subestima |
| 9 | R236FA | 9,0 | 16,9 | 40,883 / 44,933 | subestima; SPT también falla |
| 10 | R245fa | 8,7 | 2,1 | 38,672 / 35,588 | sobreestima |

| # | Fluido (peores de SPT) | Error SPT (%) | Error modelo (%) |
|---|---|---|---|
| 1 | R152A | 18,3 | 13,8 |
| 2 | R236FA | 16,9 | 9,0 |
| 3 | R1234ze(E) | 8,4 | 15,8 |
| 4 | R1336mzz(E) | 6,7 | 1,3 |
| 5 | R1234yf | 5,0 | 6,0 |
| 6 | R227EA | 3,6 | 4,3 |
| 7 | n-Propane | 2,9 | 5,5 |
| 8 | R236EA | 2,7 | 2,9 |
| 9 | R134a | 2,4 | 9,6 |
| 10 | R1224YDZ | 2,2 | 3,1 |

### W_kJ_kg_salmuera, T_src_C = 180

| Conjunto | Fluidos | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| W_kJ_kg_salmuera | 29 | 5,1 / 3,6 | 11,2 / 12,2 | 18,6 / 16,7 | 52 / 34 | 14 / 17 |

| # | Fluido | Error modelo (%) | Error SPT (%) | Modelo / referencia | Nota |
|---|---|---|---|---|---|
| 1 | R1336mzz(Z) | 18,6 | 3,4 | 71,414 / 60,232 | sobreestima |
| 2 | 1-Butene | 14,1 | 12,1 | 65,832 / 76,629 | subestima; SPT también falla |
| 3 | R365MFC | 13,4 | 1,3 | 66,038 / 58,228 | sobreestima |
| 4 | IsoButene | 10,7 | 16,7 | 69,783 / 78,134 | subestima; SPT también falla |
| 5 | R236EA | 8,4 | 8,4 | 68,934 / 75,247 | subestima; SPT también falla |
| 6 | Isopentane | 7,6 | 0,7 | 62,173 / 57,762 | sobreestima |
| 7 | n-Pentane | 6,9 | 0,8 | 60,754 / 56,824 | sobreestima |
| 8 | Isohexane | 6,4 | 0,8 | 59,564 / 55,960 | sobreestima |
| 9 | R1234ze(Z) | 6,1 | 16,1 | 65,935 / 70,214 | subestima; SPT también falla |
| 10 | R1234yf | 6,0 | 5,0 | 50,194 / 47,358 | sobreestima |

| # | Fluido (peores de SPT) | Error SPT (%) | Error modelo (%) |
|---|---|---|---|
| 1 | IsoButene | 16,7 | 10,7 |
| 2 | R1234ze(Z) | 16,1 | 6,1 |
| 3 | R245fa | 12,6 | 0,5 |
| 4 | 1-Butene | 12,1 | 14,1 |
| 5 | n-Butane | 11,4 | 2,9 |
| 6 | R134a | 8,4 | 2,6 |
| 7 | R236EA | 8,4 | 8,4 |
| 8 | R1224YDZ | 7,3 | 3,5 |
| 9 | R152A | 6,9 | 1,0 |
| 10 | R1234ze(E) | 6,2 | 5,1 |

