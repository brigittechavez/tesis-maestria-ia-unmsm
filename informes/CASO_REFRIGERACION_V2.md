# Caso de refrigeración, V2 (cierre de la segunda iteración de diseño)

Documento armado el 05/12/2026 con armar_caso_refrig_v2.py, según PREREGISTRO_REFRIGERACION_V2.md (hash en BITACORA.md V45). Las tablas salen de los archivos de la V1, de colas_error.py y de la validación de M4, sin cifras copiadas a mano.

## Resultado en una línea

Ninguna de las cuatro mejoras probadas pasó su regla de aceptación, así que la configuración final es la V1 (modelo común de los casos, 3 semillas, calibrado con +Tb). Por eso la V2 es igual a la V1. El modelo pierde frente a SPT‑PC‑SAFT + Tb en las 7 métricas del ciclo, pero elige el mismo mejor refrigerante que la referencia en los 8 casos.

## Por qué la V2 es igual a la V1

La regla de esta iteración, fijada antes de empezar, era desarrollar las mejoras solo en un conjunto de validación (127 moléculas halogenadas de ThermoML y, para M4, 11 halogenados de CoolProp excluidos del entrenamiento), elegir la configuración final y correr los refrigerantes una sola vez. M1, M2, M3 y M4 no pasaron su regla (tabla más abajo). Con la configuración +Tb, refrig_modelo_v2.py es idéntico a refrig_modelo.py (mismo modelo, misma calibración, mismo solucionador), y la regla de raíz líquida solo actúa al entrenar, igual que en la V1. Correr de nuevo los refrigerantes daría las mismas cifras, así que la corrida única es la del 04/12 (PREREGISTRO_REFRIGERACION.md) y no se calculó nada nuevo.

## V1 y V2 lado a lado

Ciclo simple, evaporación a −10 y 5 °C, condensación a 40 °C, compresor isentrópico 0,75. Error frente a la ecuación de referencia de CoolProp, mediana entre 33 fluidos, ensamble de 3 semillas.

| Métrica | V1, modelo (%) | V1, SPT + Tb (%) | V2, modelo (%) | V2, SPT + Tb (%) | Lectura |
|---|---|---|---|---|---|
| COP a −10 °C | 3,57 | 0,50 | 3,57 | 0,50 | pierde |
| COP a 5 °C | 2,54 | 0,49 | 2,54 | 0,49 | pierde |
| Capacidad volumétrica a −10 °C | 6,97 | 1,55 | 6,97 | 1,55 | pierde |
| Capacidad volumétrica a 5 °C | 7,50 | 1,54 | 7,50 | 1,54 | pierde |
| Presión de evaporación a −10 °C | 2,44 | 1,13 | 2,44 | 1,13 | pierde |
| Presión de evaporación a 5 °C | 2,00 | 1,18 | 2,00 | 1,18 | pierde |
| Presión de condensación a 40 °C | 6,15 | 2,45 | 6,15 | 2,45 | pierde |

## Cola de errores (modelo / SPT + Tb)

| Métrica | Fluidos | Mediana (%) modelo / SPT | Percentil 90 | Máximo | % con error > 5 % | % con error > 10 % |
|---|---|---|---|---|---|---|
| COP a -10 °C | 33 | 3,6 / 0,5 | 7,0 / 3,7 | 21,1 / 14,7 | 24 / 3 | 6 / 3 |
| COP a 5 °C | 33 | 2,5 / 0,5 | 5,1 / 3,1 | 18,4 / 13,5 | 15 / 3 | 6 / 3 |
| Capacidad volumétrica a -10 °C | 33 | 7,0 / 1,6 | 21,0 / 5,0 | 27,1 / 17,4 | 64 / 12 | 30 / 6 |
| Capacidad volumétrica a 5 °C | 33 | 7,5 / 1,5 | 17,7 / 6,7 | 26,0 / 16,8 | 61 / 24 | 30 / 6 |

Los 10 peores fluidos en COP a −10 °C (los de 5 °C están en COLAS_ERROR.md, sección C).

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

Los 10 peores de SPT con el mismo criterio.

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

Los 10 peores fluidos en capacidad volumétrica a −10 °C.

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

Los 10 peores de SPT con el mismo criterio.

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

La mediana esconde que el modelo tiene una cola más pesada que SPT. En capacidad volumétrica, 3 de cada 10 fluidos tienen más de 10 % de error con el modelo y menos de 1 de cada 10 con SPT. Los peores casos subestiman siempre, que es lo esperable si el modelo da una entalpía de vaporización baja y un vapor demasiado denso (diagnóstico D1).

## Elección del mejor refrigerante (aciertos y fallos)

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

El modelo acierta en los 8 casos, con el ensamble y con cada semilla, igual que SPT. Para el uso práctico de elegir un refrigerante, el orden importa más que el valor absoluto, y ahí el modelo funciona. Para dimensionar un equipo, el error de capacidad volumétrica (7 % en la mediana y hasta 27 %) sí es una limitación.

## Lo que se probó en la iteración

| Mejora | Qué cambiaba | Resultado en la validación | Decisión |
|---|---|---|---|
| M1 | calibrar con Tb y el factor acéntrico tabulado | empeora la presión de vapor (9,1 frente a 4,5 %), Cp y la entalpía de vaporización | no pasa |
| M2 | calibrar con Tb y una presión de vapor medida cerca de Tr 0,8 | mejora la presión de vapor (3,4 frente a 4,5 %), pero empeora la velocidad del sonido (4,5 frente a 4,1 %, las 3 semillas peor) y no mejora la entalpía de vaporización | no pasa |
| M3 | reentrenar con más peso a la presión de vapor a Tr alto | mejora Cp, empeora la entalpía de vaporización (4,6 frente a 3,4 %) y la densidad | no pasa |
| M4 | reentrenar con más peso a la fase vapor | la principal (densidad del vapor saturado) no baja en las 3 semillas | no pasa |

M4 merece un comentario aparte. Frente a su control, y en 11 halogenados de CoolProp que no vio, M4 corrigió casi por completo la no idealidad del vapor, que era la causa del error del ciclo según D1. Las cifras son control / M4, con los signos de M4 menos el control en cada semilla.

| Métrica de validación | Control / M4 (%) |
|---|---|
| Densidad del vapor saturado, CoolProp (principal) | 4,03 / 3,58 (+--) |
| Z del vapor saturado, CoolProp | 6,17 / 1,19 (---) |
| Entalpía de vaporización, CoolProp | 10,59 / 4,32 (---) |
| Velocidad del sonido del vapor, CoolProp | 5,29 / 1,06 (---) |
| Entalpía de vaporización, 127 moléculas (CRC) | 4,12 / 2,26 (---) |
| Cp, 127 moléculas | 7,30 / 5,14 (---) |
| Velocidad del sonido, 127 moléculas | 2,96 / 2,37 (+++) |
| Densidad, 127 moléculas | 4,86 / 4,62 (-++) |

La métrica principal casi no se movió porque en el control dos errores se compensaban (Z del vapor 6 % baja y presión de vapor 4 % baja). M4 quitó los dos sesgos, pero un fluido quedó peor. Elegir la densidad del vapor como métrica principal fue un error de diseño mío. La Z del vapor o la entalpía de vaporización habrían medido mejor la causa. La regla no se cambió después de ver el resultado, así que M4 no se usa en esta iteración. Además, la velocidad del sonido de las 127 moléculas salió algo peor en cada semilla de M4, aunque no en el ensamble ni con significancia. Adoptar M4 queda como trabajo futuro, con su propia validación preregistrada y los refrigerantes todavía sin usar para desarrollar.

## Limitaciones

- Fase vapor. El vapor saturado del modelo sale demasiado denso y su entalpía de vaporización baja, y de ahí vienen casi todos los errores del ciclo.
- Presión de vapor de compuestos muy polares. En las familias, los peores errores del modelo están en amidas y lactonas (formamida hasta 1943 %). Esto no afecta a los refrigerantes, pero limita el modelo fuera de ellos.
- Segundo coeficiente virial. La red recibe log δ como entrada y el entrenamiento solo ve δ ≥ 0,005, así que el límite δ → 0 no está bien definido en el modelo.
- Comparación con SPT. Es probable que SPT‑PC‑SAFT se haya entrenado con datos de estos mismos refrigerantes (su archivo de parámetros incluye los 34, diagnóstico D3), mientras que nuestro modelo no vio ninguno. La comparación probablemente favorece a SPT.
