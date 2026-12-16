# Auditoría de fuga del resultado principal (etapa 5, 5 folds, compuestos nuevos)

Generado por `auditoria_fuga.py` (solo lectura, no entrena nada). Archivos `auditoria_fuga.csv` (tabla) y `auditoria_fuga_detalle.csv` (compuesto por compuesto).

Qué se cuenta. Para cada fold se rehace la partición de realft5.py y los filtros de modeB.py y modeB_tb.py en modo +Tb. Un compuesto de prueba tiene fuga "exacta" si la MISMA molécula (InChIKey completo) está en una fuente de entrenamiento, y fuga por "estereoisómero" si está otra molécula con los mismos 14 primeros caracteres del InChIKey (mismo esqueleto). La GNN no ve estereoquímica, así que para ella un estereoisómero es la misma molécula. Los 14 caracteres también agrupan isotopólogos (por ejemplo metanol deuterado con metanol).

"Evaluados" son los compuestos de prueba con Tb en Yaws, que son los que entran en la comparación del modo +Tb (calib.py).

## Tabla por fold (evaluados)

| Fold | Compuestos evaluados | Densidad, Cp, w exacta / estereo | Presión de vapor exacta / estereo | Tb de Yaws exacta / estereo | Pool de la GNN exacta / estereo | CoolProp exacta / estereo | Con alguna fuga | % |
|---|---|---|---|---|---|---|---|---|
| 0 | 157 | 0 / 4 | 0 / 6 | 0 / 12 | 7 / 11 | 1 / 1 | 19 | 12.1 |
| 1 | 157 | 0 / 4 | 0 / 2 | 0 / 8 | 5 / 5 | 0 / 0 | 12 | 7.6 |
| 2 | 154 | 0 / 4 | 0 / 5 | 0 / 10 | 7 / 6 | 0 / 1 | 18 | 11.7 |
| 3 | 151 | 0 / 7 | 0 / 6 | 0 / 17 | 7 / 7 | 0 / 2 | 22 | 14.6 |
| 4 | 155 | 0 / 3 | 0 / 2 | 0 / 9 | 10 / 9 | 0 / 0 | 17 | 11.0 |
| Total | 774 | 0 / 22 | 0 / 21 | 0 / 56 | 36 / 38 | 1 / 4 | 88 | 11.4 |

## Tabla por fold (todos los compuestos de prueba, con o sin Tb)

| Fold | Compuestos | Con alguna fuga | % |
|---|---|---|---|
| 0 | 183 | 22 | 12.0 |
| 1 | 183 | 14 | 7.7 |
| 2 | 183 | 20 | 10.9 |
| 3 | 183 | 24 | 13.1 |
| 4 | 183 | 22 | 12.0 |
| Total | 915 | 102 | 11.1 |

## Qué significa

- Sí hay fuga en la etapa 5. De 774 compuestos evaluados (sumando los 5 folds), 88 (11.4 %) tenían la misma molécula o un estereoisómero en el entrenamiento.
- La fuga más seria es la del pool de constantes críticas de la GNN. Ese pool se filtra por número CAS, y cuando el CAS falta o está escrito distinto la misma molécula se queda. Pasa en 36 compuestos evaluados (por ejemplo 1‑pentanol, 2‑butanol, 1‑decanol, o‑dibromobenceno). En esos casos la GNN aprendió las constantes críticas reales del compuesto de prueba.
- Le siguen los estereoisómeros en Tb de Yaws, en presión de vapor y en densidad/Cp/w (por ejemplo limoneno R, S y racémico repartidos en folds distintos, α‑pineno, carvona, 1‑feniletanol, epiclorhidrina).
- Dos compuestos de prueba están en CoolProp con el mismo InChIKey aunque thermoml_support.pkl los marca como fuera de CoolProp (perfluorobutano en el fold 0 y R1233zd(E) en el fold 4, este último sin Tb). La red de Helmholtz se preentrenó con sus tablas.
- No se reentrenó nada en esta fase. El efecto sobre las cifras de la etapa 5 se mide reevaluando los modelos existentes de los folds 0 a 4 sin los compuestos con fuga (trabajo `f1b` de la cola) y, más adelante, reentrenando la etapa 5 con los folds agrupados por 14 caracteres.

## Antes y después de sacar los compuestos con fuga (Fase 1b, terminada el 04/12/2026)

Se reevaluaron los modelos de octubre de los folds 0 a 4 (decomp_dec_f0..f4.pt, sin reentrenar) con calib.py y spt_tb.py, y luego `analisis_etapa5_fuga.py` calculó las cifras con distintos conjuntos de compuestos (archivo `etapa5_fuga.csv`). Métrica igual que en 03_resultados.md (mediana por compuesto del error relativo absoluto y luego mediana entre compuestos). Una semilla por fold, como en la etapa 5 original. El p es de Wilcoxon pareada por compuesto entre nuestro modelo + Tb y SPT + Tb, sin corrección.

| Propiedad | Conjunto | Compuestos | Nuestro modelo + Tb (%) | SPT + Tb (%) | Gana nuestro (%) | p Wilcoxon |
|---|---|---|---|---|---|---|
| Presión de vapor | antes, todos (como en 03_resultados) | 422 | 4.73 | 4.83 | 55 | 0.12 |
| Presión de vapor | sin fuga exacta | 396 | 4.94 | 5.12 | 55 | 0.14 |
| Presión de vapor | después, sin ninguna fuga | 370 | 4.67 | 4.86 | 55 | 0.11 |
| Presión de vapor | sin ninguna fuga, agrupado por 14 caracteres | 369 | 4.69 | 4.89 | 56 | 0.10 |
| Presión de vapor | solo los compuestos con fuga | 52 | 4.98 | 4.68 | 50 | 0.87 |
| Densidad | antes, todos | 669 | 1.56 | 2.57 | 62 | 3e-08 |
| Densidad | sin fuga exacta | 640 | 1.57 | 2.68 | 62 | 9.1e-08 |
| Densidad | después, sin ninguna fuga | 601 | 1.57 | 2.58 | 61 | 7.9e-07 |
| Densidad | sin ninguna fuga, agrupado por 14 caracteres | 600 | 1.57 | 2.58 | 61 | 6.6e-07 |
| Densidad | solo los compuestos con fuga | 68 | 1.44 | 2.47 | 65 | 0.0057 |
| Cp | antes, todos | 285 | 4.38 | 4.97 | 55 | 0.00072 |
| Cp | sin fuga exacta | 263 | 4.33 | 4.78 | 54 | 0.00088 |
| Cp | después, sin ninguna fuga | 241 | 4.08 | 4.97 | 56 | 0.00017 |
| Cp | sin ninguna fuga, agrupado por 14 caracteres | 241 | 4.08 | 4.97 | 56 | 0.00017 |
| Cp | solo los compuestos con fuga | 44 | 5.66 | 4.67 | 48 | 0.86 |
| Velocidad del sonido | antes, todos | 342 | 3.55 | 12.43 | 79 | 1.8e-26 |
| Velocidad del sonido | sin fuga exacta | 325 | 3.56 | 12.50 | 79 | 9.8e-25 |
| Velocidad del sonido | después, sin ninguna fuga | 313 | 3.48 | 12.52 | 81 | 8.4e-25 |
| Velocidad del sonido | sin ninguna fuga, agrupado por 14 caracteres | 313 | 3.48 | 12.52 | 81 | 8.4e-25 |
| Velocidad del sonido | solo los compuestos con fuga | 29 | 4.29 | 9.24 | 66 | 0.0092 |

### Lectura

- Sacar los compuestos con fuga no cambia las conclusiones de la etapa 5. Densidad, Cp y velocidad del sonido siguen ganando frente a SPT + Tb con p muy pequeños, y la presión de vapor sigue empatada (p alrededor de 0,1). Los errores de nuestro modelo se mueven 0,1 puntos o menos (en Cp baja de 4,38 % a 4,08 %).
- Los compuestos con fuga no tenían errores más bajos que el resto. En presión de vapor (4,98 %) y Cp (5,66 %) tenían errores más altos. La fuga no infló el resultado.
- Este análisis no necesita reentrenar, porque los compuestos que quedan no estaban en ninguna fuente de entrenamiento (eso es lo que mide la auditoría). Igual se reentrenará la etapa 5 con folds agrupados por esqueleto (trabajos e5g de la cola), como pide la Fase 6, y se informará aparte.
- Límite. Es una sola semilla por fold. Sin varias semillas no se puede comprobar el criterio de variabilidad entre semillas.
