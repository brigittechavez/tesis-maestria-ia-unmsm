# Preregistro de la prueba final de terpenos (Fase 4) y del caso del aceite de limón (Fase 5)

Escrito el 04/12/2026 hacia las 4 y 20 de la madrugada, antes de entrenar las semillas nuevas y antes de calcular cualquier modo con un dato (+1 densidad, +1 presión de vapor) en terpenos. Su hash SHA‑256 se guarda en BITACORA.md. La prueba se corre una sola vez. Si aparece un error de código (no un mal resultado), se corrige, se vuelve a correr y se informan las dos corridas. Toda desviación se informa.

## Qué ya se vio de terpenos antes de este documento
- La prueba de terpenos escondidos con 3 semillas (0, 1 y 2, folds 9, 10 y 11), solo en el modo +Tb, en RESULTADOS_TERPENOS.md.
- Su reevaluación con la corrección de raíz líquida (Fase 2) y la tabla de terpenos de la Fase 6 parcial.
- Los modos con un dato solo se probaron en el fold 0 de ThermoML (no terpenos), en la Fase 3.
Por eso el resultado principal usa semillas NUEVAS, cuyos modelos nadie ha visto, y las semillas 0 a 2 se usan solo como resultado secundario.

## Modelo
- Familia escondida FAM=terpenos (54 compuestos de families.csv, excluidos con sus estereoisómeros, por los 14 primeros caracteres del InChIKey, de densidad/Cp/w, presión de vapor, Tb de Yaws y el pool de constantes críticas de la GNN). La exclusión se comprueba con `verificar_fuga.py` antes de analizar y en los registros de cada semilla (pool GNN 6137 compuestos, Yaws 11 495).
- Red afinada. La misma de las semillas 0 a 2 (`realft_net_f9.pt`, copiada a los folds 12, 13 y 14; el afinado no depende de la semilla).
- Modelo de punta a punta. `modeB_decomp.py F 3000` con TB=1 WTB=10 EMB=1 PSAT=1 ASSOC=1 WPS=25 TAG=dec SKIPDIAG=1.
- Semillas del resultado principal. SEED = 3, 4 y 5 en los folds 12, 13 y 14.
- Evaluación con la raíz líquida corregida (RAIZ_LIQ=mayor), por lo encontrado en la Fase 2. El entrenamiento corre SIN esa variable (como todas las corridas anteriores, para no cambiar la lógica del entrenamiento) y la evaluación de los modos corre después, en un trabajo aparte, con ella.

## Modos (un dato por compuesto, un número ajustado por ecuación)
Con `calib_modos.py F` (modelo) y `spt_modos.py F` (SPT‑PC‑SAFT), sin cambios respecto de la prueba de la Fase 3.
1. +Tb. Tb de Yaws. El modelo ajusta la escala de temperatura (ln Tc) y SPT la escala de ε/k.
2. +1 densidad. La medición de densidad líquida más cercana a 298,15 K. El modelo ajusta la escala de volumen (ln Vc) y SPT la de σ. Ese punto no se evalúa.
3. +1 presión de vapor. La medición más cercana a 298,15 K. El modelo ajusta ln Tc y SPT ε/k. Ese punto no se evalúa.
Límite declarado de antemano (visto en la Fase 3). En el modo +1 densidad el modelo no recibe Tb, así que su presión de vapor queda sin calibrar, mientras que SPT conserva la volatilidad de sus parámetros. Se espera que el modelo pierda en presión de vapor en ese modo.

## Métrica y ensamble
- Error relativo absoluto por medición. Mediana por compuesto, luego mediana de los compuestos con los mismos 14 caracteres del InChIKey (una molécula), luego mediana entre moléculas.
- Modelo = ENSAMBLE. Promedio de las predicciones de las 3 semillas en cada medición (solo mediciones con predicción en las 3). SPT es determinista con el mismo dato.

## Estadística y lectura (`analisis_modos.py`)
- Una prueba por modo y propiedad (hasta 12). Wilcoxon pareada por molécula (error del ensamble frente a error de SPT), bilateral.
- Holm sobre todas las pruebas con al menos 10 moléculas.
- Tamaño del efecto biserial de rangos (positivo = nuestro error mayor). IC 95 % bootstrap de la mediana de la diferencia pareada (B = 2000, remuestreo de moléculas, semilla 0).
- Lectura. Gana (o pierde) si p de Holm < 0,05, la diferencia mediana es negativa (o positiva) y la diferencia entre la mediana de cada semilla y la de SPT tiene el mismo signo en las 3 semillas. Si no, empate. Con menos de 10 moléculas, solo descriptivo.

## Resultados secundarios (descriptivos, no cambian la lectura principal)
- Ensamble de 6 semillas (0 a 5, folds 9 a 14), con los mismos modos y el mismo análisis. Las semillas 0 a 2 ya se vieron en el modo +Tb.
- Error por semilla y dispersión entre semillas.

## Fase 5. Caso del aceite de limón (`caso_limon.py 12 13 14`)
- Componentes típicos del aceite de limón presentes en la lista de terpenos, con sus datos de presión de vapor.
- Volatilidad relativa ideal (cociente de presiones de vapor de compuestos puros, sin interacción de mezcla) de limoneno frente a citral y frente a linalool, de 50 a 80 °C cada 5 °C, en los modos +Tb y +1 presión de vapor, con el ensamble del modelo, con SPT y con los datos experimentales.
- La curva experimental se ajusta (ln P = A + B/T + C ln T) solo con los datos de ThermoML de cada compuesto y solo se usa dentro de su rango de temperatura. Si un compuesto no tiene datos entre 50 y 80 °C (citral tiene presión de vapor solo de 371 a 474 K), no hay volatilidad experimental en ese rango y se dice. No se extrapola.
- Es descriptivo (dos pares, pocos puntos). El error es el error relativo absoluto de la volatilidad frente a la experimental.

## Versiones del código (SHA‑256)
Se listan en BITACORA.md (V17) junto con el hash de este documento.

## Orden de ejecución
Después del modelo común de refrigeración y ORC (orden pedido: Fase 6, refrigeración, ORC, Fase R y luego Fases 2 a 5). Estimación ≈ 2,5 h de reloj (3 semillas × ~50 min de entrenamiento + ~10 min de modos cada una, 2 a la vez, más los modos de las semillas 0 a 2, ~10 min cada una).
