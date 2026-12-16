# Preregistro de la Fase R (robustez, incertidumbre por ensamble y dominio de aplicabilidad)

Escrito el 04/12/2026 a las 00:40, antes de que exista cualquier resultado de la Fase 6 (familias sin fuga). Su hash SHA‑256 se guarda en BITACORA.md. No se cambia después de ver resultados; si algo no se puede hacer como está escrito, se informa la desviación.

## Datos
- Prueba. Las 8 familias de la Fase 6 (HC_alifaticos, halogenados, HC_aromaticos, nitrogenados, esteres, alcoholes, cetonas_aldehidos, eteres) y terpenos, cada una escondida por completo (con estereoisómeros), modo +Tb, semillas 0, 1 y 2.
- Validación (para fijar el umbral). La etapa 5 reentrenada con folds agrupados por los 14 primeros caracteres del InChIKey, fold 0, semillas 0, 1 y 2, modo +Tb. Son compuestos de ThermoML al azar, ninguno de ellos es la prueba de la Fase R.
- Si la validación con 3 semillas no llega a existir, el umbral se toma, para cada familia, de las otras 8 familias (dejando fuera la propia) con la misma definición, y se informa como desviación.

## Definiciones
- Predicción por medición y semilla. La que guardan calib_tb_psat_f*.csv.gz (columna pred) y calib_tb_rcw_f*.csv.gz (columna pred) en modo +Tb.
- Dispersión de una medición. Desviación estándar entre las 3 semillas dividida por la media de las 3 semillas (desviación estándar relativa, %). Dispersión de un compuesto en una propiedad. Mediana de la dispersión de sus mediciones.
- Error del compuesto. El del ENSAMBLE (promedio de las predicciones de las 3 semillas), error relativo absoluto por medición, mediana por compuesto.
- Agrupación. Los compuestos con los mismos 14 caracteres del InChIKey se agrupan en una molécula (mediana de sus valores) para todas las cuentas y pruebas.

## Análisis
1. Tabla familia × propiedad (presión de vapor, densidad, Cp, velocidad del sonido) con error del modelo (ensamble y media de semillas), error de SPT‑PC‑SAFT + Tb, quién gana y n de moléculas distintas. Con menos de 10 moléculas solo se describe.
2. Correlación de Spearman entre dispersión y error del ensamble, por propiedad, juntando todas las familias y terpenos (una fila por molécula y familia), con su valor p.
3. Regla de dominio de aplicabilidad. Umbral por propiedad igual al percentil 90 de la dispersión por compuesto en la validación. Un compuesto de prueba se ACEPTA en una propiedad si su dispersión es menor o igual que el umbral, y se RECHAZA si es mayor. Se informa por propiedad el porcentaje rechazado y la mediana del error del ensamble en aceptados y en rechazados, con IC 95 % bootstrap (B = 2000, remuestreo de moléculas, semilla 0), y si citral y l‑carvona (densidad) quedan rechazados.
4. Nada de lo anterior se ajusta mirando los errores de prueba. El umbral sale solo de la validación.
