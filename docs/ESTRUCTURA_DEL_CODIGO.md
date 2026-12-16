# Estructura del código

Todos los scripts están en `kit/` y se ejecutan desde esa carpeta. Leen y escriben sus archivos en la carpeta actual, y varios reutilizan bloques de otros scripts leyéndolos como texto (por ejemplo, `modeB_tb.py` toma de `realft5.py` la carga de datos, la partición y la red). Por eso los archivos no se separan en subcarpetas.

El código se publica tal como se usó para obtener los resultados. Varios preregistros fijan el hash SHA-256 de los scripts antes de cada experimento, así que cambiar un archivo, aunque sea un comentario, rompería esa comprobación. Las sumas de todos los archivos están en `SHA256SUMS.txt`.

## 1. Datos

| Script | Qué hace | Salida |
|---|---|---|
| `parse_thermoml.py` | extrae todos los datos de compuestos puros del archivo ThermoML (NIST) | tabla plana |
| `clean_thermoml.py` | limpieza (fase fluida, rangos físicos, duplicados, atípicos por compuesto) | `thermoml_clean.csv.gz` |
| `support_props.py` | masa molar, constantes críticas, factor acéntrico y Cp de gas ideal por compuesto | `thermoml_support.pkl` |
| `prep_tb.py` | puntos de ebullición normal de Yaws con su estructura molecular | `tb_yaws.csv` |

## 2. Modelo

| Script | Qué hace | Salida |
|---|---|---|
| `helm6.py` | red de Helmholtz neuronal αʳ(τ, δ; z), primera versión | |
| `pipelineC2.py` | GNN de paso de mensajes (funciones `graph` y `batch`); el pool de constantes críticas para entrenarla está en `mols_cache.pkl` | |
| `realtest.py` | preentrenamiento de la red de Helmholtz con fluidos de CoolProp | `realtest_net.pt` |
| `realtest_eval.py` | igual que `realtest.py`, pero carga la red ya entrenada | |
| `realtest_orc.py` | preentrenamiento sin los fluidos de `CP_EXCL` (casos de aplicación y M4) | `realtest_net_casos.pt`, `realtest_net_m4.pt` |
| `realft5.py FOLD` | afinado con mediciones de ThermoML; partición de prueba por pliegue o por familia (`FAM`) | `realft_net_f{FOLD}.pt` |
| `modeB.py` | GNN entrenada sin los compuestos de prueba (constantes críticas desde la molécula) | |
| `modeB_tb.py FOLD ITER` | modelo completo de punta a punta, GNN y Helmholtz juntas, con Tb, asociación de Wertheim 2B y presión de vapor | |
| `modeB_decomp.py FOLD ITER` | corre `modeB_tb.py` y guarda el modelo | `decomp_dec_f{FOLD}.pt` |
| `calib.py FOLD` | modo "un dato": calibra una escala por compuesto nuevo con su Tb | `calib_tb_*_f{FOLD}.csv.gz` |
| `spt_tb.py FOLD` | línea base SPT-PC-SAFT + Tb con FeOs, mismos compuestos y mediciones | `spt_tb_{FOLD}.csv.gz` |
| `pcsaft_torch.py`, `control_pcsaft.py` | PC-SAFT diferenciable en PyTorch y experimento de control GNN + PC-SAFT | |

Variables de entorno del modelo completo: `TB=1 WTB=10 EMB=1 PSAT=1 ASSOC=1 WPS=25 TAG=dec SKIPDIAG=1`. Otras opciones: `SEED` (semilla), `FAM` y `FAMCSV` (familia excluida), `GRUPO14=1` y `PARTE` (pliegues agrupados por los 14 primeros caracteres del InChIKey), `CP_EXCL` y `NET0` (fluidos de CoolProp excluidos y red preentrenada), `RAIZ_LIQ=mayor` (raíz de densidad corregida en la evaluación), `HILOS` (hilos de CPU).

## 3. Validación y robustez

| Script | Qué hace |
|---|---|
| `auditoria_fuga.py` | cuenta, por pliegue y por fuente, los compuestos de prueba cuya molécula o estereoisómero aparece en el entrenamiento |
| `analisis_etapa5_fuga.py` | resultado principal con todos los compuestos y sin los compuestos con fuga |
| `verificar_fuga.py` | comprueba que una familia excluida no entre por ninguna fuente |
| `fase2_raices.py`, `raiz_comparacion.py` | diagnóstico y corrección de la raíz de densidad (dos ramas líquidas) |
| `analisis_familias.py`, `informe_familias.py`, `armar_resultados_familias.py`, `modelo_sin_spt.py` | familias químicas excluidas, ensamble de 3 semillas |
| `robustez.py`, `armar_robustez.py` | dominio de aplicabilidad con la dispersión entre semillas (`PREREGISTRO_R.md`) |
| `colas_error.py`, `cola_fase4.py` | cola de errores (percentil 90, máximo, % sobre 5 y 10 %, 10 peores casos) |
| `diag_fase.py` | error separado por fase (líquido, vapor, supercrítico) |
| `calib_modos.py`, `spt_modos.py`, `analisis_modos.py` | modos de calibración con un dato (+Tb, +1 densidad, +1 presión de vapor) |
| `correr_terpenos.py`, `analisis_terpenos.py`, `armar_fase45.py`, `caso_limon.py` | terpenos como familia excluida y ejemplo del aceite de limón |
| `spt_desde_semilla.py`, `armar_spt_pendiente.py`, `traer_spt.py` | cálculo de SPT-PC-SAFT en otra computadora con comprobación de hash de las entradas |

## 4. Casos de aplicación

| Script | Qué hace |
|---|---|
| `refrig_fluidos.py` | selección de los 34 refrigerantes con regla fija y verificación de que no entran al entrenamiento |
| `orc_fluidos.py` | selección de los 30 fluidos de ciclo orgánico de Rankine (ORC) |
| `orc_termo.py` | termodinámica común de los ciclos para las tres ecuaciones (CoolProp, SPT-PC-SAFT + Tb y el modelo) |
| `orc_modelo.py`, `refrig_modelo.py` | ciclo y propiedades con el modelo + Tb, una semilla |
| `orc_ref_spt.py`, `refrig_ref_spt.py` | ciclo y propiedades con la referencia y con SPT-PC-SAFT + Tb |
| `orc_analisis.py`, `refrig_analisis.py` | pruebas preregistradas (Wilcoxon, Holm), orden de los fluidos (tau de Kendall) y mejor fluido |
| `correr_casos_s34.py`, `analizar_caso_5sem.py` | semillas 3 y 4 del caso y análisis con 5 semillas en una carpeta aparte |
| `orc_debug_sat.py` | diagnóstico de la saturación cerca del punto crítico |

## 5. Segunda iteración de diseño (M1 a M4)

| Script | Qué hace |
|---|---|
| `diag_refrig_d1.py`, `diag_refrig_d2.py` | diagnóstico del error del ciclo (fase vapor y pendiente de la presión de vapor) |
| `calib_m12.py`, `spt_m12.py`, `analisis_m12.py` | M1 y M2, calibración con dos datos por compuesto |
| `modeB_tb_m3.py`, `modeB_decomp_m3.py` | M3, más peso a la presión de vapor a temperatura reducida alta |
| `m4_preparar.py`, `modeB_tb_m4.py`, `modeB_decomp_m4.py`, `calib_m12_m4.py`, `m4_eval_coolprop.py`, `analisis_m4.py`, `m4_B_efectivo.py`, `m4_B_efectivo_resumen.py` | M4, más peso a la fase vapor |
| `refrig_modelo_v2.py`, `refrig_spt_v2.py`, `armar_caso_refrig_v2.py` | cierre de la iteración (`PREREGISTRO_REFRIGERACION_V2.md`) |

## Mapa de pliegues

Los números de pliegue sirven también como nombre de archivo de cada experimento.

| Pliegues | Experimento |
|---|---|
| 0 a 4 | validación cruzada principal (compuestos nuevos, 5 pliegues) |
| 9 a 14 | terpenos como familia excluida (semillas 0 a 5) |
| 20 a 43 | 8 familias excluidas, 3 semillas cada una (pliegue = 20 + 3 × familia + semilla). HC alifáticos 20–22, halogenados 23–25, HC aromáticos 26–28, nitrogenados 29–31, ésteres 32–34, alcoholes 35–37, cetonas y aldehídos 38–40, éteres 41–43 |
| 50 a 54 | modelo común de los casos de refrigeración y ORC (semillas 0 a 4) |
| 60 a 66 | validación cruzada reentrenada con pliegues agrupados por los 14 primeros caracteres del InChIKey (60 a 64 semilla 0; 65 y 66 semillas 1 y 2 del pliegue 60) |
| 70 a 72 | M3 |
| 90 a 95 | M4 (90 a 92 control, 93 a 95 M4) |
| 99 | prueba corta del código de M4, sin valor como resultado |

`kit/cola.json` registra los 153 trabajos ejecutados, con los pasos y las variables de entorno de cada uno.
