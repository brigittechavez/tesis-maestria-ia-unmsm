# Preregistro de la refrigeración V2 (cierre de la segunda iteración de diseño)

Escrito el 05/12/2026 a las 2 y 59, antes de armar CASO_REFRIGERACION_V2.md. El hash SHA‑256 de este archivo queda en BITACORA.md (V45).

## Configuración final elegida

Ninguna de las mejoras probadas pasó su regla de aceptación en la validación (BITACORA V25 a V44). M1 y M2 (modos de calibración) no pasaron la regla V25, M3 (más peso a la presión de vapor a Tr alto) tampoco, y M4 (más peso a la fase vapor) no pasó la regla de PREREGISTRO_M4.md, porque la densidad del vapor saturado no bajó en las 3 semillas. Por la regla que fijó la persona, la iteración se cierra y se mantiene la V1. Es el modelo común de los casos (pliegues 50, 51 y 52, 3 semillas) calibrado con +Tb (Tb de Yaws).

## La corrida única de los refrigerantes

refrig_modelo_v2.py con MODO_CAL=tb es idéntico a refrig_modelo.py (lo dice su encabezado y lo usa el mismo modelo, el mismo solucionador y la misma calibración). La regla de raíz líquida (RAIZ_LIQ) solo actúa en solve_delta, que se usa al entrenar, igual en la V1, y no en la calibración ni en el solucionador del ciclo. Por eso la V2 es exactamente la V1. La corrida única de los 33 refrigerantes es la que ya se hizo el 04/12 con PREREGISTRO_REFRIGERACION.md, y no se vuelve a correr nada. Correrla de nuevo daría las mismas cifras y gastaría la regla de una sola corrida sin ganar información.

## Qué se reporta en CASO_REFRIGERACION_V2.md

- V1 y V2 lado a lado, con las mismas 7 métricas de la V1 (COP y capacidad volumétrica a −10 y 5 °C, presiones de evaporación y de condensación), modelo frente a SPT‑PC‑SAFT + Tb, error frente a la ecuación de referencia de CoolProp, ensamble de 3 semillas.
- Cola de errores (percentil 90, máximo, % con error mayor que 5 y 10 %, los 10 peores) de colas_error.py, sección C.
- Aciertos y fallos en la elección del mejor refrigerante (8 casos).
- Resumen de la iteración (M1 a M4), con lo que mostró cada una.

## Archivos (SHA‑256)

| Archivo | SHA‑256 |
|---|---|
| refrig_modelo.py | `95ce5fe2ebb6c5e906caffd3377d0a63461ab45ef8bb30c566139e8b69e0b4fc` |
| refrig_modelo_v2.py | `9aadbe7080bd20d90cf5c7e3de88b6b2ebd17016f95b1d7ed99074d85f6c2d3c` |
| orc_modelo.py | `6083fa3398571d781814275c01334b9504e1b6ee11006346f7eb0b0b428590e6` |
| refrig_analisis.py | `58d5425eec9b4da8407caf6e38cc1af2c483b0af27988c9b68182fd6f30d70fb` |
| refrig_props_mod_f50.csv | `e11ddb332f4a50386b60562424e5705ffaaa4e28e7f9b95032ef40ed5f22effd` |
| refrig_props_mod_f51.csv | `01962499cfc2c5182a3d7bbbc70c0ef7dc7a529b11e50bc6de4dc8b2550bb608` |
| refrig_props_mod_f52.csv | `39b41b297662b1d4b41e1064dda4f78fe5276f0e3c4f19a1f354338e7e535f5a` |
| refrig_ciclo_mod_f50.csv | `35323b21c68039a262b60f786e467c48a0508f2a9721717d65b3b1a5d4dddfa3` |
| refrig_ciclo_mod_f51.csv | `6514c2ee3588977c7266d947ab1c4d137ac8641a72d2f4075cdfd7cd01593b83` |
| refrig_ciclo_mod_f52.csv | `c78d2357813a484663767180bf8a58ff98884a404ea3bdf3f0e42a6dd89599f6` |
| refrig_ciclo_ref.csv | `e67e032e93b83ae80cbf407af08d307c9e0030c0882ef6985b63333f929eb00c` |
| refrig_ciclo_spt.csv | `dec806d9dbc9730b7ee74a9700e179b53fe31571cddc9ecfd48d496798051161` |
| refrig_props_ref.csv | `951a54c75be5717ba7abd6b9799a8c561554891e669452a1881fa77b5f2553d8` |
| refrig_props_spt.csv | `6372e11e76d12dba6169a3d79e9e63aa06cd69a7c443c6c1032949743ceb5094` |
| colas_error.py | `a6aafc466af15629a2816a2c390194ecd6d11ec4ffbafa0b82d13c29b2bd149a` |
| PREREGISTRO_REFRIGERACION.md | `4b13a5022093f271aeeb36f3af0fea29267f8af80b7f9d5ddb160fdf6adc2dd9` |
| PREREGISTRO_M4.md | `d72e00ebaa0591dc25f68e8199e2478c2c6236e8b444abcd84ad86666431cfab` |
| m4_decision.txt | `10a6dd9fce6d294214b4b6dfc9cf9a7bb6e259076b55b4e1eec86c94d7511489` |
| m12_decision.txt | `994408510c0407e55c0851788c8111ad4a57868273d912bc1675f8028bb8e567` |
