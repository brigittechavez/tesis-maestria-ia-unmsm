# PREREGISTRO M4 (DSRM iteración 2 del caso de refrigeración)

Escrito el 04/12/2026 hacia las 19:55, antes de entrenar o evaluar cualquier modelo de M4 o de su control. El hash SHA‑256 de este archivo queda en BITACORA.md (V34). Diseño y razones en DISENO_M4.md. M3 y M4 son la última iteración de diseño de este ciclo.

## Qué se compara

- Control. Modelo completo de siempre (TB=1 WTB=10 EMB=1 PSAT=1 ASSOC=1 WPS=25, 3000 iteraciones), con las exclusiones de la opción B. FAM=m4 y FAMCSV=m4_fluidos.csv (fluidos de los casos, 11 halogenados de validación de CoolProp y familia de halogenados de ThermoML). CP_EXCL con el contenido de m4_cp_excl.txt (56 nombres de CoolProp). Preentrenamiento propio realtest_net_m4.pt (realtest_orc.py) y afinado realft5.py 90. Código modeB_decomp_m4.py con WGAS=0 y WVAP=0. Semillas 0, 1 y 2 en los folds 90, 91 y 92.
- M4. Lo mismo con WGAS=3 y WVAP=5 (M4a y M4b juntas). Semillas 0, 1 y 2 en los folds 93, 94 y 95. Mismo preentrenamiento y mismo afinado (copia de realft_net_f90.pt).
- Antes del control se corre una prueba corta del código (fold 99, 30 iteraciones, con M4 encendido) para comprobar que toda la cadena corre. Sus resultados no tienen valor y no se miran para decidir nada.

## Evaluación

- calib_m12_m4.py F (modo +Tb, RAIZ_LIQ=mayor) en las 127 moléculas de validación de M1 a M3 (validacion_halogenados.csv), con mediciones de presión de vapor, densidad, Cp y velocidad del sonido, y entalpía de vaporización frente a CRC.
- m4_eval_coolprop.py F en los 11 fluidos de validación de CoolProp, con +Tb (Tb de Yaws), frente a CoolProp. A Tr = 0,6, 0,7 y 0,8 se miden presión de vapor, densidades de líquido y de vapor saturados, Z del vapor, entalpía de vaporización, y Cp y velocidad del sonido del líquido y del vapor saturados. B(T) se mide a Tr = 0,6 a 1,0 y es solo descriptivo.
- Ensamble de 3 semillas (promedio de predicciones). Error relativo absoluto, mediana por compuesto (o por fluido sobre los 3 Tr), por molécula de 14 caracteres y entre moléculas. La comparación es M4 frente al control, por molécula o fluido (Wilcoxon pareada) y por semilla (semilla s de M4 frente a la semilla s del control).
- Cola de errores. Percentil 90, máximo, porcentaje con error mayor a 5 % y a 10 % y peores casos, para el control y para M4 (informativo, no entra en la regla).
- Todo con `python analisis_m4.py`, que se corre una sola vez con las 6 semillas evaluadas.

## Regla de aceptación (fijada ahora)

1. Guardas. M4 queda descartada si empeora Cp o la velocidad del sonido en cualquiera de estas métricas. En las 127 moléculas, Cp y velocidad del sonido medidos. En CoolProp, Cp y velocidad del sonido del líquido saturado y del vapor saturado. Empeorar significa que la mediana del ensamble es mayor, el signo es el mismo (peor) en las 3 semillas y, con 10 o más moléculas o fluidos, la Wilcoxon da p < 0,05.
2. Métrica principal. La densidad del vapor saturado en los 11 fluidos de validación de CoolProp (la causa principal según D1). M4 tiene que bajar la mediana del ensamble y mejorar en las 3 semillas.
3. Sin empeorar. Ninguna de estas puede quedar con la mediana del ensamble mayor y peor en las 3 semillas. Entalpía de vaporización y presión de vapor en CoolProp, presión de vapor total, entalpía de vaporización frente a CRC y densidad en las 127 moléculas, y densidad del líquido saturado en CoolProp.
4. M4 pasa si cumple 1, 2 y 3. Si pasa, se separan M4a y M4b (pedido de la persona) y se informa. Si no pasa, la configuración sigue sin M4.
5. Elección final de la iteración. Si M4 pasa y M3 no, se usa M4. Si M3 pasa y M4 no, se usa M3. Si pasan las dos, no son comparables (otras exclusiones y otro control) y se pide a la persona aprobar entrenar M3 con las exclusiones de M4 para compararlas en igualdad. Si ninguna pasa, la configuración final es la V1 (+Tb). La configuración elegida se escribe en PREREGISTRO_REFRIGERACION_V2.md antes de correr los refrigerantes una sola vez.

## Límites declarados

- La referencia de los 11 fluidos es la ecuación de referencia de CoolProp y no mediciones (ThermoML no tiene datos de casi ninguno).
- Con 11 fluidos la Wilcoxon apenas pasa el mínimo de 10.
- B(T) no es una validación independiente, porque M4b se entrena con B de CoolProp de otros fluidos.

## Hashes de los archivos de código y datos (SHA‑256)

| Archivo | SHA‑256 |
|---|---|
| modeB_tb_m4.py | `3f160b8a33e60cf205899baf7c030b1968723b7856324820c12f00f50f36351b` |
| modeB_decomp_m4.py | `568e0ee0e452014f96b9bf8e5a026e38bd3939b56c54eb1e69931456b7da9bd2` |
| calib_m12_m4.py | `678879a001723f09bf1ab7d10bdcec223f657cf8fe0a6122f25994a096d1c54f` |
| m4_eval_coolprop.py | `4f7eae5c8704206f2d22be5a79a4bfb04e5c7297de441a5319e46cd6bcead630` |
| analisis_m4.py | `61535a3a257c1c8e5d244a5a233c501907d9da8752ec657b06b31638765f300a` |
| analisis_m12.py | `ab8b151bf0c2a6c9431a5bc951af57879dd8e563fe3633551e1d61a66667e9fe` |
| m4_preparar.py | `97977a6ef09ac58483542d652d5aadbe37b96730d9bfa08a7041074408c15c06` |
| m4_fluidos.csv | `bc8b82acbd32081679d35d00515433bb7213b2ea3cd21aec52e619f67eac7028` |
| m4_cp_excl.txt | `c2213f1f41e55062d3b6af6f466abc72a8827397156a8e473deab14f9ddf4a4e` |
| m4_validacion_coolprop.csv | `b70ce9fdb53d284f0552f5007c7a4d77e907e110f89b29e8fecac10f8ffdf3d8` |
| m4val_fluidos.csv | `c9d467fab7955467e05c828a029444d50581f4e35744896f429037c0cc608d3a` |
| m4_sup_extra.pkl | `48c8fa4f6e6e49de4fa857e6a9497a6f4c39dd44ddccd374d1913f808ae7fc1d` |
| validacion_halogenados.csv | `a32b815be556e7f54c2bcfb29ca235602225c0c4d51348d51006c54ef156bed7` |
| realtest_orc.py | `80b2c740c699f23f13951e7608ebec6dbdbd6034a3c821f4c328a944a9b14b1a` |
| realtest.py | `52ffcbf48358bcc576b5256d1667c7043aa319938cededff3939800e0d92adb7` |
| realtest_eval.py | `dc88f81213cf81cb130862de6e6a627694321330db219eed696e6a61a93bf40f` |
| realft5.py | `5abfc5007cefcca6f8cd5b7e48846190f84486869f56a55cb65510c8d783e63c` |
| modeB.py | `c82f5694678d2c27595cb94a3571ce0020411c7f28437ee4e3d1a71d87d300f7` |
| calib.py | `95369d956f7b2750a5e5db9012af8bbd14a646904ec97e651c48f295a2093e99` |
| calib_m12.py | `44624e17b9ec410b9aea2e20dba40375f86981fa5909cb6a8e53cf294458b25d` |
| orc_modelo.py | `6083fa3398571d781814275c01334b9504e1b6ee11006346f7eb0b0b428590e6` |
| orc_termo.py | `54009d8732591c0090f77645313c436d583af39ec766b7d410d12f9b3afeaeb1` |
| thermoml_clean.csv.gz | `af26a5b94d6ec5cb4d0e12d27fcccf18dcdf41fe4e210a40aa9f10288c29ab53` |
| thermoml_support.pkl | `1d8248790223ff49ad856464a59b84b05a5aaa59a8e4270c185f0a47503c8a14` |
| tb_yaws.csv | `88d53e47db737071513d1531b8fbfe848147f3376df9e9a6bbbf39eec2041d31` |
| families.csv | `9d9aeec80748368ace3c6372398a979a4b87f590a8f5c47551dbaefae253aea2` |
| casos_fluidos.csv | `bb9be6f8363a30309fbc3cfc060a95dea37c42d6bbfacfc58b9de83ad464cae4` |
| mols_cache.pkl | `aa10845857405329951bab73569cd51aec90aa2104eccced5d63641dd95f14c2` |

## Enmienda 1 (04/12/2026, 22:52, antes de entrenar el control y M4)

La prueba corta (fold 99) falló a los 20 segundos en su primer paso de entrenamiento con "NameError: name 'gnns' is not defined". En modeB_tb_m4.py, el comentario que agregué al final de la línea 43 dejó comentada, en esa misma línea, la instrucción que entrena las dos GNN (exec del bloque de modeB.py). Se movió el comentario a su propia línea. No cambia nada del diseño ni de la regla, y ningún modelo de M4 ni del control se había entrenado. La prueba se repite completa (trabajo m4_pruebaB) antes del control y de M4.

- modeB_tb_m4.py, hash anterior `3f160b8a33e60cf205899baf7c030b1968723b7856324820c12f00f50f36351b` y nuevo `7c4422ff82c9f657b7890f1ad57c5c6fb1a2e2d02f2b0d81821a8fbc18674625`. Los demás hashes de la tabla no cambian.
- Hash de este preregistro antes de la enmienda `82a4211a9f1902b3d3e988479c2df5aec5bb8e9e000a350e86fcb63f5b5768bf` (el de BITACORA.md V34).


## Enmienda 2 (04/12/2026, 23:00, antes de entrenar el control y M4)

La segunda prueba corta (m4_pruebaB) entrenó las dos GNN y falló a los 3 minutos con "KeyError" en la predicción de constantes críticas de los compuestos de prueba. Es la misma causa que ya se había corregido en una línea de modeB.py (Enmienda de diseño en DISENO_M4.md). Los fluidos de validación de CoolProp sin ficha en thermoml_support.pkl (8 de 11) no tienen entrada en sup, y el bloque copiado de modeB.py recorre todos los compuestos de prueba. En la copia (modeB_tb_m4.py) ese recorrido ahora salta los compuestos sin ficha. Esos fluidos no tienen datos de ThermoML, así que su constante predicha no se usaba en el entrenamiento, y en la evaluación sus constantes vienen de m4_sup_extra.pkl, igual que antes. No cambia nada del diseño ni de la regla, y ningún modelo de M4 ni del control se había entrenado. La prueba se repite completa (trabajo m4_pruebaC) antes del control y de M4.

- modeB_tb_m4.py, hash anterior `7c4422ff82c9f657b7890f1ad57c5c6fb1a2e2d02f2b0d81821a8fbc18674625` y nuevo `f863a7385184b83b9ccc83a52aae8a050476e9a2fec772e0d251d2541a1b8de9`. Los demás hashes de la tabla no cambian.
- Hash de este preregistro antes de esta enmienda `c7fb5a888ca23e5d8d87261b0b2865bd6903b18a7853df1efd25a4e396a00568`.

## Enmienda 3 (04/12/2026, 23:31, antes de entrenar o evaluar el control y M4; solo descriptivo)

La prueba corta m4_pruebaC terminó bien a las 23:29. En ella el B del modelo a δ = 1e‑7 salió unas 20 veces menor que el de CoolProp, aunque la Z del vapor saturado coincide con CoolProp. La red de Helmholtz recibe log δ como entrada, y el entrenamiento solo ve δ ≥ 0,005 (realtest.py). A δ = 1e‑7 la red extrapola (log δ ≈ −16 frente a ≥ −5,3), así que esa cifra no mide el segundo virial del modelo. Se agrega, solo como descriptivo, m4_B_efectivo.py, que reporta el B efectivo (Z − 1)/ρ a δ = 0,005 del modelo y de CoolProp, junto con el B exacto de CoolProp. Corre después de cada evaluación (trabajos m4bef_f90 a m4bef_f95) y no entra en la regla. La regla (puntos 1 a 5) y los demás archivos no cambian. m4_eval_coolprop.py sigue igual, y su B a δ = 1e‑7 se reportará con esta advertencia.

- m4_B_efectivo.py, hash `36c18073d4b21d9c7678bd1b0b0d892172307b19f97e42c48e2e73372e4be10f`. La primera versión (`5810082c…`) falló en la prueba por un error de escritura en el armado del texto (23:47), antes de calcular nada; se corrigió esa línea y no cambió lo que calcula.
- Hash de este preregistro antes de esta enmienda `f1cddecf33ab149f6b06d403027538519fd75651ce2a4ba9c484a4f102e376ae`.
