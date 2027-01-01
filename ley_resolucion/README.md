# E28. Ley de resolución: cuántos ceros reproducen los primos ≤ X

**Pregunta.** E23 mostró que la forma cuadrática de Weil construida solo con las potencias de primo ≤ X reproduce los ceros de Riemann (autovector del menor autovalor; Connes–Consani–Moscovici, arXiv:2511.22755). Eso es el «qué». Aquí se mide el «cómo» cuantitativo: **con qué error y hasta qué altura**, en función de X, con el mismo código en precisión múltiple para X = 5…23.

## Resultados (`resultados.csv`; `python3 analisis.py .` los recalcula)

| X | pot. primo | λ_min | log₁₀ err₁ | dex por unidad de γ | ceros reproducidos < 10⁻⁶ | T\* (altura) | T\*/X |
|---|---|---|---|---|---|---|---|
| 5 | 4 | 1.1·10⁻¹⁷ | −13.55 | 0.363 | 5 | 32.9 | 6.6 |
| 7 | 5 | 7.8·10⁻²⁸ | −23.49 | 0.397 | 12 | 56.4 | 8.1 |
| 8 | 6 | 5.0·10⁻³³ | −28.62 | 0.395 | 16 | 67.1 | 8.4 |
| 9 | 7 | 3.2·10⁻³⁸ | −33.76 | 0.399 | 21 | 79.3 | 8.8 |
| 11 | 8 | 1.3·10⁻⁴⁸ | −44.11 | 0.406 | 30 | 101.3 | 9.2 |
| 13 | 9 | 3.7·10⁻⁵⁹ | −54.58 | 0.416 | 42 | 127.5 | 9.8 |
| 16 | 10 | 4.1·10⁻⁷⁵ | −70.49 | 0.419 | 60 | 163.0 | 10.2 |
| 17 | 11 | 2.3·10⁻⁸⁰ | −75.74 | 0.418 | 65 | 173.4 | 10.2 |
| 19 | 12 | 5.8·10⁻⁹¹ | −86.31 | 0.421 | 79 | 198.0 | 10.4 |
| 23 | 13 | 8.2·10⁻¹¹² | −107.13 | 0.434 | 102 | 239.6 | 10.4 |

(err₁ = error del primer cero; T\* = altura del último cero de la serie inicial de ceros consecutivos reproducidos a < 10⁻⁶; N entre 70 y 130, dps ≥ 8X + 40.)

**Ley empírica.**

1. **El error del primer cero y el menor autovalor caen exponencialmente en X.** −log₁₀ err₁ = 5.245 X − 13.46 y −log₁₀ λ_min = 5.264 X − 9.89, ajustados con X = 8…23 (rms 0.09 dex sobre un rango de 80 dex): unos **5.25 órdenes de magnitud, 12.1 nats, por cada unidad de X**. **Superado por la «Ley corregida» (5.33): esta serie estaba truncada por N.** Además err₁ ≈ 10^3.9 · λ_min (la diferencia pasa de 3.4 a 3.96 dex al crecer X).
2. **El error crece exponencialmente con la altura del cero**: 0.40–0.43 dex por unidad de γ (≈ e^{0.9–1.0 γ}); es un ajuste aproximado, con curvatura al saturar cerca de 10⁻³.
3. **La altura resuelta es lineal en X**: T\* ≈ 11.5 X − 23 (X ≥ 11); T\*/X sube de 6.6 a 10.4 y se queda en 10.4 en X = 19 y 23 (dos puntos: no afirmo que sea el límite). **Retirado: con N = 190 sigue creciendo (ver la actualización).**
4. **Ceros por potencia de primo**: 1.25 (X=5), 3.0 (X=9), 4.7 (X=13), 7.9 (X=23). Cada potencia de primo «compra» más ceros cuanto mayor es X.

**Predicción fuera de muestra** (escrita antes de ejecutar X = 19 y 23, ajustando solo con X = 9, 11, 13, 16, 17): −log₁₀ err₁ = 86.22 y 107.24; medido 86.31 y 107.13 (error de 0.09 y 0.11 dex). Predicción pendiente: λ_min(100) ≈ 10⁻⁵¹⁶, es decir, X = 100 necesita bastante más de 520 dígitos (compatible con la observación previa de que con 300 no basta). Esta predicción hereda el sesgo de N descrito en la actualización.

**Control.** Con los mismos pesos ln p desplazados a n+1 (no son potencias de primo), X = 13: el menor autovalor es **−0.78** (la forma deja de ser positiva), se reproducen 0 ceros y salen 17 raíces espurias. La positividad con autovalor exponencialmente pequeño es propia de las potencias de primo auténticas.

**Sensibilidad a N** (truncamiento de la base). X = 13: err₁ = 2.60·10⁻⁵⁵ (N=100), 2.29·10⁻⁵⁵ (N=130); Connes–Consani–Moscovici dan 2.44·10⁻⁵⁵ (N=120). X = 9: 2.2, 1.7 y 1.6·10⁻³⁴ con N = 50, 80, 120 (CCM: 1.58·10⁻³⁴). El ruido de N es de ~0.05–0.1 dex, del orden del rms del ajuste.

## Actualización (2 dic 2026): el truncamiento N limita los puntos de X grande

Dos ejecuciones nuevas con N = 190 (`x23_190.*`, `x29.*`, `contraste.py`):

| X | N | dps | λ_min | log₁₀ err₁ | ceros consecutivos < 10⁻⁶ | T\* | T\*/X |
|---|---|---|---|---|---|---|---|
| 23 | 130 | 230 | 8.159·10⁻¹¹² | −107.13 | 102 | 239.6 | 10.42 |
| 23 | 190 | 230 | 1.463·10⁻¹¹² | −107.88 | 105 | 244.1 | 10.61 |
| 29 | 190 | 300 | 1.501·10⁻¹⁴⁴ | −139.84 | 149 | 317.7 | 10.96 |

1. **La predicción de X = 29 falló.** Con la ley de la tabla (N ≤ 130) y antes de ejecutar: −log₁₀ err₁ = 138.64, −log₁₀ λ_min = 142.77, T\* ≈ 310. Medido: 139.84, 143.82, 317.7. Desviación de 1.19 y 1.06 dex, frente al umbral de 0.3 dex fijado de antemano.
2. **Gran parte de la desviación es truncamiento por N.** En X = 23, subir N de 130 a 190 mejora 0.75 dex tanto err₁ como λ_min. Reajustando X = 9…23 con el punto de X = 23 corregido, la pendiente es 5.29–5.31 dex por unidad de X y la predicción de X = 29 pasa a 139.38 y 143.46: la desviación baja a 0.46 y 0.36 dex. No sé si el resto viene de que X = 29 también esté truncado por N.
3. **Se mantiene, independiente de N:** err₁/λ_min ≈ 9.1·10³ (X = 23, N = 130), 9.0·10³ (X = 23, N = 190) y 9.7·10³ (X = 29), es decir, 10^3.96–10^3.98.
4. **Retirado:** el «plateau» T\*/X ≈ 10.4. Con N = 190 sale 10.61 (X = 23) y 10.96 (X = 29), y sigue creciendo.
5. **Hipótesis (no demostrada):** en la tabla original N/X bajó de 14 (X = 5) a 5.65 (X = 23); si el truncamiento crece al disminuir N/X, los puntos de X grande estaban más recortados y la pendiente aparente 5.245 estaba subestimada. En X = 13 el efecto de N era de 0.055 dex (N = 100 frente a N = 130); en X = 23, de 0.75 dex.

**Consecuencia.** Los coeficientes de la tabla (5.245 y 5.264) describen una serie truncada por N, no una ley convergida. Una pendiente corregida orientativa es ≈ 5.3 dex por unidad de X (12.2 nats), con solo X = 23 corregido y X = 29 con N = 190. Hasta que cada X tenga N convergido no hay ley cerrada. Tercera N en X = 23 (N = 250): +0.08 dex respecto a N = 190; ver «Ley corregida».

Notas: el X = 29 repetido reproduce los mismos autovalores (determinista). Las raíces espurias de estas ejecuciones, 344.67 (X = 29) y 269.977 (X = 23), están pegadas al borde de la búsqueda (tmax = 345 y 270). La columna `dex_por_gamma` de las dos filas nuevas de `resultados.csv` es la diferencia entre el primer cero y el último de la serie consecutiva (aprox.), no un ajuste.

## Ley corregida (3 dic 2026): puntos con N/X ≥ 9

Con N ≳ 9·X el truncamiento por N deja de dominar (ver la actualización anterior). Seis puntos (`x13_130`, `x16_150`, `x17_160`, `x19_180`, `x23_250`, `x25_230`):

| X | N | N/X | dps | λ_min | −log₁₀ λ_min | −log₁₀ err₁ | ceros consecutivos < 10⁻⁶ | T\* | T\*/X |
|---|---|---|---|---|---|---|---|---|---|
| 13 | 130 | 10.0 | 140 | 3.273·10⁻⁵⁹ | 58.49 | 54.64 | 42 | 127.5 | 9.81 |
| 16 | 150 | 9.4 | 170 | 3.300·10⁻⁷⁵ | 74.48 | 70.59 | 60 | 163.0 | 10.19 |
| 17 | 160 | 9.4 | 180 | 1.632·10⁻⁸⁰ | 79.79 | 75.88 | 65 | 173.4 | 10.20 |
| 19 | 180 | 9.5 | 190 | 3.883·10⁻⁹¹ | 90.41 | 86.48 | 79 | 198.0 | 10.42 |
| 23 | 250 | 10.9 | 230 | 1.218·10⁻¹¹² | 111.91 | 107.96 | 105 | 244.1 | 10.61 |
| 25 | 230 | 9.2 | 250 | 2.628·10⁻¹²³ | 122.58 | 118.61 | 121 | 271.5 | 10.86 |

1. **Ajuste lineal (6 puntos).** −log₁₀ err₁ = **5.334 (± 0.007)·X − 14.76** (rms 0.067 dex) y −log₁₀ λ_min = **5.343 (± 0.006)·X − 11.02** (rms 0.057 dex): unos 5.33 órdenes de magnitud (12.3 nats) por unidad de X. Un término cuadrático añadido sale en ~0.003 dex por unidad de X², indistinguible del ruido. Esto sustituye a 5.245 y 5.264 de la serie con N ≤ 130, que estaba truncada por N.
2. **Dos contrastes con predicción escrita antes de ver el dato** (criterio fijado de antemano: 0.15 dex). X = 17: predicción 75.91 (recta de X = 13, 16, 19, 23), medido 75.88 (−0.03). X = 25: predicción 118.56 para err₁ y 122.54 para λ_min (recta de los cinco puntos anteriores), medido 118.61 y 122.58 (+0.05 y +0.04). Los dos pasan. Solo son dos contrastes, y el ajuste final ya los incluye.
3. **Predicciones pendientes** (ajuste de seis puntos; −log₁₀ err₁ / −log₁₀ λ_min): X = 29: 139.92 / 143.93; X = 31: 150.59 / 154.62; X = 37: 182.59 / 186.68. Contrastarlas exige N ≳ 9·X. X = 29 con N = 260 se ejecutó después: ver la «Actualización (5 dic 2026)» (no pasó, por poco). X = 29 con N = 190 (N/X = 6.55; 139.84 y 143.82) cae sobre la recta (−0.08 y −0.11), pero no cuenta como contraste: su N/X es bajo y se conoció antes del ajuste.
4. **Truncamiento medido.** X = 13: 0.055 dex (N = 100 → 130); X = 16: 0.10 (110 → 150); X = 19: 0.17 (120 → 180); X = 23: 0.83 (130 → 250). En X = 23, N = 130, 190 y 250 dan −log₁₀ err₁ = 107.13, 107.88 y 107.96: el incremento se reduce de 0.75 a 0.08 dex y el límite parece ≈ 108.0. «N ≳ 9·X» es una regla práctica deducida de estos datos, no una cota.
5. **Alturas.** T\*/X = 9.81, 10.19, 10.20, 10.42, 10.61, 10.86 (X = 13 … 25), y 10.96 en X = 29 con N = 190: sigue creciendo, sin plateau. No ajusto una ley para T\*.
6. **Cociente err₁/λ_min.** En dex: 3.85, 3.89, 3.91, 3.93, 3.95, 3.97 (X = 13 … 25). Crece despacio con X; no sé si satura.

**Alcance.** Es una relación empírica de una construcción numérica, con seis puntos entre X = 13 y 25 y N/X ≥ 9.2; el de X = 29 (N/X = 9.0) queda por encima de la recta de los seis; la actualización del 6 dic sustituye esa recta por un ajuste cuadrático con nueve puntos (X = 13 – 37). No he recalculado X ≤ 11 con N ≳ 9·X. No hay derivación teórica y no dice nada sobre la hipótesis de Riemann.

## Actualización (5 dic 2026): X = 29 con N = 260

| X | N | N/X | dps | λ_min | −log₁₀ λ_min | −log₁₀ err₁ | ceros consecutivos < 10⁻⁶ | T\* | T\*/X |
|---|---|---|---|---|---|---|---|---|---|
| 29 | 260 | 9.0 | 300 | 8.086·10⁻¹⁴⁵ | 144.09 | 140.11 | 150 | 318.9 | 10.99 |

1. **El contraste no pasa, por poco.** Predicción escrita antes de ejecutar (ajuste de seis puntos): −log₁₀ err₁ = 139.92 y −log₁₀ λ_min = 143.93, con un margen fijado de 0.15 dex. Medido: 140.11 y 144.09 (+0.19 y +0.16). Es resultado negativo, en el sentido de más precisión que la predicha.
2. **Efecto de N en X = 29.** Con N = 190 (N/X = 6.55) salió 139.84; N = 260 añade 0.27 dex. En X = 23 el último incremento (N = 190 → 250) fue de 0.08 dex. No sé si N = 260 está del todo convergido en X = 29 (N/X = 9.0, algo por debajo de los demás puntos).
3. **Siete puntos (X = 13 … 29).** Ajuste lineal: −log₁₀ err₁ = 5.342 (± 0.006)·X − 14.91, rms 0.082 dex, con residuos en forma de U. Añadiendo un término cuadrático, a₂ = +0.0026 ± 0.0006 dex por unidad de X² (4σ formal, que no incluye el truncamiento por N) y el rms baja a 0.041. Para λ_min: 5.351 (± 0.005)·X − 11.15, rms 0.069; a₂ = +0.0021 ± 0.0006 (3.5σ), rms 0.038. Pendientes locales de err₁: 5.32 (13–16), 5.29 (16–17), 5.30 (17–19), 5.37 (19–23), 5.33 (23–25), 5.37 (25–29). Lectura: pendiente algo creciente con X; con siete puntos no es concluyente.
4. **Predicciones que discriminan** (−log₁₀ err₁; lineal / cuadrática): X = 31: 150.71 / 150.89; X = 37: 182.76 / 183.35 (0.6 dex de diferencia). Para λ_min: X = 31: 154.72 / 154.87; X = 37: 186.83 / 187.31. Contrastarlas exige N ≳ 9·X.
5. **Altura.** 150 ceros consecutivos, T\* = 318.9, T\*/X = 10.99. err₁/λ_min = 10^3.99. La matriz se construyó en 4702 s en el móvil.

## Actualización (6 dic 2026): X = 29 (N = 320), X = 31 y X = 37

| X | N | N/X | dps | λ_min | −log₁₀ λ_min | −log₁₀ err₁ | ceros consecutivos < 10⁻⁶ | T\* | T\*/X |
|---|---|---|---|---|---|---|---|---|---|
| 29 | 320 | 11.0 | 300 | 6.807·10⁻¹⁴⁵ | 144.17 | 140.18 | 150 | 318.9 | 10.99 |
| 31 | 295 | 9.5 | 320 | 1.327·10⁻¹⁵⁵ | 154.88 | 150.88 | 166 | 344.7 | 11.12 |
| 37 | 350 | 9.5 | 390 | 5.513·10⁻¹⁸⁸ | 187.26 | 183.25 | 211 | 413.3 | 11.17 |

1. **X = 29 está casi convergido en N = 260.** N = 260 → 320 añade 0.07 dex a err₁ (140.11 → 140.18) y 0.08 a λ_min, sin cambiar los 150 ceros consecutivos ni T\*. Con 140.18, el ajuste lineal de seis puntos (139.92) queda +0.26 dex por debajo de lo medido (+0.24 para λ_min): el contraste de X = 29 **no pasa** con el umbral de 0.15, y lo que se mide es más precisión que la predicha. Hay una raíz espuria en 344.67, fuera de la serie reproducida.
2. **X = 31 pasa con las dos formas.** Predicciones escritas antes de ver el dato (siete puntos, X = 13 … 29), −log₁₀ err₁ / −log₁₀ λ_min: lineal 150.75 / 154.77, cuadrática 150.98 / 154.98. Medido 150.88 / 154.88: +0.13 y +0.11 sobre la lineal, −0.10 y −0.10 sobre la cuadrática, todo dentro de 0.15. No discrimina.
3. **X = 37 discrimina.** Predicciones escritas antes (ocho puntos, X = 13 … 31): lineal 182.91 / 186.96, cuadrática 183.38 / 187.38. Medido 183.25 / 187.26: **+0.34 y +0.30 sobre la lineal (no pasa)** y −0.13 y −0.12 sobre la cuadrática (pasa, con poco margen sobre el umbral de 0.15). Una raíz espuria en 439.92, fuera de la serie reproducida (211 ceros consecutivos hasta t = 413.26).
4. **Nueve puntos (X = 13, 16, 17, 19, 23, 25, 29 con N = 320, 31, 37; N/X ≥ 9).** Lineal: −log₁₀ err₁ = 5.359·X − 15.22, rms 0.13 dex; λ_min: 5.366·X − 11.43, rms 0.114. Cuadrático: err₁ = 0.00209·X² + 5.256·X − 14.06, rms 0.046 (a₂ = +0.0021 ± 0.0003); λ_min = 0.00182·X² + 5.276·X − 10.42, rms 0.043 (a₂ = +0.0018 ± 0.0003). Un término cúbico apenas mejora (rms 0.042 y 0.039), por lo que no hay motivo para añadirlo. La incertidumbre de a₂ es formal y supone residuos independientes; los errores reales son en parte sistemáticos (truncamiento por N), así que no cito una cifra de σ. Lectura: la pendiente crece con X (≈ 5.3 hacia X = 13 y ≈ 5.5 hacia X = 37), una curvatura positiva y pequeña.
5. **Truncamiento.** Los puntos con N/X entre 9.2 y 9.5 pueden estar subestimados 0.05 – 0.1 dex (en X = 29 fueron 0.07 entre N = 260 y 320); no lo he medido en los demás. Corregirlo subiría los puntos de X grande, es decir, iría hacia la predicción cuadrática, no contra ella (es una conjetura mía).
6. **Cociente err₁/λ_min** (dex): 3.99 (X = 29), 4.00 (31), 4.01 (37). **Alturas:** T\*/X = 10.99, 11.12, 11.17 (X = 29, 31, 37): sigue creciendo, cada vez más despacio; no ajusto ley para T\*.
7. **Predicciones (solo orientativas)** del ajuste cuadrático de nueve puntos para −log₁₀ err₁: X = 41: 204.9; X = 43: 215.8; X = 50: 254.0. Para λ_min: 209.0, 219.8, 257.9. No las uso como ley.
8. **Cómo se calcularon.** X = 29 (N = 320) con `resolucion.py` (≈ 5 h en el móvil; la matriz tardó 8564 s). X = 31 y X = 37 con `resolucion2.py`, versión que reparte las integrales entre procesos y guarda una caché reanudable (el móvil había matado varias ejecuciones largas en segundo plano). Verificación frente a `resolucion.py`: X = 19 (N = 60, dps 100): 29 ceros, errores idénticos y autovalores iguales a 15 cifras; X = 16 (N = 50, dps 80): errores idénticos, un autovalor difiere en el último dígito; X = 13 (N = 40, dps 60, en el móvil): errores idénticos y el primer autovalor difiere en la 8.ª cifra (9.46280997·10⁻⁵⁴ frente a 9.46281005·10⁻⁵⁴), que es el ruido de redondeo esperado con 60 dígitos y un autovalor de 10⁻⁵⁴. Con 320 – 390 dígitos y autovalores de 10⁻¹⁵⁵ – 10⁻¹⁸⁸ quedan más de 130 dígitos útiles. X = 31: ≈ 1.5 h de cálculo en el móvil, con una interrupción reanudada desde la caché (tiempo aproximado, no medido con cronómetro); X = 37: matriz en 4862 s.

**Alcance.** Es una relación empírica de una construcción numérica, entre X = 13 y 37, sin derivación teórica y sin relación demostrada con la hipótesis de Riemann. Con nueve puntos, la forma cuadrática es la mejor de las que he probado, no una ley establecida; no sé si el crecimiento de la pendiente continúa, se satura o es en parte un efecto de N. X ≤ 11 sin recalcular con N ≳ 9·X. (Escrito antes de la búsqueda bibliográfica; ver «Actualización (8 dic 2026)».)

## Actualización (6 dic 2026, tarde): X = 31 con N = 340 (contraste de truncamiento)

| X | N | N/X | dps | λ_min | −log₁₀ λ_min | −log₁₀ err₁ | ceros consecutivos < 10⁻⁶ | T\* | T\*/X |
|---|---|---|---|---|---|---|---|---|---|
| 31 | 340 | 11.0 | 320 | 1.196·10⁻¹⁵⁵ | 154.92 | 150.93 | 166 | 344.7 | 11.12 |

1. **Predicción escrita antes de ver el dato.** Con N = 295 (N/X = 9.5) X = 31 daba −log₁₀ err₁ = 150.88 y −log₁₀ λ_min = 154.88. Esperaba un incremento de +0.03 a +0.12 dex (referencias: X = 29, N/X 9.0 → 11.0: +0.07; X = 23, N/X 8.3 → 10.9: +0.08). Criterio fijado de antemano: ≤ 0.12 → el truncamiento a N/X ≈ 9.5 es pequeño; ≥ 0.20 → hay que reajustar con puntos corregidos; entre medias, zona gris.
2. **Resultado.** N = 340 da 150.93 y 154.92: incrementos de **+0.05 y +0.04 dex**, dentro del rango previsto. El truncamiento a N/X ≈ 9.5 es de unos 0.05 dex en este punto. Sin raíces espurias.
3. **Ajuste con nueve puntos** (X = 13, 16, 17, 19, 23, 25, 29 con N = 320, 31 con N = 340, 37; sustituye al de la actualización anterior). −log₁₀ err₁: lineal 5.360·X − 15.23, rms 0.129; cuadrático 0.00206·X² + 5.2585·X − 14.096, rms 0.050, a₂ = +0.0021 ± 0.0003 (incertidumbre formal). −log₁₀ λ_min: lineal 5.366·X − 11.44, rms 0.113; cuadrático 0.00179·X² + 5.2779·X − 10.447, rms 0.045, a₂ = +0.0018 ± 0.0003. Predicción de este ajuste para X = 37 (err₁): 183.09 (lineal) y 183.28 (cuadrática); medido 183.25.
4. **Prueba de sensibilidad (corrección supuesta, no medida).** Sumando +0.05 dex a los puntos con N/X entre 9.2 y 9.5 (X = 16, 17, 19, 25, 37), el ajuste cuadrático da rms 0.032 y a₂ = +0.0021; con +0.10 dex, rms 0.038 y a₂ = +0.0022; el lineal se queda en rms 0.128 y 0.133. La curvatura no desaparece con esas correcciones; si acaso, aumenta ligeramente. Solo he medido el truncamiento en X = 23, 29 y 31.
5. **Alcance.** Una curvatura positiva y pequeña (≈ +0.002 dex por unidad de X²) sobrevive a los controles de truncamiento que he podido hacer. Sigue siendo una relación empírica de una construcción numérica, sin derivación teórica; la forma cuadrática es la mejor ajustada, no una ley establecida. Sin medir: el truncamiento de X = 16, 17, 19 y 25 a sus N, y el comportamiento de X = 41 en adelante.

## Actualización (7 dic 2026): X = 41 con N = 390

| X | N | N/X | dps | λ_min | −log₁₀ λ_min | −log₁₀ err₁ | ceros consecutivos < 10⁻⁶ | T\* | T\*/X |
|---|---|---|---|---|---|---|---|---|---|
| 41 | 390 | 9.5 | 430 | 1.331·10⁻²⁰⁹ | 208.88 | 204.86 | 245 | 464.1 | 11.32 |

1. **Predicción escrita antes de ver el dato** (ajuste de nueve puntos, X = 13 … 37, con X = 31 en N = 340), −log₁₀ err₁ / −log₁₀ λ_min: lineal 204.53 / 208.59, cuadrática 204.96 / 208.96; a N/X = 9.5 esperaba un valor unos 0.05 dex por debajo del límite en N → ∞. Criterio: dentro de ±0.15 de una forma decide por ella; ≥ 0.20 de ambas, replantear. Medido **204.86 / 208.88**: **+0.33 y +0.29 sobre la lineal (no pasa)** y −0.10 y −0.08 sobre la cuadrática (pasa). Sin raíces espurias. Es el segundo punto seguido (tras X = 37) en que la lineal falla y la cuadrática pasa.
2. **Diez puntos** (X = 13, 16, 17, 19, 23, 25, 29 con N = 320, 31 con N = 340, 37, 41). −log₁₀ err₁: lineal 5.367·X − 15.37, rms 0.150; cuadrático 0.00182·X² + 5.2693·X − 14.208, rms 0.050, a₂ = +0.0018 ± 0.0002 (incertidumbre formal). −log₁₀ λ_min: lineal 5.372·X − 11.56, rms 0.132; cuadrático 0.00160·X² + 5.2867·X − 10.538, rms 0.045, a₂ = +0.0016 ± 0.0002. Con un término cúbico: rms 0.038 y 0.035, con a₃ ≈ −6·10⁻⁵ en ambos.
3. **La curvatura estimada baja al añadir X = 41.** a₂ pasa de +0.0021 a +0.0018 (err₁) y de +0.0018 a +0.0016 (λ_min), y el coeficiente cúbico sale negativo: es compatible con que el crecimiento de la pendiente se frene. Pendientes locales de err₁ entre puntos consecutivos: 5.32 (13–16), 5.29 (16–17), 5.30 (17–19), 5.37 (19–23), 5.33 (23–25), 5.39 (25–29), 5.38 (29–31), 5.39 (31–37), 5.40 (37–41). La pendiente sube de ≈ 5.3 a ≈ 5.4; no puedo decir si satura. Si satura, el cuadrático sobrestima lejos de la muestra; sus valores para X = 43 y 50 (215.7 y 253.8 en err₁) son orientativos y no los uso como ley.
4. **Sensibilidad al truncamiento (corrección supuesta, no medida).** Sumando +0.05 dex a los puntos con N/X entre 9.2 y 9.5 (X = 16, 17, 19, 25, 37, 41), el cuadrático da rms 0.034 y a₂ = +0.0019; con +0.10 dex, rms 0.038 y a₂ = +0.0020; el lineal queda en rms 0.154 y 0.162.
5. **Alcance.** La forma cuadrática pasa tres contrastes seguidos con predicción escrita antes (X = 31, 37, 41) donde la lineal falla dos; con diez puntos entre X = 13 y 41 la pendiente local crece despacio y la curvatura estimada decrece. Sigue siendo una relación empírica de una construcción numérica, sin derivación teórica, y la forma funcional no está determinada: no distingo una cuadrática de una pendiente que satura. Sin medir: el truncamiento de X = 16, 17, 19, 25, 37 y 41 a sus N.

## Actualización (7 dic 2026, tarde): hipótesis e^(−4πX) y puntos bajos X = 5, 7, 9, 11

Puntos nuevos con N ≳ 9X (ficheros `y*_*.json`, calculados con `resolucion2.py`):

| X | N | N/X | dps | λ_min | −log₁₀ λ_min | −log₁₀ err₁ | ceros consecutivos < 10⁻⁶ | T\* |
|---|---|---|---|---|---|---|---|---|
| 5 | 60 | 12.0 | 80 | 1.124·10⁻¹⁷ | 16.95 | 13.53 | 5 | 32.9 |
| 7 | 80 | 11.4 | 100 | 7.813·10⁻²⁸ | 27.11 | 23.49 | 12 | 56.4 |
| 9 | 95 | 10.6 | 130 | 3.194·10⁻³⁸ | 37.50 | 33.77 | 21 | 79.3 |
| 11 | 110 | 10.0 | 150 | 1.176·10⁻⁴⁸ | 47.93 | 44.13 | 30 | 101.3 |

1. **Origen de la hipótesis (después de ver los datos; no es una predicción).** Con los diez puntos de X = 13 … 41, el ajuste −log₁₀ err₁ = s·X + c·ln X + d da s = 5.4586 ± 0.008 (para λ_min, 5.4531 ± 0.007); 4π/ln 10 = 5.4575, es decir, el error caería como e^(−4πX) por una potencia de X. Elegí 4π después de ver que la pendiente rondaba 12.4 nats por unidad de X, y no he descontado que pude comparar con otras constantes cercanas. Postdicción: ajustando solo hasta X = 29 con s = 4π/ln 10, predice X = 37 y 41 en 183.26 y 204.86 (medido 183.25 y 204.86); la cuadrática daba 183.56 y 205.41.
2. **Contraste hacia abajo con predicción escrita antes** (modelo con s = 4π/ln 10, c y d ajustados con X ≥ 13; umbral 0.15 dex). −log₁₀ err₁ / −log₁₀ λ_min: X = 7: 23.30 / 27.08, medido 23.49 / 27.11 (**+0.19** ❌ / +0.03 ✅); X = 9: 33.65 / 37.46, medido 33.77 / 37.50 (+0.12 ✅ / +0.04 ✅); X = 11: 44.11 / 47.95, medido 44.13 / 47.93 (+0.02 ✅ / −0.02 ✅); X = 5: err₁ 13.15, medido 13.53 (**+0.38** ❌); la predicción de λ_min en X = 5 (16.88; medido 16.95, +0.07) no estaba escrita antes y no cuenta. Resumen: λ_min acierta en X = 7, 9 y 11; err₁ acierta en X = 9 y 11 y falla en X = 5 y 7.
3. **Ajuste con catorce puntos (X = 5 … 41; hecho después).** −log₁₀ λ_min = (4π/ln 10)·X − 2.144·ln X − 6.921, rms **0.032** dex sobre unos 205 dex de rango; con s libre sale s = 5.4606 ± 0.0027 (sin término en 1/X), compatible con 4π/ln 10 = 5.4575 a 1.1σ (incertidumbre formal). Para err₁, con s = 4π/ln 10 y solo c y d el rms es 0.075 (falla a X pequeño); añadiendo un término e/X: −log₁₀ err₁ = (4π/ln 10)·X − 2.064·ln X − 11.326 + 4.43/X, rms **0.032**; con s libre, s = 5.4513 ± 0.0080. En el mismo rango el ajuste cuadrático da rms 0.22 y el lineal 0.51: **la forma cuadrática de la actualización anterior no se sostiene al incluir X pequeños**.
4. **La «pendiente creciente» tiene una lectura sencilla.** Con el término c·ln X, la pendiente local es s + c/X: con s ≈ 5.46 y c ≈ −2.1 vale 5.24 en X = 10, 5.32 en X = 15, 5.37 en X = 25 y 5.40 en X = 39, que es lo medido (de ≈ 5.3 a ≈ 5.4); tiende a s por abajo y no hay curvatura ilimitada.
5. **Alcance y cautelas.** Es un ajuste empírico con la constante 4π fijada tras ver los datos; las pruebas que valen son las de predicción escrita antes (punto 2): λ_min pasa en X = 7, 9 y 11; err₁ pasa en 9 y 11 y falla en 5 y 7, lo que obliga a añadir un término en 1/X. No tengo derivación teórica, y no distingo una corrección e/X de otras formas con catorce puntos. Persiste la cautela del truncamiento por N (medido +0.05 dex al pasar de N = 295 a 340 en X = 31; la comparación con AC-LG sugiere ≈ 0.2 dex a N/X ≈ 9.5, ver 8 dic).
6. **Predicciones nuevas** (14 puntos; −log₁₀ err₁ con e/X, −log₁₀ λ_min sin e/X): X = 43: 215.69 / 219.69; X = 47: 237.32 / 241.33; X = 50: 253.56 / 257.57; X = 60: 307.75 / 311.75; X = 100: 524.96 / 528.96 (el cuadrático daba 530.9 en err₁ para X = 100; en X = 50 la diferencia entre ambos modelos es de solo ~0.3 dex). Para X = 100 hacen falta bastante más de 530 dígitos. Sin medir.

## Actualización (8 dic 2026): lo que ya está en la literatura

Búsqueda hecha el 7 dic 2026 con resúmenes; el 8 dic contrasté AC-LG (arXiv:2611.13129v1), Groskin, Zhu, Suzuki y Connes §6.4 con el texto completo de cada artículo (HTML de arXiv pegado por el autor del repo). Fuentes: Andrews–Connes–La Gatta (AC-LG, arXiv:2611.13129), Connes (arXiv:2602.04022), Groskin (arXiv:2605.20224), Zhu (arXiv:2608.24827), Suzuki (arXiv:2610.32704) y Connes–Consani–Moscovici (arXiv:2511.22755, solo por su resumen y por mi reproducción en E23).

**Estado de cada cosa (cuatro categorías).**
- *Teorema o equivalencia (literatura):* QW_λ está relacionada con el operador de incertidumbre de Slepian (AC-LG); los autovalores diminutos obedecen la asintótica de Fuchs, δ_n(λ) ~ c_n·λ^(2n+1)·e^(−4πλ²), con X = λ². Connes–Kastoris acotan el menor autovalor: ε_λ ≤ C·δ₄(λ)·(log λ)³, es decir, del orden de X^(9/2)·e^(−4πX)·(ln X)³. Es una **cota superior**, no una igualdad.
- *Heurística de la literatura:* Connes (§6.4) da 1 − χ₂ ~ (2¹⁴/3)·√2·π⁵·e^(−4πλ² + (9/2)·L), con L = 2 log λ (la extracción del PDF es confusa; Groskin la reproduce así), para otro objeto (1 − χ₂, atribuido a Fuchs, ref. [47]); su relación con el menor autovalor ε(λ) se apoya en una coincidencia visual (Fig. 1, λ ≤ 14), no en una prueba. Groskin deduce de ahí log₁₀ ε(c = 100) ≈ −530.38, que coincide con mi cálculo de −log₁₀ δ₄ en X = 100 (530.38).
- *Resultado numérico propio:* los ajustes de este directorio (X = 5…41).
- *Interpretación:* que la constante que elegí tras ver los datos sea la de Fuchs. Es una coincidencia numérica con una constante teórica ya conocida; no es una derivación mía.

**Comparación con AC-LG** (texto completo de arXiv:2611.13129v1 contrastado el 8 dic 2026). −log₁₀ del menor autovalor par ε_λ(1). Para X ≤ 40, de su Tabla 1 con N = 960 (su tabla escribe «−log» sin base; es logaritmo natural, lo deduzco porque en X = 40 su Tabla 2 da ε/δ₄ = 11.12, es decir 203.67 dex, y 469.002/ln 10 = 203.68; lo convierto). Para X ≥ 50, de su Tabla 2 (cociente ε/δ₄ con el mayor N calculado) como −log₁₀ ε = −log₁₀ δ₄ − log₁₀(ε/δ₄), con δ₄ de la asintótica de Fuchs (ec. 3), que difiere del valor exacto en ≈ 0.01 dex a X ≥ 50 (a X = 250 coincide con su −log₁₀ δ₄ = 1347.21). Mi modelo, ajustado solo con X ≤ 41, sin retocar. Una versión anterior de este texto (v0.21) decía que las filas X = 200 y 300 no existen en el artículo: **era falso**, están en su Tabla 2; la herramienta de extracción las omitió y yo no lo comprobé.

| X | N | AC-LG −log₁₀ ε | mi modelo | modelo − AC-LG | ε/δ₄ (Tabla 2) | ε/(δ₄·log λ) |
|---|---|---|---|---|---|---|
| 5 | 960 | 17.04 | 16.92 | -0.12 | 7.06 | 8.77 |
| 9 | 960 | 37.60 | 37.49 | -0.12 | 8.11 | 7.38 |
| 22 | 960 | 106.71 | 106.52 | -0.20 | 9.17 | 5.93 |
| 40 | 960 | 203.68 | 203.47 | -0.21 | 11.12 | 6.03 |
| 50 | 1920 | 257.87 | 257.57 | -0.30 | 9.66 | 4.94 |
| 100 | 3000 | 529.29 | 528.96 | -0.33 | 12.27 | 5.33 |
| 150 | 3000 | 801.32 | 800.96 | -0.36 | 13.83 | 5.52 |
| 200 | 3200 | 1073.52 | 1073.22 | -0.30 | 18.07 | 6.82 |
| 250 | 5000 | 1346.01 | 1345.62 | -0.39 | 16.08 | 5.82 |
| 300 | 4800 | 1618.45 | 1618.10 | -0.35 | 19.02 | 6.67 |

Dentro de mi rango de ajuste (X = 5…40) el modelo queda 0.12–0.21 dex por debajo; fuera de él (X = 50…300, hasta 7 veces el rango), 0.30–0.39 dex. El signo es siempre el mismo, lo que cuadra con el truncamiento por N de mis datos: AC-LG indica que N debe superar ≈ 10 λ² (X = 40: de N = 480 a 960 sube 0.09 dex; en X = 50 estiman que faltan ≈ 0.2–0.3 nats, ≈ 0.1 dex, tras N = 960), y mis puntos están a N/X ≈ 9.5, así que una pérdida de ≈ 0.2 dex es plausible (más que el +0.05 que medí en X = 31 al pasar de N = 295 a 340; corrijo así mi estimación anterior). Sus valores a X ≥ 100 tampoco están convergidos (a X = 250, ε/δ₄ baja de 28.27 a 18.68 y a 16.08 con N = 3000, 4000, 5000).

**Lo que dicen ellos sobre el factor logarítmico.** ε/(δ₄·log λ) se mantiene entre 4.9 y 8.8 sin tendencia creciente (Dato 4.1; los valores a X grande son los menos convergidos); ε/(δ₄·(log λ)³) baja de 13.5 a 0.8, así que el exponente 3 de la cota (ec. 4) está lejos de ser agudo. Un ajuste ε/δ₄ ≈ C·(log λ)^p a igual N/X da p = 0.73, 0.54 y 0.37 para N/X = 16, 20 y 24: el exponente baja al reducirse el truncamiento y la razón crece más despacio que log λ. **Retiro mi «p ≈ 1»**: no está respaldado; lo que se puede decir es p < 1, sin determinar. Estatus en AC-LG: la cota superior con (log λ)³ es un teorema (ec. 4, Teorema 3.1, con Kastoris); la Hipótesis 3.4 (ec. 32) propone c·δ₄ⱼ(λ) ≤ ε_λ(j) ≤ C·δ₄ⱼ(λ)·log λ para λ ≥ λ₀, con cotas inferior y superior; es hipótesis, apoyada solo numéricamente (Sección 4).

**Mi ajuste a sus valores** (cálculo propio, ocho filas X = 5…40 de la Tabla 1 con N = 960): pendiente libre 12.5663 nats por unidad de X (4π = 12.5664; no estimé la incertidumbre) y coeficiente libre de ln X de −4.82. La cota teórica da δ₄ ∝ X^(9/2)·e^(−4πX) (ec. 3, constante exacta).

**Sobre los ajustes rivales:** el ajuste en ley de potencias de Groskin queda falsado por su propio dato en c = 100. La ley de Zhu con C = 2π² (ver abajo) cae fuera de su rango a partir de X ≈ 55 y la discrepancia con AC-LG crece: con N(T\*) suave da 526.0 en X = 100 (−3.3 dex respecto a AC-LG), 1379.3 en X = 250 (+33 dex) y 1669.0 en X = 300 (+50 dex). Es cálculo propio, y Zhu escribe que cuatro puntos con L ≤ 2 no bastan para separar lecturas alternativas.

**Lo que dicen Groskin, Zhu y Suzuki** (textos completos pegados por el autor del repo y contrastados el 8 dic 2026; son cifras de sus artículos, no verificadas por mí independientemente salvo donde se indica).
- *Groskin* (arXiv:2605.20224): reproducción independiente en Python/mpmath de la matriz de Connes–van Suijlekom, con cortes c = 13…67 y c = 100 (c es nuestro X). Reproduce el error del primer cero en c = 13 (N = 100): 2.005·10⁻⁵⁵, frente a ≈ 2.6·10⁻⁵⁵ (Connes), ≈ 2.5·10⁻⁵⁵ (CCM, introducción) y 2.44·10⁻⁵⁵ (CCM §6); los cuatro dentro de un factor 1.3. En c = 100, log₁₀|λ_min| vale −190.92, −247.19, −294.31 y −333.68 con N = 100, 150, 200, 250 (muy truncado). Sus extrapolaciones de Aitken dan −536.76 y −533.70, frente a −530.38 de la fórmula de Connes §6.4; AC-LG con N = 3000 da ≈ 529.3 y aún sube, de modo que ni confirma ni contradice esas extrapolaciones. Declara «no hay prueba; la contribución son datos numéricos reproducibles»; la convergencia de los ceros cuando c → ∞ está abierta; su ley de potencias 13.24·c^0.634 es una tasa a N finito, falsada en c = 100, N = 200.
- *Zhu* (Xuefeng Zhu, arXiv:2608.24827; antes lo llamé «Chuk» por error): cotas certificadas en ventanas [−L, L] (X = e^(2L)), con L entre 0.5 y 2.0. Cota inferior certificada Q(f) ≥ 8.9·10⁻¹⁸‖f‖² solo en L = 0.8; cotas superiores con aritmética de intervalos hasta 3.19·10⁻²⁸³ en L = 2 (X = 54.6). Propone, como **conjetura (12.1) con constante ajustada, no derivada**, −ln λ\*(L) ≈ 2π²·N(T\*)/ln N(T\*), T\* = 2πe^(2L); su cociente R₁ vale 1.015–1.027 en L = 1.4–2.0, ha sobrepasado 1 y sube despacio, y el propio artículo dice que cuatro puntos no separan esa lectura de otras. Teorema 1.3 (bajo RH): λ\*(L) ≤ exp(−L·e^L). **Comprobación independiente de mi modelo** (cálculo propio, mi modelo de X ≤ 41 evaluado en X = e^(2L), diferencia modelo − Zhu en dex para L = 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.4, 1.6, 1.8, 2.0): -0.26, -0.17, -0.17, -0.10, -0.15, -0.11, -0.07, -0.01, +0.10, +0.04, -0.01, -0.02. Incluye X < 5, fuera de mi rango de ajuste (sus valores de L ≤ 1.2 son de ensamblaje convergido; los de L ≥ 1.4, cotas superiores).
- *Suzuki* (arXiv:2610.32704): bajo RH, los autovalores positivos t_{a,n} de una extensión autoadjunta del operador de derivación sobre el espacio de la forma de Weil localizada convergen decreciendo a las ordenadas γ_n (Teorema 1.1), y los productos canónicos normalizados convergen a Δ_Γ (Teorema 1.2). No da tasa y no trata el decaimiento de λ_min. Sus tablas (a = ½ log X, N = 14–18, Mathematica a 140–180 dígitos) llegan a X = 11: d₆ = 1.03·10⁻¹⁷ con N = 18; X = 3 no está convergido (d₆ ≈ 1.03); números de condición de 4.7·10⁷ a 2.3·10³⁴, y dice que el acuerdo numérico «no debe interpretarse como cota rigurosa». Es otra formulación, no un contraste de nuestra ley.
- *Connes* (arXiv:2602.04022, §6.4; texto completo): la fórmula 1 − χ₂ ~ (2¹⁴/3)·√2·π⁵·e^(−4πe^L + (9/2)L), L = 2 log λ, es para 1 − χ₂; su relación con el menor autovalor ε(λ) se apoya en una «similitud llamativa» en la Figura 1 (cálculo numérico de [25]), no en una prueba.

**Qué cambia.**
1. Mi hipótesis e^(−4πX) **no es nueva**: la forma principal está en la literatura. Elegir 4π «después de ver los datos» resultó coincidir con una constante teórica; eso no convierte el ajuste en predicción mía.
2. X = 50 y X = 100 ya no hacen falta: AC-LG tiene X = 5…300 (Tablas 1 y 2; N hasta 5000), aunque a X ≥ 50 sin converger del todo en N.
3. Lo que podría quedar como aporte propio, sin afirmar novedad porque no he leído los textos: la reproducción independiente con código propio en un móvil (no es la primera: Groskin ya publica una reproducción independiente en c = 13 y un barrido hasta c = 100); la ley de err₁ con el término 4.43/X; la altura T\*/X ≈ 11; y las predicciones escritas antes de medir (λ_min en X = 7, 9, 11; los contrastes de X = 31, 37, 41).
4. T\* es el último cero consecutivo con error < 10⁻⁶ (umbral elegido por mí): no es un límite de convergencia ni una escala universal.
5. Contrastado el 8 dic con los textos completos: AC-LG (Tablas 1 y 2, ec. 3 y 4, Hipótesis 3.4, Dato 4.1), Groskin, Zhu, Suzuki y Connes §6.4. Corrección de v0.21: las filas X = 200 y 300 de AC-LG sí existen (Tabla 2). Pendiente: ninguna comprobación de bibliografía; sí, una lectura humana íntegra y el contraste con los códigos de los autores.

## Actualización (8 dic 2026, tarde): informe de verificación y contraste de err₁ y T\* con X = 250

**Verificación por segunda vía.** Un informe de lectura de los PDF completos hecho con Manus.ia (8 dic) coincide con mi lectura del HTML pegado en todo lo anterior: Tablas 1 y 2 de AC-LG (incluidas las filas X = 200, 250 y 300 y la fila X = 13, N = 1920), ec. (3), ec. (4) como teorema, Hipótesis 3.4 con cotas inferior y superior, Groskin (cifras de c = 13 y c = 100, Aitken, ajuste 13.24·c^0.634 falsado, correcciones de v4), Zhu (autor, Tablas 1 y 3, Conjetura 12.1 con constante «leída de la meseta», Teorema 1.3), Suzuki (Teoremas 1.1 y 1.2, sin tasa) y Connes §6.4 (fórmula para 1 − χ₂ y similitud visual con ε, sin igualdad). Dos matices del informe: la Tabla 1 de AC-LG no indica la base del «−log» (la deduje natural por consistencia con su Tabla 2; ver arriba), y las referencias [25] y [47] de Connes no se verificaron en origen. Ninguno de los cinco textos afirma ni que la ley completa −log₁₀ ε ≈ (4π/ln 10)·X − a·ln X − b sea nueva, ni que sea conocida, ni que esté refutada; lo que hay es la cota superior demostrada (ec. 4), la Hipótesis 3.4 (numérica, con cota inferior sin demostrar) y la coincidencia numérica de AC-LG hasta X = 300. Ninguno de los cinco trata una ley del error del primer cero ni una altura de ceros consecutivos T\*(X).

**Un dato de AC-LG sirve como contraste de mi ley de err₁ y de T\*.** En X = 250 (N = 4000 según su introducción; no comprobé la N exacta de su Tabla (51)) AC-LG da, para el primer cero, D₁ = −log₁₀ |t₁ − γ₁| = 1341.86 (Tabla (51)).
- *err₁.* Mi ley de err₁ (fijada en v0.19, commit 94b217c, con datos de X ≤ 41, antes de ver este dato; la cuenta la hice después) da 1341.67 en X = 250, una extrapolación de 6 veces el rango: diferencia **+0.19 dex**. Es una comprobación a favor, con una sola cifra y un solo cero.
- *Cociente err₁/λ_min.* Con ε de AC-LG a N = 4000 (1345.94) y a N = 5000 (1346.01), el cociente err₁/ε vale 10^4.08 y 10^4.15 (la primera con ε a N = 4000 y la segunda con ε a N = 5000; ε a N finito es cota superior). Mi ajuste daba ≈ 10^3.95 en X = 250 y 10^3.96–3.98 medido en X = 13–25. Es coherente con un cociente cercano a 4 dex, que no es una predicción que yo pueda separar de un cociente constante con una cifra.
- *T\*.* AC-LG afirma que todos los 2469 ceros de altura ≤ 3000 salen con ≥ 12 cifras correctas en X = 250. Como el error crece muy rápido con γ, eso implica una altura de ceros consecutivos a 10⁻⁶ de ≈ 3000 como mínimo, es decir T\*/X ≳ 12.0 en X = 250, frente a 11.3 en X = 41 (9.8 en X = 13). Es compatible con un T\*/X que crece despacio; **no** con una ley lineal exacta T\* ≈ 11.2·X, que subestimaría esa altura en ≥ 6 %. Mi texto sobre T\*/X ≈ 11 debe leerse así.

No cambia nada en lo ya dicho sobre novedad: no he visto estas leyes en los cinco textos, pero tampoco los he leído de forma exhaustiva. El resultado más fuerte hasta ahora es que la ley de err₁ extrapolada 6 veces coincide con un dato publicado a 0.2 dex.

## Actualización (31 dic 2026 – 1 ene 2027): ciclos preregistrados

El ciclo de `docs/PREREGISTRO_E28.md` (diez X no usados: 6, 10, 12, 14, 15, 18, 20, 21, 22, 26; N = 10X, dps = 8X+40) cerró el 31 dic 2026 con **10/10** dentro de tolerancia (λ_min y err₁ ≤ 0.091 dex, T* ≤ 5), con controles de N, dps+40 y segunda implementación: el truncamiento por N frenaba el acierto, no lo fabricaba. Veredicto en `VEREDICTO_CICLO_E28.md`. El pase de err₁ en X = 26 (124.07 con dps/2 = 124.0) fue sin margen y se anota como débil.

El ciclo 2 (X = 43–50 y salto a X = 100; `docs/PREREGISTRO_E28_CICLO2.md`, escrito antes de medir y subido tras 5/9 resultados) va 6/9 a 1 ene 2027: λ_min pasa en los seis; err₁ pasa en X = 43, 47 y 48 y falla muy fuera en 44–46 porque `tol = 10^(−dps//2)` (4X+20 dígitos) no resuelve el err₁ predicho (≈5.46X−13) para X ≳ 23: FAIL preregistrado con lectura «no informativo por diseño», y la re-extracción exploratoria desde los autovectores guardados (`diagnostico_err1.py`) da +0.047, +0.036 y +0.037 dex, el mismo sesgo ≈+0.04 del ciclo 1. T* pasa en cinco y queda +6.4 fuera en X = 48 (553.8 frente a 547.4), coherente con el T*/X creciente advertido el 8 dic: la recta preregistrada se queda corta. Detalle y cambio de motor a gmpy2 a mitad del ciclo en `docs/ENMIENDA_CICLO2_ERR1.md`. Antes de medir X = 100 hace falta enmienda previa de la tolerancia (con dps = 840, err₁ predicho ≈ 525 frente a tolerancia nominal de 420 dígitos).

## Qué significa y qué no

El «cómo» cuantitativo de esta construcción es una escalera geométrica: cada unidad de X añade ~5.3 – 5.4 dex de precisión (ley corregida; la pendiente local es s + c/X con s ≈ 5.46 y c ≈ −2.1, ver la «Actualización (7 dic 2026, tarde)»), el error crece como e^{~γ} con la altura, y por eso la altura reconstruida crece linealmente con X (≈ 10 X). Los autovalores forman también una escalera: el primer salto λ₁/λ₀ crece de 5.7 dex (X=5) a 8.2 dex (X=17), y los saltos siguientes disminuyen (X=17: 8.2, 7.4, 6.8, 6.3, 6.1 dex); no he buscado una explicación.

**No es una prueba ni un resultado sobre RH**: es una ley empírica de una construcción numérica, ajustada con X = 5–41 y N/X ≥ 9.0, sin derivación teórica. El decaimiento e^(−4πX) con potencia de X ya está en la literatura (ver «Actualización (8 dic 2026)»); no he visto publicados el ajuste de err₁ con término en 1/X ni la altura T\*, pero solo he leído resúmenes. Extrapolar a X grande es una hipótesis; la tabla de AC-LG la contrasta (ver 8 dic). Los ceros de referencia son los de `mp.zetazero`.

## Cómo reproducir

```bash
cd ley_resolucion
python3 resolucion.py 7  60  80  70  x7.json            # ~40 s
python3 resolucion.py 9  80 100 120  x9.json            # ~1.5 min
python3 resolucion.py 13 100 140 170 x13.json           # ~5 min en PC (más en móvil)
python3 resolucion.py 7  60  80  70  c7.json control    # control: pesos en n+1
python3 analisis.py .                                   # tabla y ajustes sobre los x*.json
```

Los 10 puntos de la tabla: X = 5 (N=70, dps 80, tmax 80), 7 (80, 100, 80), 8 (80, 100, 110), 9 (80, 100, 120), 11 (90, 130, 140), 13 (100, 140, 170), 16 (110, 170, 200), 17 (110, 180, 210), 19 (120, 190, 230), 23 (130, 230, 270); X = 23 tarda ~25 min en PC. Requisitos: `numpy`, `mpmath`. Ejecuciones nuevas: `python3 resolucion.py 23 190 230 270 x23_190.json` (~55 min en móvil) y `python3 resolucion.py 29 190 300 345 x29.json` (~70 min en móvil); `python3 contraste.py x29.json` compara con la ley ajustada con N ≤ 130. `analisis.py` ignora los `x*_*.json` (variantes de N), de modo que `x23_190.json` no entra en sus ajustes; `x29.json` (N = 190) sí entra, mezclado con los de N ≤ 130. Puntos de la ley corregida (`X N dps tmax`): `13 130 140 170`, `16 150 170 200`, `17 160 180 210`, `19 180 190 230`, `23 250 230 270`, `25 230 250 290`; en móvil, X = 19 (N = 180) tarda 22 min en construir la matriz, X = 25 (N = 230) 60 min y X = 23 (N = 250) ~75 min en total (aprox.). Ejecutar un solo cálculo a la vez: dos cálculos grandes en paralelo pueden ser matados por el sistema. `resolucion2.py` (6 dic) hace lo mismo con las integrales repartidas entre procesos (`PFI_WORKERS`, por defecto 4) y una caché reanudable: `python3 resolucion2.py 31 295 320 370 x31_295.json`; puntos nuevos (`X N dps tmax`): `29 320 300 345`, `31 295 320 370`, `37 350 390 440`.

## Pendiente

Derivar o refutar la ley (¿tiene una cota analítica tipo prolate?); N → ∞ (en X = 23, N = 130, 190 y 250 dan 107.13, 107.88 y 107.96; el límite parece ≈ 108.0); X = 43 – 50 con N ≈ 9.5·X para contrastar las predicciones del modelo e^(−4πX) (X = 50: err₁ 253.56, λ_min 257.57); X = 100 (> 520 dígitos; coste estimado de ~1 día en PC, sin medir; ya no necesario: AC-LG llega a X = 300 con N hasta 5000); si la pendiente de 0.42 dex/γ y T\*/X ≈ 10.4 son asintóticos; si el mismo ajuste vale con otros conjuntos de «primos» (por ejemplo, primos de un cuerpo de funciones).
