# Preregistro E28 — contraste fuera de muestra (versión congelada)

Fecha de congelación: 8 dic 2026. Autor: Benjamín Cabeza Durán (mechmind-dwv). Este documento se commitea **antes** de ejecutar ningún cálculo de esta tanda; el hash de ese commit y los hashes SHA-256 del código (`docs/SHA256_E28.txt`) son el sello de que las predicciones no se han tocado después.

## 1. Alcance (acotado a propósito)

Solo E28 (`ley_resolucion/`) y solo estas tres observables, que **no son intercambiables**:
1. −log₁₀ λ_min (menor autovalor de la matriz de Weil truncada).
2. −log₁₀ err₁ (error del primer cero de zeta, extraído de la raíz del polinomio del autovector).
3. T\* (altura γ del último cero de la serie inicial de ceros consecutivos reproducidos con error < 10⁻⁶).

No se afirma nada sobre RH, ni sobre una ley asintótica, ni sobre novedad. La forma principal e^(−4πX)·X^(9/2) de λ_min está en la literatura (Fuchs; Connes–Kastoris; Andrews–Connes–La Gatta); lo que se contrasta aquí es la ley *empírica* de este directorio, con sus términos subdominantes.

## 2. Definiciones

- X: corte de potencias de primo p^m ≤ X (entero); λ² = X. N: tamaño de la base trigonométrica par. dps: dígitos de mpmath (regla dps = 8X + 40). Todos los logaritmos son **decimales** (dex) salvo que se escriba ln.
- err₁ = mínimo |raíz real − γ₁| entre las raíces del polinomio racional construido con el autovector del menor autovalor.
- T\* = γ_k del último k tal que los k primeros ceros tienen error < 10⁻⁶ (sin saltos).
- Regla de truncamiento: N ≈ 10·X (N/X ≥ 9.5). AC-LG indica N ≳ 10 λ²; mis valores a N/X ≈ 9.5 pierden ≈ 0.2 dex respecto al límite N → ∞ (estimación; ver `ley_resolucion/README.md`). Las leyes siguientes se ajustaron en ese régimen, y por eso solo se comparan con corridas en ese régimen.
- Código: `ley_resolucion/resolucion2.py` (equivalente a `resolucion.py`: errores idénticos y autovalores iguales al nivel del ruido).

## 3. Leyes congeladas (todas **post-hoc**: ajustadas con datos ya vistos)

| Observable | Ley | Datos de ajuste | rms |
|---|---|---|---|
| −log₁₀ λ_min | (4π/ln 10)·X − 2.144·ln X − 6.921 | X = 5…41 | 0.032 dex |
| −log₁₀ err₁ | (4π/ln 10)·X − 2.064·ln X − 11.326 + 4.43/X | X = 5…41 | 0.032 dex |
| T\* | 12.04·X − 30.49 | X = 11…41 (N/X ≳ 9) | 1.4 (unidades de γ) |

La constante 4π se eligió después de ver los datos y resultó coincidir con la de Fuchs. Los coeficientes de la ley de T\* se reajustaron el 8 dic 2026 **después** de conocer un dato de AC-LG (ver §4); la forma anterior (T\* ≈ 11.5·X − 23) no se usa.

## 4. Contrastes ya hechos: NO cuentan como ciegos

- AC-LG, X = 250: error del primer cero D₁ = 1341.86 (arXiv:2611.13129, Tabla (51), N = 4000 según su introducción). La ley de err₁ (fijada en v0.19, commit 94b217c, antes de ver el dato) da 1341.67: +0.19 dex. Es un contraste **posterior**.
- AC-LG, X = 250: 2469 ceros hasta altura 3000 con ≥ 12 cifras ⇒ T\* ≳ 3014; la ley de T\* congelada da 2980 (−1.1 %). Contraste posterior, y la ley se reajustó después de verlo.
- Comparación de λ_min con las tablas de AC-LG (X ≤ 300) y de Zhu (X = e^(2L) ≤ 54.6): diferencias de −0.39 a +0.10 dex; también posterior.

## 5. Predicciones (puntos que no intervinieron en ningún ajuste)

X no usados hasta ahora: 6, 10, 12, 14, 15, 18, 20, 21, 22, 26. (Usados: 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 29, 31, 37, 41.)

| X | N | dps | −log₁₀ λ_min | −log₁₀ err₁ | T\* |
|---|---|---|---|---|---|
| 6 | 60 | 88 | 21.98 | 18.46 | 41.8 |
| 10 | 100 | 120 | 42.72 | 38.94 | 89.9 |
| 12 | 120 | 136 | 53.24 | 49.40 | 114.0 |
| 14 | 140 | 152 | 63.83 | 59.95 | 138.1 |
| 15 | 150 | 160 | 69.14 | 65.24 | 150.1 |
| 18 | 180 | 184 | 85.12 | 81.19 | 186.2 |
| 20 | 200 | 200 | 95.81 | 91.86 | 210.3 |
| 21 | 210 | 208 | 101.16 | 97.21 | 222.3 |
| 22 | 220 | 216 | 106.52 | 102.56 | 234.4 |
| 26 | 260 | 248 | 127.99 | 124.01 | 282.5 |

## 6. Criterios de éxito y fracaso (fijados antes de medir)

- λ_min y err₁: **pasa** si |medido − predicho| ≤ 0.10 dex (≈ 3 rms); **falla** si es mayor. Se reporta cada punto, no un promedio.
- T\*: **pasa** si |medido − predicho| ≤ 5 unidades de γ; **falla** si es mayor.
- Una ley «sobrevive» a la tanda si pasa en al menos 8 de los 10 puntos y ninguna desviación supera 3 veces su tolerancia. Si no, se reporta como refutada en este régimen y se documenta qué falló.
- Un fallo sistemático con el mismo signo se interpretará primero como truncamiento (ver §7) y se medirá, no se «corregirá» a posteriori.

## 7. Controles de truncamiento y precisión (se ejecutan y se reportan)

- Barrido de N a X fijo, **no** usados para el ajuste: X = 14 con N = 100, 140, 180; X = 20 con N = 140, 200, 260. Se reporta el incremento de −log₁₀ λ_min y de −log₁₀ err₁ por paso de N.
- Control de dps: una corrida (X = 14, N = 140) repetida con dps + 40; las diferencias deben ser ≤ el ruido ya medido (λ_min a nivel de ruido, errores idénticos).
- Segunda implementación: `resolucion.py` (serie) frente a `resolucion2.py` (paralela) en X = 14, N = 140 y X = 6, N = 60.

## 8. Qué se reporta y qué no se concluye

Se reportan **todas** las corridas, fallidas o no (procesos matados, repeticiones, tiempos), los valores crudos (`xX_N.json`, `.log`), los hashes de los datos y las versiones (Python, mpmath, plataforma, PFI_WORKERS). No se retiran puntos. Lo que no se concluye: nada sobre RH; nada sobre la forma asintótica a X grande (los puntos son X ≤ 26); y ninguna afirmación de novedad sin haber leído los textos completos de la literatura relevante.

## 9. Reproducibilidad

Antes de ejecutar: `python3 -V`, `python3 -c "import mpmath; print(mpmath.__version__)"`, `uname -a` y `sha256sum` del código y de los JSON existentes (en `docs/SHA256_E28.txt`). Después de ejecutar: `sha256sum` de los JSON nuevos. Las corridas están en el orden de la lista de §5.

Comandos (en `ley_resolucion/`):

```
python3 resolucion2.py 6 60 88 1e9 x6_60.json >> x6_60.log 2>&1
python3 resolucion2.py 10 100 120 1e9 x10_100.json >> x10_100.log 2>&1
python3 resolucion2.py 12 120 136 1e9 x12_120.json >> x12_120.log 2>&1
python3 resolucion2.py 14 140 152 1e9 x14_140.json >> x14_140.log 2>&1
python3 resolucion2.py 15 150 160 1e9 x15_150.json >> x15_150.log 2>&1
python3 resolucion2.py 18 180 184 1e9 x18_180.json >> x18_180.log 2>&1
python3 resolucion2.py 20 200 200 1e9 x20_200.json >> x20_200.log 2>&1
python3 resolucion2.py 21 210 208 1e9 x21_210.json >> x21_210.log 2>&1
python3 resolucion2.py 22 220 216 1e9 x22_220.json >> x22_220.log 2>&1
python3 resolucion2.py 26 260 248 1e9 x26_260.json >> x26_260.log 2>&1
```
