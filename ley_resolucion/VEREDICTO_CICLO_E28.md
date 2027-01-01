# Veredicto del ciclo preregistrado E28 — pulso_fractal_infinito

Ejecutado en el ordenador de Muse el 31 de diciembre de 2026, por decisión de Benjamín
(«Corre X=22 y X=26 en tu ordenador», 30 dic; «Dale caña», 31 dic). Código sellado
verificado por hash contra `docs/SHA256_E28.txt` antes de lanzar. Python 3.12.3,
mpmath 1.2.1, PFI_WORKERS=4. Predicciones y tolerancias de `docs/PREREGISTRO_E28.md`
(§5–§6): λ_min y err₁ pasan si |medido − predicho| ≤ 0.10 dex; T* pasa si ≤ 5;
la ley sobrevive si pasa en al menos 8 de 10 puntos y ninguna desviación supera
3 veces su tolerancia.

## Principales: 10 de 10

| X | −log₁₀ λ_min medido | predicho | dif. | −log₁₀ err₁ medido | predicho | dif. | T* medido | predicho | dif. |
|---|---|---|---|---|---|---|---|---|---|
| 6 | 22.069 | 21.98 | +0.089 | 18.532 | 18.46 | +0.072 | 43.3 | 41.8 | +1.5 |
| 10 | 42.749 | 42.72 | +0.029 | 38.982 | 38.94 | +0.042 | 92.5 | 89.9 | +2.6 |
| 12 | 53.291 | 53.24 | +0.051 | 49.468 | 49.40 | +0.068 | 116.2 | 114.0 | +2.2 |
| 14 | 63.850 | 63.83 | +0.020 | 59.987 | 59.95 | +0.037 | 138.1 | 138.1 | 0.0 |
| 15 | 69.165 | 69.14 | +0.025 | 65.286 | 65.24 | +0.046 | 147.4 | 150.1 | −2.7 |
| 18 | 85.197 | 85.12 | +0.077 | 81.281 | 81.19 | +0.091 | 184.9 | 186.2 | −1.3 |
| 20 | 95.844 | 95.81 | +0.034 | 91.910 | 91.86 | +0.050 | 209.6 | 210.3 | −0.7 |
| 21 | 101.165 | 101.16 | +0.005 | 97.223 | 97.21 | +0.013 | 219.1 | 222.3 | −3.2 |
| 22 | 106.586 | 106.52 | +0.066 | 102.637 | 102.56 | +0.077 | 233.7 | 234.4 | −0.7 |
| 26 | 128.040 | 127.99 | +0.050 | 124.067 | 124.01 | +0.057 | 282.5 | 282.5 | 0.0 |

Todas las desviaciones de λ_min y err₁ salen positivas: fallo sistemático de signo,
que el preregistro (§6) manda interpretar primero como truncamiento y medir.

## Controles (§7)

- **Barrido de N, X=14:** N=100 → λ 63.785, err₁ 59.922; N=140 → 63.850, 59.987
  (+0.065 dex); N=180 → 63.886, 60.023 (+0.036 dex). El truncamiento existe,
  decrece con N y empuja los valores hacia arriba.
- **Barrido de N, X=20:** N=140 → λ 95.714, err₁ 91.780; N=200 → 95.844, 91.910
  (+0.130 dex); N=260 → 95.879, 91.944 (+0.035 dex).
- **Control de dps:** X=14, N=140 con dps=192 frente a 152: valores idénticos a
  todos los dígitos impresos (λ 63.85011657432146, err₁ 59.986984203136046 en ambas).
  La precisión no es el cuello de botella.
- **Segunda implementación:** `resolucion.py` (serie) frente a `resolucion2.py`
  (paralela) en X=14 y X=6: JSON idénticos byte a byte (mismo SHA-256).

Lectura del signo sistemático: subir N aumenta λ_min y err₁ medidos, en la misma
dirección que las desviaciones positivas frente a predicción. El truncamiento a
N=10X no fabricó el acierto; lo frenó. Corregir a posteriori no está permitido por
el preregistro y no se hace: se reporta medido.

## Interrupciones (todas reportadas, ningún punto retirado)

Reinicios del ordenador de Muse mataron el proceso en silencio varias veces:
X=22 con 98/662 integrales (30 dic, noche), otra vez con 449/662 (31 dic 01:22),
X=26 al arrancar (31 dic 03:34), el runner durante X=18 (31 dic, mañana) y durante
el control x14_180 (31 dic, mañana). Cada vez se reanudó desde la caché reanudable
del propio script, sin repetir integrales ni cambiar parámetros. Vigilancia de
caídas cada 15 minutos desde el 31 dic por la mañana, pedida por Benjamín.

## Veredicto

La ley e^(−4πX) **sobrevive al ciclo preregistrado**: 10 de 10 puntos dentro de
tolerancia, ninguna desviación por encima de 0.091 dex. Sigue siendo una ley
empírica sin derivación teórica, en el régimen X ≤ 26; no dice nada sobre la
Hipótesis de Riemann ni sobre la forma asintótica a X grande, y la novedad frente
a Fuchs/Slepian y Andrews–Connes–La Gatta sigue sin establecerse hasta leer los
textos completos. Siguiente trabajo de la ruta: X=43–50 y el salto a X=100.
