# Preregistro E28, ciclo 2 — X = 43–50 y salto a X = 100

Escrito el 31 de diciembre de 2026, antes de ejecutar ningún cálculo de esta tanda,
tras cerrar el ciclo 1 con 10 de 10 puntos dentro de tolerancia
(ver `VEREDICTO_CICLO_E28.md`). Autor del programa: Benjamín Cabeza Durán
(mechmind-dwv). Encargo: «Ahora, el siguiente trabajo! X=43–50 y el salto a X=100»
(31 de diciembre de 2026).

## Leyes congeladas (las mismas del ciclo 1, sin reajustar con los datos nuevos)

| Observable | Ley |
|---|---|
| −log₁₀ λ_min | (4π/ln 10)·X − 2.144·ln X − 6.921 |
| −log₁₀ err₁ | (4π/ln 10)·X − 2.064·ln X − 11.326 + 4.43/X |
| T* | 12.04·X − 30.49 |

Régimen: N = 10·X, dps = 8X + 40, código sellado `resolucion2.py`
(hash verificado contra `docs/SHA256_E28.txt` del repo), PFI_WORKERS=4,
ejecución en el ordenador de Muse con caché reanudable y vigilancia de caídas.
Las desviaciones del ciclo 1 salieron todas positivas (+0.005 a +0.091 dex) y los
controles de N mostraron truncamiento decreciente; no se corrige nada a posteriori.

## Predicciones (escritas antes de medir)

| X | N | dps | −log₁₀ λ_min | −log₁₀ err₁ | T* |
|---|---|---|---|---|---|
| 43 | 430 | 384 | 219.69 | 215.69 | 487.2 |
| 44 | 440 | 392 | 225.10 | 221.09 | 499.3 |
| 45 | 450 | 400 | 230.51 | 226.50 | 511.3 |
| 46 | 460 | 408 | 235.92 | 231.91 | 523.3 |
| 47 | 470 | 416 | 241.33 | 237.32 | 535.4 |
| 48 | 480 | 424 | 246.74 | 242.74 | 547.4 |
| 49 | 490 | 432 | 252.15 | 248.15 | 559.5 |
| 50 | 500 | 440 | 257.57 | 253.56 | 571.5 |
| 100 | 1000 | 840 | 528.96 | 524.96 | 1173.5 |

## Criterios (fijados antes de medir, los mismos del ciclo 1)

- λ_min y err₁: pasa si |medido − predicho| ≤ 0.10 dex; falla si es mayor.
- T*: pasa si |medido − predicho| ≤ 5 unidades de γ; falla si es mayor.
- La ley sobrevive a la tanda si pasa en al menos 8 de los 9 puntos y ninguna
  desviación supera 3 veces su tolerancia. X=100 se reporta además por separado
  como salto de régimen: si solo falla él, se documenta como límite del régimen,
  no se retira el punto.
- Se reportan todas las corridas, fallidas o no, con interrupciones, tiempos,
  hashes de los JSON y versiones. Ningún punto se retira.
- No se concluye nada sobre RH ni sobre novedad sin leer los textos completos
  de la literatura relevante.
