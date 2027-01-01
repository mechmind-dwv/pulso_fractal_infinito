# Enmienda al ciclo 2 de E28 — diagonalizador para X ≥ 49

Escrita el 1 de enero de 2027, antes de medir X=49, X=50 y X=100. No sustituye ningún resultado.

## Motivo
La fase `mp.eigsy` no tiene caché y necesita ≈85 min seguidos en X=49 (X=48 tardó ≈78 min). Las ventanas del ordenador de Muse son de ≈30 min y el relanzamiento idéntico no cierra.

## Cambio (único)
Para los X en que el relanzamiento idéntico no cierre, la diagonalización se hace con FLINT (`arb_mat.eig`, script `prueba_flint.py`) sobre la misma matriz Q reconstruida desde la caché y con el mismo dps, y el autovector se guarda en el mismo formato `.eig`. Construcción de la matriz, parámetros, predicciones, tolerancias, criterios y fase de raíces (código sellado) no cambian.

## Criterios de aceptación, fijados antes de correr
Se valida con X=43 (y X=48 si cabe en una ventana), comparando con el `.eig` sellado:
1. Diferencia máxima por componente del autovector ≤ 10^−(−log10 err₁ predicho + 10).
2. Radios de las bolas de FLINT ≤ el mismo umbral.
3. err₁ re-extraído desde el `.eig` de FLINT coincide con el de la vía sellada a ≤ 0.01 dex.
Si alguno falla, no se usa FLINT y se documenta.

## Registro
Se anota qué X corrió con qué diagonalizador (X=43–48: mpmath/gmpy2; los demás, según corresponda) y todas las caídas. Los resultados de X=49 y X=50 se informan como ciclo 2 normal, con la vía indicada.

## Lo que no cubre
X=100 (≈10 h; necesita plan propio y la enmienda de `tol`). El err₁ de X=49–50 seguirá sujeto a la enmienda ERR1; la lectura útil es la re-extracción exploratoria.
