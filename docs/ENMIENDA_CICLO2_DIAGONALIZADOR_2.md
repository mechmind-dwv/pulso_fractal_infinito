# Enmienda 2 al diagonalizador del ciclo 2 de E28 — criterios corregidos y escalera de validación

Escrita el 2 de enero de 2027, antes de medir X=49, X=50 y X=100. No sustituye ningún resultado.

## Corrección de criterios (error del autor, declarado)
Los criterios 1 y 2 de la enmienda del 1 de enero (umbral 10^−(−log10 err₁ predicho + 10)) no son alcanzables por ningún diagonalizador para X ≳ 20: la precisión intrínseca del autovector de λ_min es ≈ dps + log10(λ₂−λ₁) dígitos (X=14: 95.9, observado 96.5; X=20: 112.6, observado 113.3; X=43: 174.0, umbral anterior 225.7). Se sustituyen por:
1. Diferencia máxima por componente del autovector ≤ 10^3 · 10^(−dps) / (λ₂−λ₁), con λ₁ y λ₂ del `.eig` sellado.
2. Si hay cotas de FLINT, radios ≤ el mismo umbral. Si no hay cotas, no se exige.
3. Sin cambio: err₁ re-extraído desde el `.eig` de FLINT coincide con el de la vía sellada a ≤ 0.01 dex.
La corrección se hace tras un intento sin resultado numérico (fallo de aislamiento), no tras ver un desacuerdo entre vías.

## Intentos anteriores (declarados)
Validación en X=43: 22 interrupciones por reinicios y una corrida completa que terminó en «failed to isolate eigenvalues» (1403 bits, 995 s).

## Escalera de validación
X=26 (referencia: `.eig` sellado del ciclo 1), luego X=33, luego X=43; cada paso solo si pasa el anterior. Precisión de partida 3.65 bits/dígito; si no aísla, una sola subida a 4.5 bits/dígito; si vuelve a fallar, FLINT se descarta para esa X. Se anotan bits mínimos y tiempo de cada paso.

## Lo que no cambia
Construcción de la matriz, parámetros, predicciones, tolerancias y criterios de pasa/falla del ciclo 2, fase de raíces (código sellado), enmienda ERR1. X=100 queda fuera.
