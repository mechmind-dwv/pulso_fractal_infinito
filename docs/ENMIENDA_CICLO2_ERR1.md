# Enmienda al ciclo 2 de E28 — err₁, tolerancia del solver y X=100

Escrita el 1 de enero de 2027, tras cerrar X=43–47 (5 de 9). No sustituye ningún
resultado preregistrado: lo declara y lo explica.

## El fallo de err₁ es de diseño del instrumento

La regla `dps = 8X+40` es del preregistro v0.26 de Benjamín. El solver de raíces
de `resolucion2.py` usa `tol = 10^(−dps//2)`, es decir 4X+20 dígitos, mientras la
ley predice −log₁₀ err₁ ≈ 5.46X−13. Se cruzan hacia X≈23: por encima, el solver
no puede resolver el err₁ predicho.

- El pase de err₁ en X=26 del ciclo 1 (124.07 con dps/2 = 124.0) fue un pase sin
  margen: se anota como débil.
- El FAIL de err₁ en el ciclo 2 (2 de 5, umbral 80 %) se queda como FAIL
  preregistrado, con lectura «no informativo por diseño»: mide el instrumento,
  no la ley. λ_min y T* pasan 5/5 limpios.
- Los fallos son compatibles con el mecanismo, no una agrupación limpia en dps/2:
  X=44 (194.5 frente a 196) y X=46 (204.7 frente a 204) caen cerca; X=45
  (213.2 frente a 200) queda entre la tolerancia y la ley, como espera la
  convergencia superlineal de Anderson.

## Re-extracción exploratoria (la prueba que pesa)

Desde los autovectores guardados (.eig), a dps 700 y un paso de Newton desde γ₁
(script `diagnostico_err1.py`, 1 de enero de 2027):

| X | err₁ re-extraído | ley | dif. |
|---|---|---|---|
| 44 | 221.137 | 221.09 | +0.047 dex |
| 45 | 226.536 | 226.50 | +0.036 dex |
| 46 | 231.947 | 231.91 | +0.037 dex |
| 47 | 237.315 | 237.32 | −0.005 dex |

Mismo sesgo positivo ≈+0.04 dex del ciclo 1, mantenido a más de 220 dígitos.
Es repetición exploratoria con enmienda, nunca sustitución del FAIL preregistrado.

## Cambio de motor a mitad del ciclo

La diagonalización de X=43 cayó cuatro veces por reinicios del ordenador de
Muse. Desde entonces el ciclo corre con un intérprete con gmpy2 (mpmath 1.4.1,
backend gmpy), mismo código sellado y mismos parámetros. Validación: X=14
completo idéntico dígito a dígito; X=26 idéntico reutilizando autovector
guardado (valida raíces a dps 248, no diagonalización). La re-extracción de
err₁ a 220+ dígitos coincidiendo con la ley a 0.04 dex es evidencia adicional
del motor, con la circularidad declarada de comparar contra la propia ley.
Validación fuerte pendiente, prioridad baja: X=26 sin autovector guardado.

Qué corrió con qué motor: X=43 integrales con el intérprete del sistema y
diagonalización final con gmpy2; X=44 en adelante, todo con gmpy2.

## X=100: enmienda previa obligada

Con dps=840 la tolerancia nominal es 420 dígitos y la ley predice err₁ ≈ 524.96:
saldría FAIL por diseño otra vez. λ_min (≈529) y T* no se ven afectados.
Antes de medir X=100 se propone una enmienda que fije `tol = 10^−(dps−30)` en
`resolucion2.py` (una línea), escrita antes de medir, con el resultado de
err₁ informado aparte del preregistrado. Pendiente de decisión de Benjamín.

## Marca de tiempo

El preregistro del ciclo 2 se escribió el 31 de diciembre de 2026 antes de
medir, en el ordenador de Muse, y no está subido a GitHub. Su marca externa
empieza cuando se suba, declarando la fecha real y que se sube tras 5/9
resultados. Decisión de Benjamín.
