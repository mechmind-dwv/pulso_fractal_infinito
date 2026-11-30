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

1. **El error del primer cero y el menor autovalor caen exponencialmente en X.** −log₁₀ err₁ = 5.245 X − 13.46 y −log₁₀ λ_min = 5.264 X − 9.89, ajustados con X = 8…23 (rms 0.09 dex sobre un rango de 80 dex): unos **5.25 órdenes de magnitud, 12.1 nats, por cada unidad de X**. Además err₁ ≈ 10^3.9 · λ_min (la diferencia pasa de 3.4 a 3.96 dex al crecer X).
2. **El error crece exponencialmente con la altura del cero**: 0.40–0.43 dex por unidad de γ (≈ e^{0.9–1.0 γ}); es un ajuste aproximado, con curvatura al saturar cerca de 10⁻³.
3. **La altura resuelta es lineal en X**: T\* ≈ 11.5 X − 23 (X ≥ 11); T\*/X sube de 6.6 a 10.4 y se queda en 10.4 en X = 19 y 23 (dos puntos: no afirmo que sea el límite).
4. **Ceros por potencia de primo**: 1.25 (X=5), 3.0 (X=9), 4.7 (X=13), 7.9 (X=23). Cada potencia de primo «compra» más ceros cuanto mayor es X.

**Predicción fuera de muestra** (escrita antes de ejecutar X = 19 y 23, ajustando solo con X = 9, 11, 13, 16, 17): −log₁₀ err₁ = 86.22 y 107.24; medido 86.31 y 107.13 (error de 0.09 y 0.11 dex). Predicción pendiente: λ_min(100) ≈ 10⁻⁵¹⁶, es decir, X = 100 necesita bastante más de 520 dígitos (compatible con la observación previa de que con 300 no basta).

**Control.** Con los mismos pesos ln p desplazados a n+1 (no son potencias de primo), X = 13: el menor autovalor es **−0.78** (la forma deja de ser positiva), se reproducen 0 ceros y salen 17 raíces espurias. La positividad con autovalor exponencialmente pequeño es propia de las potencias de primo auténticas.

**Sensibilidad a N** (truncamiento de la base). X = 13: err₁ = 2.60·10⁻⁵⁵ (N=100), 2.29·10⁻⁵⁵ (N=130); Connes–Consani–Moscovici dan 2.44·10⁻⁵⁵ (N=120). X = 9: 2.2, 1.7 y 1.6·10⁻³⁴ con N = 50, 80, 120 (CCM: 1.58·10⁻³⁴). El ruido de N es de ~0.05–0.1 dex, del orden del rms del ajuste.

## Qué significa y qué no

El «cómo» cuantitativo de esta construcción es una escalera geométrica: cada unidad de X añade ~5.25 dex de precisión, el error crece como e^{~γ} con la altura, y por eso la altura reconstruida crece linealmente con X (≈ 10 X). Los autovalores forman también una escalera: el primer salto λ₁/λ₀ crece de 5.7 dex (X=5) a 8.2 dex (X=17), y los saltos siguientes disminuyen (X=17: 8.2, 7.4, 6.8, 6.3, 6.1 dex); no he buscado una explicación.

**No es una prueba ni un resultado sobre RH**: es una ley empírica de una construcción numérica, ajustada con X ≤ 23 (N ≤ 130), sin derivación teórica. No sé si esta cuantificación está publicada o se sigue de resultados conocidos sobre la positividad de Weil o sobre funciones de banda limitada; no la he visto en lo que he leído (la Introducción y el Teorema 1.1 de arXiv:2511.22755 y sus cifras para X = 9 y 13, reproducidas en E23). Extrapolar a X grande es una hipótesis, que la predicción de X = 100 permitiría contrastar. Los ceros de referencia son los de `mp.zetazero`.

## Cómo reproducir

```bash
cd ley_resolucion
python3 resolucion.py 7  60  80  70  x7.json            # ~40 s
python3 resolucion.py 9  80 100 120  x9.json            # ~1.5 min
python3 resolucion.py 13 100 140 170 x13.json           # ~5 min en PC (más en móvil)
python3 resolucion.py 7  60  80  70  c7.json control    # control: pesos en n+1
python3 analisis.py .                                   # tabla y ajustes sobre los x*.json
```

Los 10 puntos de la tabla: X = 5 (N=70, dps 80, tmax 80), 7 (80, 100, 80), 8 (80, 100, 110), 9 (80, 100, 120), 11 (90, 130, 140), 13 (100, 140, 170), 16 (110, 170, 200), 17 (110, 180, 210), 19 (120, 190, 230), 23 (130, 230, 270); X = 23 tarda ~25 min en PC. Requisitos: `numpy`, `mpmath`.

## Pendiente

Derivar o refutar la ley (¿tiene una cota analítica tipo prolate?); N → ∞ para separar el truncamiento; X = 29–31 y X = 100 (> 520 dígitos); si la pendiente de 0.42 dex/γ y T\*/X ≈ 10.4 son asintóticos; si el mismo ajuste vale con otros conjuntos de «primos» (por ejemplo, primos de un cuerpo de funciones).
