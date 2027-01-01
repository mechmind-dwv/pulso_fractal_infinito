<div align="center">

# El pulso fractal del infinito

### Una lectura geométrica y espectral de la Hipótesis de Riemann

**PFI-01** · Programa de investigación computacional · **v0.27**

*Benjamín Cabeza Durán*

</div>

---

## Qué es

Un **pipeline computacional abierto** que mide la estructura estadística de los ceros no triviales de ζ(s) y la compara con predicciones teóricas cerradas (GUE, Poisson, Selberg, Berry). No es una demostración: es un instrumento que dice qué se puede afirmar con los datos y qué no.

> *"Nada de esto demuestra ni refuta la Hipótesis de Riemann."*

---

## Novedades de las v0.5 y v0.6: del «qué» al «cómo» (ensayos E10–E22)

Los ceros ya están medidos; aquí se pregunta de dónde sale esa estructura. Cada ensayo lleva dato, teoría exacta y un control. Detalle en `docs/ENSAYOS.md`, `ensayo3_enteros_y_ceros/README.md` y `analisis_avanzado/README.md`.

| Ensayo | Resultado | Tipo |
|---|---|---|
| SYK N=22 frente a los ceros | Misma clase GUE en ⟨r⟩, P(s), Δ₃ y R₂ (RMS 0.020; control N=16 GOE: 0.089). Comparten clase estadística, **no origen** | Positivo |
| `xp` en una caja (Berry–Keating) | Da un peine rígido (⟨r⟩ = 1), no GUE. Parte del artefacto de rejilla está documentado | Negativo |
| Jacobi inverso con 80 ceros | Indistinguible de GUE (rms 3.02 frente a 3.70 ± 0.38). No identifica un operador | Negativo |
| Positividad de Weil | La matriz construida con primos (más los términos arquimediano y de polos) coincide con la de los ceros a 1e-10; autovalor mínimo > 0 | Positivo (comprobación, no prueba) |
| ψ(x) desde los ceros | Error RMS de reconstrucción: 0.743 con 10 ceros, 0.022 con 10⁵; control con γ al azar ≈ 2.5 | Positivo |
| Enteros → ceros (`ensayo3_enteros_y_ceros/`) | Con M = N_RS = ⌊√(t/2π)⌋ enteros se fijan el 96.8 % de los ceros a t = 10⁴ | Positivo |
| GUE + primos insertados | Falla: ⟨r⟩ baja a 0.580 y el «silencio» de la suma sobre ceros es 2.68 frente a 0.01 en los ceros reales | Negativo |
| Riemann–Siegel con C₀ | Reproduce las posiciones de los ceros a ≲ 1.5×10⁻⁴ espaciados y el silencio (0.010–0.014, igual que los reales). Propiedad conocida, aquí cuantificada | Positivo |
| E18: x^(−1/2)(ψ(x) − x) hasta 10⁷ | Ver abajo. Barrido en K: RMS 0.078 (100 ceros) → 0.002 (10⁶ ceros) | Positivo |
| E19: ceros frente a CUE de tamaño efectivo | La correlación de espaciados a 10¹²–10²² sigue a CUE(N_eff) (Bogomolny et al. 2006) y tiende a GUE; no explica el ⟨r⟩ alto a t bajo | Parcial |
| E20: corrección de Bogomolny–Keating a R₂(s) | La primera corrección sobrecorrige a t ≲ 10⁶: la amplitud medida es 0.35–0.48 de la prevista y sube con la altura. A 10¹²–10²² la corrección queda bajo el ruido de una ventana. No refuta BK | Negativo/parcial |
| E21: fórmula completa de Bogomolny–Keating para R₂(s) | Sin expandir y sin parámetros (solo primos y ζ(1+iε)), reproduce R₂ de los ceros a t bajo: χ²/bin 1.4 frente a 7.8 de GUE (t ≈ 4×10⁴) y 3.7 frente a 31.6 (t ≈ 6.5×10⁵). El primer orden de E20 fallaba por no converger el desarrollo en 1/ρ². Resultado conocido en esencia; aquí reproducido. Es una heurística de BK truncada en primos y potencias, no una fórmula exacta de los ceros | Positivo |
| E22: pico K(τ = 1) ≈ 41 | Identidad exacta K(1) = \|Σ e^{2πi dₙ}\|²/N con dₙ el conteo de Turing; refleja que Var S(t) ≈ 0.11 es pequeña (Selberg), no un artefacto de discretización | Positivo |

### E18. La oscilación de los primos con 100 ceros

`psi_escalada.py` (solo numpy; matplotlib únicamente para dibujar). D(x) = (ψ(x) − x)/√x, con ψ exacta por criba hasta 10⁷.

| | valor |
|---|---|
| rango de D | [−0.770, 0.673] |
| RMS(D − fórmula explícita con 100 ceros) | 0.078 |
| RMS(D − control con 100 γ al azar) | 0.325 |
| RMS(D) | 0.243 |
| máx. \|D\| con x ≥ 101 | 0.757 |

La cota condicional a RH, ln x (ln x − ln ln x)/(8π) para x ≥ 101 (Schoenfeld y Grenié–Molteni; leída en arXiv:2312.05628, no rederivada), vale 8.55 en x = 10⁷; el máximo medido es el 94.7 % de la cota, en x ≈ 101, y queda muy por debajo después. Cumplir una cota **condicional** a RH no prueba RH; hasta 10⁷ no podía ser de otro modo.

Una nota de método: una primera ejecución dio un cociente 1.971 contra ln²x/8π. Era un artefacto: esa cota solo vale desde x ≈ 73.2 y la rejilla empezaba en x = 20.

**Corrección de afirmaciones anteriores:** el ruido de K(τ) en SYK es ±0.3–0.5 (antes escribí ±0.05–0.1); una estimación mía de |S| ≈ 0.7 para Riemann–Siegel con M = N_RS resultó ser 1.40 al medirla.

---

### E23. Los ceros desde los primos (forma de Weil, Connes–Consani–Moscovici)

`connes_zst.py` (numpy) y `connes_mp.py` (mpmath). Se construye la forma cuadrática de Weil QW_λ con la suma truncada sobre potencias de primos p^m ≤ X **más** los términos arquimediano y de polos (W₀,₂) de la fórmula explícita, en una base de senos/cosenos sobre [0, ln X]; el autovector del menor autovalor da una función racional Σ cₙ/(z − 2πn/L) cuyas raíces reales se comparan con los ceros de Riemann.

| Configuración | Resultado |
|---|---|
| X = 13, N = 40, doble precisión | 34–35 raíces según la máquina; 21–22 ceros a < 10⁻⁶; algunas raíces espurias |
| X = 13, N = 40, 120 dígitos (`connes_mp.py 13 40 120`) | 28 raíces en (0, 97), **todas** ceros de Riemann, 0 espurias; 27 de 28 a < 10⁻⁶; 10 a < 10⁻³⁰ |
| X = 30, N = 60, 150 dígitos (`connes_mp.py 30 60 150`, ~70–210 s) | 33 raíces en (0, 110), **todas** ceros de Riemann, 0 espurias; los 33 a < 10⁻⁶ y 30 a < 10⁻³⁰ (6×10⁻⁹⁵ en el primero, 5×10⁻³² en el 30.º) |
| X = 13, N = 120, 200 dígitos (`connes_mp.py 13 120 200`, ~6 min) | Primer cero a **2.44×10⁻⁵⁵** y 50.º a **2.04×10⁻³**: las dos cifras que da el artículo (arXiv:2511.22755, tabla de λ = √13) |
| X = 9 (λ = 3), N = 120 | Primer cero a 1.58×10⁻³⁴ y cero 20 a 2.42×10⁻⁷; el artículo da 1.6×10⁻³⁴ y 2.4×10⁻⁷ (figura 1) |
| X = 50, N = 190, 260 dígitos (solo mi entorno, ~20 min) | 138 de 140 ceros en (0, 304) a < 10⁻⁶ (132 a < 10⁻³⁰), 0 espurias; los 2 que faltan estaban junto a un polo y los descartaba el barrido (corregido en la v2: X = 50, N = 95 da los 53 ceros de (0, 152)). Errores de ~10⁻¹⁰⁰ hasta t ≈ 200 |
| X = 100, N = 200, 260 dígitos (solo mi entorno) | 119 de 120 ceros a < 10⁻⁶, pero los autovalores de QW (10⁻²⁶⁰) llegan al suelo de precisión y salen 3 raíces espurias bajo el primer cero. Hacen falta más de ~300 dígitos |
| Precisión por cero (mpmath) | 7×10⁻⁵⁰ (k=1), 4.5×10⁻²⁸ (k=12), 5.6×10⁻¹⁷ (k=20), 3.8×10⁻¹¹ (k=25), 1.6×10⁻⁶ (k=28) |
| Menores autovalores de QW | 9.5×10⁻⁵⁴, 7.7×10⁻⁴⁷, 1.5×10⁻⁴⁰, … (a 10⁻¹³ la doble precisión no los separa del ruido) |
| Control (`connes_zst.py … control`) | Falla |

Reproducido de forma idéntica en dos máquinas (la mía y Termux), tanto X = 13 como X = 30. **Alcance:** es mi ruta de cálculo (raíces de la función racional), no el operador con perturbación de rango uno del artículo (arXiv:2511.22755); no he verificado su Teorema 1.1 ni la autoadjunción. Sí reproduzco sus cifras numéricas (primer cero y cero 50 con X = 13, N = 120; primer cero y cero 20 con X = 9), lo que indica que mi ruta y su operador dan los mismos autovalores. A altura alta aparecen raíces espurias y fallan algunos ceros (con X = 13, los ceros fiables llegan hasta el 40 aprox.). El artículo es una reformulación de RH, no una prueba. Las fórmulas se copiaron de una versión HTML parcial.

---

### E24. El matroide de dependencia racional de los ceros

`matroide_li.py` (mpmath, PSLQ). Se buscan relaciones lineales enteras entre las ordenadas γₙ: la hipótesis de independencia lineal (LI) equivale a que el matroide de dependencia sobre ℚ sea el libre.

| Prueba | Resultado |
|---|---|
| 113 subconjuntos de 8 ceros (80 dígitos, coeficientes ≤ 10⁵) | 0 relaciones |
| 109 subconjuntos de 12 ceros (120 dígitos, coeficientes ≤ 10⁴) | 0 relaciones |
| Primeros 4, 6, 8, 10, 12 ceros | 0 relaciones |
| Control: reales al azar de precisión completa | 0 relaciones |
| Control: relación plantada 3γ₁ − 2γ₂ + 5γ₃ − γₖ = 0 | Recuperada exacta |

Resultado nulo y esperado: matroide libre dentro del alcance del método (≈ 8–12 términos, coeficientes ≤ 10⁴–10⁵). No prueba LI, que es una conjetura abierta (la equivalencia con el matroide libre es definicional y exige todos los subconjuntos finitos). Reproducido en dos máquinas. Corrección propia: el primer control al azar usaba reales de 53 bits, que sí tienen relación entera.

---

### E25. Grafo cuántico con longitudes ln p: GUE por simetría, no por aritmética

`grafo_controles.py` (numpy). Grafo completo K₆ con aristas de longitud ln p (primeros 15 primos) y dispersión de Haar en cada vértice. Niveles = ceros exactos de f(k) = ∏ sen(θⱼ/2), con el recuento validado contra la ley de Weyl (cociente 1.000).

| Longitudes de arista | ⟨r⟩ (40 realizaciones, k ≤ 60) |
|---|---|
| ln p (primos) | 0.6004 ± 0.0017 |
| Al azar, misma media | 0.5990 ± 0.0016 |
| ln n, n = 2..16 (dependientes) | 0.6000 ± 0.0017 |
| ln p con S simétrica (TRS intacta) | 0.5310 ± 0.0014 |

Referencias: GUE 0.5996, GOE 0.5307. La clase la fija la simetría de la matriz de dispersión, no que las longitudes sean ln p. Misma conclusión que E06 y E13: misma clase estadística, no origen. Resultado nulo y esperado (grafos con simetría temporal rota dan GUE). Reproducido en dos máquinas. Tres scripts previos de grafos se descartaron por falta de control y de validación del recuento de niveles.

---

### E26. P(s) de los ceros a t bajo frente a GUE y a CUE de tamaño finito

`ps_bbl.py` y `var_alturas.py` (numpy). P(s) = d²E/ds² con E(s) = det(1 − K) por Nyström; núcleo seno (GUE) o núcleo CUE con N continuo. El método da χ²/bin ≈ 1.7 sobre datos simulados cuya P(s) se conoce (suelo).

| | χ²/bin frente a GUE | frente a CUE N = 4 | var(s) |
|---|---|---|---|
| 10⁵ ceros, t ≈ 4×10⁴ | 27.7 | 19.2 | 0.1607 (GUE 0.1801; CUE N = 4: 0.1678) |
| 2 001 052 ceros, t ≈ 5.9×10⁵ | 277 (13.9 por 10⁵ espaciados) | 201 | n/d |

La P(s) de los ceros es más estrecha que GUE a t bajo: faltan espaciados pequeños (−11σ en s ≈ 0.25) y grandes, y sobran los de s ≈ 0.75–1.15. Un CUE finito explica solo una parte; la continuación a N_eff ≈ 2 no normaliza (masa 1.59), de acuerdo con que la fórmula de Bogomolny et al. no se aplica a N_eff ≈ 2–3. Por bloques hasta t ≈ 1.1×10⁶, el exceso de ⟨r⟩ sobre GUE es compatible con 1/ln²(t/2π) (⟨r⟩∞ = 0.5998; GUE 0.5996). La asíntota de var(s) no queda determinada con ese rango. Una ventana por altura. A t ≈ 10¹²–10²² (una ventana de 10⁴ ceros por altura, `var_alto.py`) var(s) = 0.1767, 0.1795, 0.1758 (± 0.003 cada una; media ponderada 0.1772 ± 0.0016, GUE a −1.7σ) y ⟨r⟩ = 0.6000, 0.5972, 0.6019: compatible con GUE y con 1/ln² para ⟨r⟩; descarta la asíntota 0.1715 (ajuste 1/ln³, p = 0.003) pero no distingue las demás. Acotado, no cerrado. Parcial y sin cerrar: falta la predicción completa de P(s) a este orden.

---

### E27. La Parte I de Alpöge–Claude: reproducción numérica

Carpeta `alpoge_claude/`. Se reproducen las fórmulas y ejemplos de la Parte I de la guía de la prueba de Alpöge y Claude (Rubinstein con Claude, Codex y Gemini; v2, 22 nov 2026): G(x) con primos (1.749, 3.671, 11.040, −12.268), los exponentes de p en A_n de la lemniscata, los T_n y los r_k racionales de ℤ[i] (30 valores, error ≤ 10⁻¹²¹; el exponente de 3 en r₃₀ es 14 frente a 45, como avisa el texto) y el ejemplo de la tabla de I.5 (M = 84463.394, excesos 237.64, −300.26, −176.73, 229.13). Frente a E07, la reconstrucción de G con K ceros converge mucho más rápido que la de ψ (RMS 1.3·10⁻⁷ frente a 0.022 con 10⁵ ceros) y el control de γ al azar separa ~2000× frente a ~17×. **No se comprueba (M)**, que el documento reduce a 13 hipótesis no probadas y toma de la prueba en Lean; la cota de G hasta 2·10⁶ se sigue de que los ceros conocidos están en la recta (circular).

---

### E28. Ley de resolución: cuántos ceros reproducen los primos ≤ X

Carpeta `ley_resolucion/`. Con el código de E23 en precisión múltiple y X = 5…23 (N = 70–130, hasta 230 dígitos): el menor autovalor de la forma de Weil y el error del primer cero caen como 10^(−5.25 X): −log₁₀ err₁ = 5.245 X − 13.46 y −log₁₀ λ_min = 5.264 X − 9.89 (X ≥ 8, rms 0.09 dex; ~12.1 nats por unidad de X); el error de cada cero crece como e^(~γ) con la altura (0.40–0.43 dex por unidad de γ), de modo que la altura reconstruida (ceros consecutivos a < 10⁻⁶) es lineal en X: T\* ≈ 11.5 X − 23 (T\*/X ≈ 10.4 en X = 19 y 23; 102 ceros con X = 23). Ajustada solo con X = 9–17, la ley predijo −log₁₀ err₁ = 86.22 y 107.24 en X = 19 y 23 y se midió 86.31 y 107.13. Control con los pesos ln p en n+1: el menor autovalor es −0.78 (forma no positiva) y no se reproduce ningún cero. Predicción pendiente: X = 100 necesita > 520 dígitos. Actualización (2 dic): con X = 29 (N = 190) la predicción falló por 1.2 dex; subir N de 130 a 190 en X = 23 mejora 0.75 dex, así que la serie con N ≤ 130 estaba truncada por N (pendiente corregida orientativa ≈ 5.3 dex por unidad de X) y el «plateau» T\*/X ≈ 10.4 queda retirado (10.6 y 11.0 con N = 190). Se mantiene err₁/λ_min ≈ 10^3.96–10^3.98, independiente de N. Ley corregida (3 dic): con N/X ≥ 9 (X = 13–25), −log₁₀ err₁ = 5.334 X − 14.76 (rms 0.067 dex) y −log₁₀ λ_min = 5.343 X − 11.02; las predicciones escritas antes de X = 17 y X = 25 acertaron a 0.03 y 0.05 dex; la serie antigua (5.245) estaba truncada por N; T\*/X sigue creciendo (9.8 en X = 13, 10.9 en X = 25). X = 29 (N = 320) queda +0.26 dex por encima del ajuste lineal de seis puntos (no pasa); con nueve puntos (X = 13 – 37) el ajuste lineal tiene rms 0.13 dex y el cuadrático 0.046 (a₂ = +0.0021 ± 0.0003, incertidumbre formal), y la predicción escrita antes para X = 37 pasa con el cuadrático (−0.13 dex) y falla con el lineal (+0.34). Con X = 5 … 41 (14 puntos), −log₁₀ λ_min = (4π/ln 10)·X − 2.14·ln X − 6.92 con rms 0.032 dex (constante 4π elegida viendo los datos; con las predicciones escritas antes, λ_min acierta en X = 7, 9 y 11 y err₁ en X = 9 y 11, y err₁ falla en X = 5 y 7); la forma cuadrática ya no se sostiene al incluir X pequeños. Es una ley empírica en X = 5 – 41, sin derivación teórica. La forma principal e^(−4πX)·X^(9/2) ya está en la literatura (Fuchs/Slepian; Connes–Kastoris; Andrews–Connes–La Gatta, arXiv:2611.13129): no es un resultado nuevo. Matiz: lo demostrado es la cota superior ε ≤ C·δ₄·(log λ)³; la cota inferior es la Hipótesis 3.4 de AC-LG, apoyada solo numéricamente hasta X = 300. Ver `ley_resolucion/README.md`, «Actualización (8 dic 2026)». El contraste posterior con AC-LG en X = 250 (err₁: +0.19 dex) no es una predicción ciega; el siguiente ciclo está preespecificado en `docs/PREREGISTRO_E28.md` (diez X no usados, criterios de éxito y fracaso fijados antes de medir).


Actualización (1 ene 2027): el ciclo preregistrado de `docs/PREREGISTRO_E28.md` cerró 10/10 el 31 dic 2026 (diez X no usados, desviaciones ≤ 0.091 dex, controles de N, dps y segunda implementación; veredicto en `ley_resolucion/VEREDICTO_CICLO_E28.md`). El ciclo 2 (X = 43–50 y salto a X = 100, preregistro en `docs/PREREGISTRO_E28_CICLO2.md`, escrito antes de medir y subido tras 5/9 resultados) va 6/9: λ_min pasa en los seis; err₁ pasa en X = 43, 47 y 48 y falla en 44–46 por el diseño del instrumento (`tol = 10^(−dps//2)` no resuelve el err₁ predicho para X ≳ 23; FAIL preregistrado con lectura «no informativo por diseño», re-extracción exploratoria dentro de tolerancia, ver `docs/ENMIENDA_CICLO2_ERR1.md`); T* pasa en cinco y queda +6.4 fuera en X = 48, coherente con el T*/X creciente ya advertido el 8 dic. Nada de esto demuestra ni refuta RH.

---

## Contexto externo (27 nov 2026)

El 20 de noviembre de 2026 Levent Alpöge publicó una biblioteca de Lean de unos 17 millones de líneas con una prueba formalizada de la Hipótesis de Riemann (otras fuentes dicen que de la generalizada para funciones L de Dirichlet, que la incluye). Según el [comunicado de Lean FRO y la Mathlib Initiative](https://leanprover-community.github.io/blog/posts/riemann-hypothesis/) del 21 de noviembre, decenas de personas la compilaron sin errores, `comparator` y `con-leche --compare` confirman que el teorema probado coincide con el enunciado `RiemannHypothesis` de Mathlib, y varios verificadores independientes aceptan la prueba exportada. El comunicado no describe una revisión matemática humana de las ideas ni indica qué axiomas usa; fuentes secundarias hablan de tres axiomas estándar y de reservas sobre la comprensión de la prueba de principio a fin. Las fuentes no coinciden del todo en fechas ni en el enunciado. Este repositorio **no depende de ese resultado ni lo usa**. Si se confirma, responde a RH, pero no hace innecesarias las preguntas de este programa (de dónde sale la estructura GUE de los ceros), que son de otro tipo. Una versión anterior de esta nota daba como pendientes el Comparator y una ejecución «paranoica» del kernel; el comunicado del 21 de noviembre los da por realizados.

---

## Resumen de la v0.4 (base, sin cambios)

| Resultado | Estado |
|---|---|
| Estadística local (P(s), ⟨r⟩, correlación de pares) es compatible con la predicción GUE (asintótica y conjetural; Montgomery prueba, bajo RH, solo un rango de Fourier acotado) con la corrección de altura finita esperada | Medido, reproducible |
| Σ²(L) satura a gran escala (saturación de Berry), no crece como GUE | Medido, reproducible |
| Conteo de ceros consistente con N(T) hasta t ≈ 1.13×10⁶, con detector validado por borrado | Medido (numérico, no riguroso) |
| Var S(T) crece como ln ln T y la curtosis tiende a 3, hasta el cero nº 10²² | Medido; reproduce a Selberg |
| "Atractor extraño" D₂ ≈ 1.2256 | **Retirado** (el control barajado da 1.2322) |
| "Red cósmica" / "materia oscura" | **Retirado** (metáfora visual sin contenido físico) |

---

## Datos

Tablas de ceros de A. Odlyzko (<https://www-users.cse.umn.edu/~odlyzko/zeta_tables>). Los datos no son del autor; se descargan, no se versionan:

```bash
cd analisis_avanzado
curl -L -o ceros_2M.txt.gz https://www-users.cse.umn.edu/~odlyzko/zeta_tables/zeros6.gz   # 2.001.052 ceros
curl -L -o zeros3.txt https://www-users.cse.umn.edu/~odlyzko/zeta_tables/zeros3            # 10^4 ceros desde el nº 10^12
curl -L -o zeros4.txt https://www-users.cse.umn.edu/~odlyzko/zeta_tables/zeros4            # ... desde 10^21
curl -L -o zeros5.txt https://www-users.cse.umn.edu/~odlyzko/zeta_tables/zeros5            # ... desde 10^22
```

`ceros_100k.txt` (primeros 100.000 ceros) está en el repo.

`ceros_1millon.txt` es `ceros_2M.txt.gz` descomprimido (2.001.052 ceros; el nombre se refiere a t ≈ 10⁶): `zcat ceros_2M.txt.gz > ceros_1millon.txt`.

---

## Resultados

### 1. Estadística local (100.000 ceros)

Espaciados normalizados con la ley suave N(t) = θ(t)/π + 1.

| | ceros | GUE simulado | barajado | Poisson |
|---|---|---|---|---|
| ⟨r⟩ | 0.6109 | 0.6003 | 0.6519 | 0.386 |
| P(s<0.3) | 2.11 % | 2.58 % | 2.11 % | 26 % |
| corr(sₙ, sₙ₊₁) | −0.357 | −0.310 | −0.004 | 0.000 |

(GUE asintótico: ⟨r⟩ = 0.5996. GUE simulado: 40 matrices de 800×800, centro del espectro, *unfolding* con la ley del semicírculo.) Los ceros están algo más rígidos y más anticorrelacionados que GUE a esta altura: es la corrección de altura finita de Bogomolny–Keating.

<img src="assets/matrix_ceros_vs_gue.jpg" width="100%" alt="P(s), Sigma2(L) y R2(x): ceros vs GUE">

*`analisis_avanzado/ver_matrix.py`: P(s), varianza del conteo Σ²(L) y correlación de pares R₂(x) frente a 1 − sinc². La curva teórica es la de Montgomery; los datos son los ceros reales.*

### 2. Gran escala: saturación de Berry

Σ²(L) sigue a GUE hasta L ≈ 5 y se aplana en torno a 0.35–0.45, mientras GUE sigue creciendo (0.74 en L = 50). Es la saturación semiclásica (Berry 1985), debida a las órbitas periódicas más cortas (potencias de primos). Fórmula GUE usada: Σ²(L) = (ln 2πL + γ + 1)/π².

### 3. Conteo tipo Turing (2.001.052 ceros, t hasta 1.13×10⁶)

d_n = (n − ½) − N_suave(tₙ) ≈ S(tₙ).

| | valor |
|---|---|
| media / desviación / máx. \|d\| | 0.000 / 0.332 / 1.33 |
| media de d por bloque de 10⁵ ceros | ≈ 0 en todos |
| control: borrar un cero a propósito | salto de −1.00 en la media local |

Un cero perdido (o un par fuera de la línea) se vería como un escalón de −1 (o −2 o más). No hay escalones. Es una comprobación **numérica**; la rigurosa (aritmética de bolas y cotas de S(T)) es la de Platt–Trudgian (arXiv:2004.09765), que cubre hasta t ≈ 3×10¹² con su propio cálculo; no certifica estos datos ni este script, que usa doble precisión y cuyo d = n − 1/2 − θ(tₙ)/π − 1 depende de la indexación del archivo (no es un conteo independiente).

### 4. Convergencia con la altura (bloques de 10⁵ ceros)

| t medio | ⟨r⟩ | P(s<0.3) | corr |
|---|---|---|---|
| 4×10⁴ | 0.6109 | 2.11 % | −0.357 |
| 1.1×10⁶ | 0.6056 | 2.45 % | −0.347 |

⟨r⟩ se acerca despacio a GUE. Ajuste heurístico ⟨r⟩ = r∞ + a/ln²(t/2π) sobre 20 bloques: r∞ = 0.5998 (GUE: 0.5996). El rango de ln t es corto y el rms no distingue exponentes, así que es sugerente, no concluyente. La «asíntota −0.336» salía de extrapolar bloques de t ≤ 10⁶, un rango demasiado corto: a 10¹², 10²¹ y 10²² la correlación mide −0.332 ± 0.008, −0.317 ± 0.009 y −0.305 ± 0.011, compatible con CUE de tamaño efectivo N_eff = ln(E/2π)/√(12Λ), Λ = 1.57314 (Bogomolny–Bohigas–Leboeuf–Monastra 2006, arXiv:math/0602270), que tiende a −0.308 (GUE). A t bajo esa fórmula (N_eff ≈ 2–3) no se aplica, y el exceso de ⟨r⟩ sobre GUE (0.6109 a 4×10⁴) está **parcialmente explicado** (E26): es una P(s) más estrecha que GUE, compatible con una corrección ∼ 1/ln²(t/2π) (⟨r⟩∞ = 0.5998), pero el ⟨r⟩ de CUE casi no depende de N y un CUE finito explica solo una parte. Ver `analisis_avanzado/neff_cue.py` (E19). Una ventana de 10⁴ ceros por altura. La primera corrección de BK a R₂(s) no reproduce la amplitud a t ≲ 10⁶ (E20, `analisis_avanzado/r2_bk.py`). La fórmula completa de BK sin expandir (E21, `bk_completa.py`) sí la reproduce a t bajo (χ²/bin 1.4 frente a 7.8 de GUE a t ≈ 4×10⁴); el exceso de ⟨r⟩ sobre GUE queda parcialmente explicado en E26 (falta la predicción completa de P(s)).

### 5. Estructura log-correlacionada (Selberg)

Var S(T) ≈ (1/2π²) ln ln T + cte; pendiente teórica 0.0507.

| origen | ln ln T | Var S | curtosis |
|---|---|---|---|
| t ≈ 10³ | 1.95 | 0.0728 | 2.57 |
| t ≈ 10⁶ | 2.60 | 0.1125 | 2.77 |
| ceros nº 10¹² | 3.27 | 0.1500 ± 0.0011 | 2.83 |
| ceros nº 10²¹ | 3.84 | 0.1809 ± 0.0017 | 2.90 |
| ceros nº 10²² | 3.89 | 0.1824 ± 0.0013 | 2.92 |

Pendiente efectiva: 0.0608 en t ≤ 10⁶ y ≈ 0.053 ± 0.003 entre 10¹² y 10²², compatible con 0.0507 (convergencia lenta desde arriba; interpretación sin comprobar contra términos de corrección). Cada ventana de Odlyzko es una sola realización de 10⁴ ceros; los errores (bootstrap de bloques) pueden estar subestimados. Esto reproduce el comportamiento que Selberg demostró; no es un resultado nuevo.

---

## Qué NO se sostiene (retirado en v0.4)

- **"Atractor extraño", D₂ ≈ 1.2256.** El número se reproduce, pero la pendiente local de C(r) cae de 1.76 a 0 sin zona de escalado, y barajar el orden de la sección de Poincaré da 1.2322. Además Γ(t) es analítica: su dimensión de caja a escala fina es 1, y cualquier valor intermedio es un cruce de resolución.
- **Inmersión de Takens 3D ("red cósmica", "materia oscura").** D₂ ≈ 3 a escalas pequeñas para los ceros, GUE y espaciados barajados: no los distingue. El vacío cerca del origen es la repulsión de niveles que ya mide P(s).
- **Prueba `pendiente % 1 != 0`** de `dimension_atractor.py`: vacía (cualquier flotante pasa).
- **`salida_pfi01_N1000/controles.csv`:** la fila "zeros_reales" (⟨r⟩ = 0.9935) es un bug; los ceros dan ≈ 0.61.
- **`ver_matrix.py` original** (matriz de correlación = `np.sinc(...)` fija, sin usar los datos) fue sustituido por la versión actual, que mide.

---

## Reproducibilidad

Los ensayos nuevos se ejecutan así (los scripts de ψ(x) están en `analisis_avanzado/`; los de enteros y ceros, con `run_all.sh`, en `ensayo3_enteros_y_ceros/`):

```bash
cd analisis_avanzado
python3 psi_escalada.py 1e7 ceros_100k.txt 100   # E18 -> psi_escalada.png
python3 barrido_K.py ceros_100k.txt 1e7 100000    # E18, RMS segun K (con ceros_1millon.txt y 1000000: ~30 min en movil)
python3 neff_cue.py .                             # E19: ceros frente a CUE(N_eff)
python3 r2_bk.py .                                # E20: BK a primer orden
python3 bk_completa.py .                          # E21: BK completa (usa mpmath)
python3 pico_tau1.py ceros_1millon.txt            # E22: pico en tau = 1
python3 connes_zst.py 13 40 ceros_100k.txt   # E23 (doble precision)
python3 connes_mp.py 13 40 120                # E23 (mpmath, ~1 min)
python3 connes_mp.py 30 60 150                # E23 con X = 30 (~3 min en movil)
python3 matroide_li.py 60 8 80 100000         # E24
python3 grafo_controles.py 6 60 40            # E25 (~1-3 min)
cd ../alpoge_claude && python3 lemniscata.py && python3 i41_theta.py && python3 g_vs_psi.py && python3 i5_tabla.py   # E27 (i5_tabla ~4 min)
cd ../ley_resolucion && python3 resolucion.py 9 80 100 120 x9.json && python3 analisis.py .   # E28 (~1.5 min; las ejecuciones completas, en su README)
cd ../analisis_avanzado
python3 psi_desde_ceros.py ceros_100k.txt         # E07
python3 weil_positividad.py ceros_100k.txt 3 6    # E12
python3 jacobi_inverso.py 80 ceros_100k.txt       # E10
cd ../ensayo3_enteros_y_ceros && bash run_all.sh
```

Los de v0.4:

```bash
cd analisis_avanzado
python3 ver_matrix.py                                   # figura de 3 paneles -> matrix.html
python3 turing_alturas.py ceros_2M.txt.gz 100000        # conteo + estadística por bloques
python3 selberg.py ceros_2M.txt.gz                      # Var S vs ln ln T
python3 selberg_alturas.py zeros3.txt zeros4.txt zeros5.txt   # ventanas a 10^12, 10^21, 10^22
```

Requisitos: `numpy`, `plotly`, `mpmath`. En Termux: `pkg install python-numpy` y `pip install plotly mpmath`.

---

## Alcance y limitaciones

- Nada de esto demuestra ni refuta la Hipótesis de Riemann.
- Los ceros de las tablas están en la línea crítica por construcción: un cero fuera de ella no aparecería en ellas. Lo que sí detecta el conteo es una lista incompleta.
- Las ventanas a gran altura son una realización de 10⁴ ceros cada una.
- La lectura geométrica de Γ(t) es descriptiva; no hay criterio de "fractalidad" que un cero pueda violar. La estructura multifractal genuina (momentos de |ζ|, exponente k² de Keating–Snaith) está pendiente de medir.

---

## Referencias

Citadas de memoria salvo las que llevan enlace; conviene verificar los datos bibliográficos.

- Montgomery (1973), correlación de pares de los ceros.
- Selberg (años cuarenta), distribución de S(T) (atribución habitual; fecha exacta sin verificar). Varianza principal 1/(2π²)·log log T para S(T); el término constante depende de la correlación de pares (Goldston, bajo RH).
- Berry (1985), *Semiclassical theory of spectral rigidity*, Proc. R. Soc. A 400, 229.
- Bogomolny & Keating (1996), Nonlinearity 9, 911.
- Bogomolny, Bohigas, Leboeuf & Monastra (2006), [On the spacing distribution of the Riemann zeros: corrections to the asymptotic result](https://arxiv.org/abs/math/0602270), J. Phys. A 39, 10743.
- Atas, Bogomolny, Giraud & Roux (2013), PRL 110, 084101.
- Keating & Snaith (2000), Comm. Math. Phys. 214, 57; Fyodorov, Hiary & Keating (2012), PRL 108, 170601.
- Platt & Trudgian (2021), [The Riemann hypothesis is true up to 3·10¹²](https://arxiv.org/pdf/2004.09765).
- Connes, Consani & Moscovici, arXiv:2511.22755; Andrews, Connes & La Gatta, arXiv:2611.13129; Groskin, arXiv:2605.20224; Zhu, arXiv:2608.24827; Suzuki, arXiv:2610.32704 (contrastados el 8 dic con el texto completo de cada artículo; el resumen de Groskin, Zhu y Suzuki está en `ley_resolucion/README.md`). Nota: el autor de arXiv:2608.24827 es Xuefeng Zhu; una versión anterior de este README lo llamaba «Chuk» por error.
- Odlyzko, [Tables of zeros of the Riemann zeta function](https://www-users.cse.umn.edu/~odlyzko/zeta_tables).

---

## Cómo leer los estados

Cada afirmación de este README es de una de cuatro clases: (a) teorema o equivalencia con hipótesis explícitas (por ejemplo, Montgomery bajo RH en un rango acotado); (b) heurística o asintótica de la literatura (GUE como predicción, Bogomolny–Keating, Berry); (c) resultado numérico propio, finito, a precisión finita y sin cotas rigurosas; (d) interpretación. «Coincide», «reproduce» o «es compatible con» describen el caso (c): no prueban RH, ni la universalidad GUE, ni la independencia lineal de las ordenadas, ni una ley asintótica. Los ajustes hechos después de ver los datos están marcados como tales; solo las predicciones escritas antes cuentan como contraste.

## Historial de versiones

**v0.27** — Enmienda 1 al preregistro de E28 (`docs/PREREGISTRO_E28_enmienda1.md`): emparejamiento de raíces y definición de err₁ y T\* tal como las calcula el código, reglas de fallo y de corrida no completada, y sellado de código y entorno; no cambia leyes, predicciones ni tolerancias.

**v0.26** — Preregistro de E28 (`docs/PREREGISTRO_E28.md`): definiciones, leyes congeladas (marcadas post-hoc), contrastes posteriores separados de los ciegos, predicciones para diez X no usados, criterios de éxito y fracaso y controles de N, dps e implementación; cabecera del README armonizada con el historial.

**v0.25** — E28: informe de verificación por segunda vía (Manus.ia) y contraste de la ley de err₁ con el dato de AC-LG en X = 250 (D₁ = 1341.86 frente a 1341.67 predicho; T\*/X ≳ 12.0 frente a 11.3 en X = 41); estatus de la cota inferior (Hipótesis 3.4).

**v0.24** — E28: base del logaritmo de la Tabla 1 de AC-LG (natural, deducida por consistencia con su Tabla 2) y estatus exacto de la Hipótesis 3.4.

**v0.23** — Corrección tras leer los textos completos: el autor de arXiv:2608.24827 es Xuefeng Zhu (no «Chuk»); las filas X = 200 y 300 de AC-LG sí existen (Tabla 2; v0.21 las retiró por error); el exponente p del logaritmo queda sin determinar (AC-LG: p < 1); se añade la comprobación de mi modelo con las tablas de Zhu (X = e^(2L), 2.7 – 54.6; −0.26 … +0.10 dex).

**v0.22** — E28: AC-LG (Tabla 1 y §8) contrastada con el PDF (v0.21 corrigió dos filas inexistentes, X = 200 y 300); resumen de Groskin, Chuk y Suzuki; la ley de Zhu (antes «Chuk») ya no figura como «descartada»; mi reproducción no es la primera (Groskin).

**v0.20** — Auditoría de textos y literatura de E28: e^(−4πX)·X^(9/2) ya es conocida (Fuchs/Slepian, Connes–Kastoris, AC-LG); comparación con sus tablas hasta X = 250 (modelo ajustado en X ≤ 41 queda 0.12–0.39 dex por debajo); truncamiento por N revisado (≈ 0.2 dex a N/X ≈ 9.5); correcciones de redacción de E21, E23, E24, GUE y Turing; sección «Cómo leer los estados».

**v0.19** — E28: hipótesis e^(−4πX) (constante elegida tras ver los datos): −log₁₀ λ_min = (4π/ln 10)·X − 2.14·ln X − 6.92, rms 0.032 en X = 5…41; predicciones previas en X = 5…11: λ_min acierta en 7, 9, 11; err₁ acierta en 9, 11 y falla en 5, 7; la cuadrática se abandona (`ley_resolucion/`).

**v0.18** — E28: X = 41 con N = 390: la forma cuadrática pasa el contraste (−0.10 dex) y la lineal falla (+0.33); la curvatura estimada baja de +0.0021 a +0.0018 y no sé si la pendiente satura (`ley_resolucion/`).

**v0.17** — E28: X = 31 con N = 340 sube solo +0.05 dex respecto a N = 295 (truncamiento pequeño a N/X ≈ 9.5); la curvatura sobrevive a la prueba de sensibilidad (`ley_resolucion/`).

**v0.16** — E28: X = 29 (N = 320), 31 y 37; el ajuste lineal falla en X = 37 (+0.34 dex) y el cuadrático pasa; añadido `resolucion2.py` (paralelo, con caché reanudable) (`ley_resolucion/`).

**v0.15** — E28: X = 29 con N = 260 no pasa el contraste por poco (+0.19 dex) y sugiere una ligera curvatura (`ley_resolucion/`).

**v0.14** — E28, ley corregida con N/X ≥ 9: −log₁₀ err₁ = 5.334 X − 14.76 (X = 13–25, rms 0.067 dex); contrastes superados en X = 17 y 25 (`ley_resolucion/`).

**v0.13** — E28 revisado: X = 29 (N = 190) falla la predicción por 1.2 dex; el truncamiento por N explica 0.75 dex (X = 23, N = 130 → 190); se retira el plateau T\*/X ≈ 10.4 (`ley_resolucion/`).

**v0.12** — E28: ley de resolución de la forma de Weil con primos ≤ X (X = 5…23): error de los ceros ~ 10^(−5.25 X + γ·0.42), altura reconstruida ≈ 10 X, predicción fuera de muestra y control (`ley_resolucion/`).

**v0.11** — E27: reproducción numérica de la Parte I de la guía de la prueba de Alpöge–Claude (`alpoge_claude/`): fórmulas, ejemplos y contraste con E05/E07; no se comprueba (M).

**v0.10** — E26: P(s) de los ceros a t bajo (más estrecha que GUE; un CUE finito la explica en parte; ⟨r⟩ compatible con 1/ln²); `ceros_1millon.txt` documentado; `docs/ENSAYOS.md` reescrito (E01–E26).

**v0.9** — E25: grafo cuántico con longitudes ln p; GUE o GOE según la simetría de la dispersión, igual con primos que con longitudes al azar (`grafo_controles.py`).

**v0.8** — E24: el matroide de dependencia racional de los ceros resulta libre dentro del alcance del método (`matroide_li.py`); E23 ampliado a X = 30 en precisión múltiple.

**v0.7** — E23: los ceros de Riemann reproducidos desde la forma de Weil con primos ≤ 13 (`connes_zst.py`, `connes_mp.py`).

**v0.6** — E19–E22: ceros frente a CUE de tamaño efectivo (la discrepancia de la correlación de espaciados queda explicada a alturas altas); corrección de Bogomolny–Keating a R₂(s) a primer orden (negativo a t bajo) y completa (positivo, sin parámetros); el pico K(τ = 1) explicado por una identidad exacta. Quedan abiertos el exceso de ⟨r⟩ sobre GUE a t bajo y el residuo de R₂ a t ≈ 6.5×10⁵. Se suben los scripts de E04–E06 y E11 que faltaban.

**v0.5** — Del «qué» al «cómo»: ensayos E10–E20 (SYK, xp en caja, Jacobi inverso, positividad de Weil, ψ(x) desde los ceros, enteros→ceros, GUE con primos, Riemann–Siegel con C₀). Resultados negativos documentados. Correcciones propias: ruido de K(τ) en SYK, estimación errónea de |S| en Riemann–Siegel, cociente 1.971 de E18. Se añade una nota neutral sobre la prueba en Lean anunciada el 20 nov 2026.

**v0.4** — Estadística por altura hasta el cero nº 10²², conteo tipo Turing con control de borrado, Σ²(L) y saturación de Berry, test de Selberg. Se retiran el "atractor extraño" y la "red cósmica" tras controles negativos. Corrección propia: la fórmula teórica de Σ²(L) usaba la constante de GOE (−π²/8) en lugar de la de GUE; y el radio del semicírculo del *unfolding* de la primera simulación GUE era incorrecto.

**v0.3** — Estadística espectral con N = 5000; corrección de cuatro errores numéricos.

**v0.2 / v0.1** — Ver `docs/`.

---

## Transparencia

Parte del análisis (controles, scripts de las v0.4 y v0.5 y revisión crítica) se desarrolló con asistencia de Claude (Anthropic). Todo número de este documento puede regenerarse con el código incluido.

## Cómo citar

```bibtex
@misc{cabezaduran2026pfi01,
  author       = {Cabeza Durán, Benjamín},
  title        = {El pulso fractal del infinito (PFI-01)},
  year         = {2026},
  version      = {0.10},
  howpublished = {\url{https://github.com/mechmind-dwv/pulso_fractal_infinito}}
}
```

## Licencia

Ensayo y textos (`docs/`): CC BY-NC 4.0 · Código (`.py`): MIT · Datos generados (`salida_*/**.csv`): CC0. Las tablas de Odlyzko son de su autor.
