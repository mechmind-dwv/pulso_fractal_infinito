# Registro de ensayos (v0.19)

Cada ensayo: pregunta, resultado frente a teoría, control, veredicto. Lo no verificado está marcado. El registro más detallado (con los números de cada ejecución) está en el cuaderno de ensayos; aquí van los resultados que sostiene el repositorio.

| Nº | Ensayo | Veredicto |
|---|---|---|
| E01 | Estadística local y de largo alcance frente a GUE | Sólido |
| E02 | Conteo de ceros (Turing) hasta 1.13e6 | Sólido, numérico |
| E03 | Selberg: varianza de S(T) y de ln\|ζ\| | Parcial |
| E04 | Momentos de \|ζ\| frente a Keating–Snaith e Ivić–Conrey | Sólido |
| E05 | Fórmula explícita: primos desde los ceros | Sólido |
| E06 | SYK frente a los ceros (clase de simetría) | Sólido en clase GUE; no mismo origen |
| E07 | Reconstrucción de ψ(x) con K ceros | Sólido |
| E08 | Criterio de Li | Circular, sin valor probatorio |
| E09 | Atractor 3D, red cósmica, toro, materia oscura | Refutado como evidencia |
| E10 | Operador inverso (Jacobi) desde los ceros | Negativo |
| E11 | xp discretizado en una caja | Negativo |
| E12 | Positividad de Weil con gaussianas | Parcial |
| E13 | Correlación de pares de SYK | Sólido en clase GUE; no mismo origen |
| E14 | Aritmética necesaria para localizar los ceros | Positivo |
| E15 | GUE con primos metidos a mano | Negativo |
| E16 | El silencio como precisión de posición | Positivo (métrica) |
| E17 | Riemann–Siegel completa | Positivo (propiedad conocida) |
| E18 | Oscilación de ψ(x) − x con 100 ceros | Positivo |
| E19 | Ceros frente a CUE de tamaño efectivo | Parcial |
| E20 | Corrección de Bogomolny–Keating a R₂(s), primer orden | Negativo/parcial |
| E21 | Fórmula completa de Bogomolny–Keating para R₂(s) | Positivo (resultado conocido, reproducido) |
| E22 | Pico K(τ = 1) | Positivo (identidad exacta) |
| E23 | Los ceros desde los primos (forma de Weil, Connes–Consani–Moscovici) | Positivo; reproduce las cifras del artículo |
| E24 | Matroide de dependencia racional de los ceros | Nulo y esperado |
| E25 | Grafo cuántico con longitudes ln p | Nulo y esperado (GUE por simetría) |
| E26 | P(s) de los ceros a t bajo frente a GUE y CUE finito | Parcial |
| E27 | Parte I de Alpöge–Claude: reproducción numérica | Sólido (fórmulas); no comprueba (M) |
| E28 | Ley de resolución de la forma de Weil con primos ≤ X | Parcial (empírico, X = 5–48; ciclo preregistrado 1 cerrado 10/10 el 31 dic 2026; ciclo 2 en 6/9 con FAIL de err₁ por diseño del instrumento y T* de X = 48 fuera; hipótesis e^(−4πX) con constante elegida tras ver los datos) |

## Resultados clave

- **E01**: ⟨r⟩ de los ceros a t≈1e6 = 0.6056 (GUE 0.5996). Σ²(L) satura (Berry). Control: GUE simulado.
- **E02**: N(t) coherente con 2 001 052 ceros hasta t = 1 132 490.7. Comprobación numérica tipo Turing, no prueba;
  la verificación rigurosa llega a ≈3·10¹² (Platt–Trudgian, arXiv:2004.09765).
- **E03**: Var S(T) ~ (1/2π²) ln ln T. Var ln\|ζ\|: pendiente ajustada 0.555 frente a 0.500.
- **E03, reproducción y acotación (1 ene 2027):** con el método de `momentos_zeta.py` (ventanas [T, T+mín(20000,T)], paso 0.05, Z de Riemann–Siegel con C₀), Var ln|ζ| = 1.548, 1.651, 1.740, 1.787, 1.849, 1.892, 1.943, 1.984, 2.031 en T = 10³, 3·10³, 10⁴, 3·10⁴, 10⁵, 3·10⁵, 10⁶, 3·10⁶, 10⁷. Ajuste libre hasta 10⁶: pendiente 0.557 (reproduce el 0.555); hasta 10⁷: 0.552; solo desde 3·10⁴: 0.540. El desplazamiento Var − ½lnlnT crece de 0.581 a 0.641. Control de malla en T = 10⁶: paso 0.05 → 1.9434, paso mitad → 1.9438, malla desplazada → 1.9442; el muestreo cerca de los ceros no explica el exceso. Ajuste con pendiente fijada a 0.500 y corrección c + a/lnlnT: c = 0.745, a = −0.291, rms 0.008 (con a·lnlnlnT/lnlnT, rms 0.006); nueve puntos no discriminan entre formas de corrección. Veredicto: acotado, no cerrado; el exceso es un término de orden inferior que aún crece a estas alturas, compatible con Selberg. Cierre completo: forma teórica exacta del término o alturas mucho mayores.
- **E04** (T = 1e8, medido/KS): k=0.5 → 1.003; k=1 → 1.010 (M₁ local = L + 2γ); k=1.5 → 1.063; k=2 → 1.310.
  El cuarto momento coincide con el polinomio de Ivić–Conrey a 0.993–1.004 hasta T = 1e6.
- **E05**: picos de la suma Σ w(tₙ)cos(x tₙ) en x = ln n solo para potencias de primo, cociente 0.9999.
  Control con 39 x genéricos: \|S\| ≤ 3.0 frente a decenas de miles.
- **E06**: SYK q=4, N=20 (GSE) ⟨r⟩ = 0.6738 ± 0.0058 (0.6744); N=22 (GUE) ⟨r⟩ = 0.6045 ± 0.0042 (0.5996);
  P(s) y Δ₃(L) de N=22 coinciden con GUE (Δ₃(18) = 0.2032 frente a 0.2055; GOE daría 0.286).
  Misma clase de simetría que los ceros; no mismo origen (SYK no tiene estructura aritmética).
- **E07**: error RMS de ψ(x) en [2, 60] con 10 / 100 / 1000 / 10⁴ / 10⁵ ceros = 0.743 / 0.373 / 0.148 / 0.071 / 0.022.
  Control con 1000 γ al azar: 2.532.
- **E10**: la matriz de Jacobi de 80 ceros no se distingue de la de un espectro GUE de igual densidad.
- **E11**: xp en una caja da niveles equiespaciados (⟨r⟩ = 1.000), no GUE, y densidad constante.
  La discretización en rejilla está dominada por efectos de la rejilla.
- **E12**: la forma cuadrática de Weil calculada solo con primos coincide con la de los ceros a 1e-10 y es
  positiva en las familias probadas (autovalor mínimo +0.133 con s=3; +3.5e-7 con s=1.5). Una familia finita
  solo comprueba una condición necesaria.
- **E13** (R₂ de SYK): R₂(x) de SYK N=22 frente a 1 − (sin πx/πx)²: RMS 0.020 (8 realizaciones). Control N=16 (GOE):
  RMS 0.089 y R₂(0.125) = 0.184 frente a 0.065. Misma clase GUE que los ceros.
- **E14** (`ensayo3_enteros_y_ceros/`): con los primeros M enteros de la suma de Riemann–Siegel, la fracción de ceros
  localizados pasa de ≈0.69 (M = N_RS/2) a 0.97–0.99 (M = ⌊√(t/2π)⌋) a alturas 1e4 y 6e4. Un ⟨r⟩ GUE-like aparece ya
  con M = 20 sin que los ceros estén bien situados. Los picos en x = ln n están en los ceros reales (cociente ≥ 0.996
  con la predicción de Weil) y no en un GUE de igual densidad. Una ventana por altura; no se construye ningún operador.
- **E15** (`gue_con_primos.py`): un GUE desplegado y modulado con la serie de primos truncada (P = 1…200, peso de
  Fejér) reproduce los picos en x = ln n con la amplitud de la fórmula explícita (dentro del ruido), pero ⟨r⟩ baja de
  0.599 a 0.580 (ceros: 0.612) y \|S\| en x genéricos se queda en ≈ 2.6 frente a 0.01 de los ceros. Estadística local
  GUE más picos en los primos no caracterizan los ceros. Una construcción, una ventana.
- **E16** (`silencio.py`): \|S\| en x genéricos: 0.014 en los ceros reales; con ruido de posición ε espaciados sube a
  0.06 (ε = 10⁻²), 0.51 (0.1) y 2.1 (0.4), mientras los picos apenas cambian. Ceros de la suma de Riemann–Siegel
  principal: 1.40 con M = N_RS (79) frente a 0.014. Un modelo que reproduzca el silencio ha de fijar cada cero a mucho
  menos del 1 % de un espaciado.
- **E17** (`rs_completa.py`): con N = ⌊√(t/2π)⌋ términos y la corrección C₀ se localizan todos los ceros de las
  ventanas T0 = 5 000, 40 000 y 70 000 con error máximo 1.5·10⁻⁴, 4.6·10⁻⁵ y 3.3·10⁻⁵ espaciados, y el silencio \|S\|
  coincide con el de los ceros reales (0.010–0.014). Sin C₀: 2–12 ceros perdidos y \|S\| = 0.7–1.4. Propiedad conocida
  de ζ, cuantificada con la métrica de E16.
- **E18** (`psi_escalada.py`, `barrido_K.py`): D(x) = (ψ(x) − x)/√x hasta 10⁷. RMS(D − fórmula explícita con 100 ceros)
  = 0.078 frente a 0.325 con 100 γ al azar; baja a 0.002 con 10⁶ ceros. Máximo de \|D\| con x ≥ 101: 0.757, el 94.7 %
  de la cota condicional a RH ln x (ln x − ln ln x)/(8π) (arXiv:2312.05628, leída, no rederivada). Cumplir una cota
  condicional a RH no prueba RH.
- **E19** (`neff_cue.py`): la correlación de espaciados a 10¹², 10²¹ y 10²² (−0.332 ± 0.008, −0.317 ± 0.009,
  −0.305 ± 0.011) sigue a CUE de tamaño efectivo N_eff = ln(E/2π)/√(12Λ), Λ = 1.57314 (Bogomolny–Bohigas–Leboeuf–
  Monastra 2006, arXiv:math/0602270), y tiende a −0.308 (GUE). A t bajo (N_eff ≈ 2–3) la fórmula no se aplica.
- **E20** (`r2_bk.py`): la corrección de Bogomolny–Keating a primer orden sobrecorrige R₂(s) a t ≲ 10⁶: la amplitud
  medida es 0.35–0.48 de la prevista y sube con la altura. A 10¹²–10²² queda bajo el ruido de una ventana. No refuta BK.
- **E21** (`bk_completa.py`): la fórmula completa de BK sin expandir (solo primos y ζ(1+iε), sin parámetros) reproduce
  R₂ a t bajo: χ²/bin 1.4 frente a 7.8 de GUE (t ≈ 4·10⁴) y 3.7 frente a 31.6 (t ≈ 6.5·10⁵). Resultado conocido en
  esencia; aquí reproducido. Queda un residuo a t ≈ 6.5·10⁵.
- **E22** (`pico_tau1.py`): K(τ = 1) ≈ 41 es la identidad exacta K(1) = \|Σ e^{2πi dₙ}\|²/N con dₙ el conteo de
  Turing; refleja que Var S(t) ≈ 0.11 es pequeña (Selberg), no un artefacto de discretización.
- **E23** (`connes_zst.py`, `connes_mp.py`): forma cuadrática de Weil QW_λ con solo los primos ≤ X en la base V_n; las
  raíces reales de Σ cₙ/(z − 2πn/L) (L = ln X) del autovector de menor autovalor reproducen los ceros de Riemann. Con
  120 dígitos: X = 13, N = 40 → 28 raíces, todas ceros, 0 espurias; X = 30, N = 60 → 33 de 33 ceros (30 a < 1e-30);
  X = 50, N = 190 → 138 de 140 (los 2 que faltan estaban junto a un polo y los descartaba el barrido; corregido en la
  v2: X = 50, N = 95 da 53 de 53). Con N = 120 reproduce las cifras del artículo de Connes–Consani–Moscovici
  (arXiv:2511.22755): X = 13, primer cero 2.44e-55 y cero 50 2.04e-3; X = 9, primer cero 1.6e-34 y cero 20 2.4e-7.
  Control (pesos barajados): falla. Es mi ruta (raíces de la función racional), no su operador de rango uno; no verifiqué
  el Teorema 1.1 ni la autoadjunción. Reformulación de RH, no prueba. A X = 100, N = 200 hace falta más de 300 dígitos.
- **E24** (`matroide_li.py`): relaciones lineales enteras entre las ordenadas γₙ (PSLQ): 0 en 113 subconjuntos de 8
  (80 dígitos, coeficientes ≤ 1e5) y 109 de 12 (120 dígitos, coeficientes ≤ 1e4). Controles: azar de precisión
  completa sin relación; relación plantada recuperada. Matroide libre dentro del alcance del método; no prueba LI.
- **E25** (`grafo_controles.py`): grafo cuántico completo K₆ con aristas de longitud ln p. ⟨r⟩ con 40 realizaciones:
  ln p 0.6004 ± 0.0017, longitudes al azar 0.5990 ± 0.0016, ln n 0.6000 ± 0.0017 (GUE 0.5996); con S simétrica 0.5310 ±
  0.0014 (GOE 0.5307). La clase la fija la simetría de la dispersión, no la aritmética. Recuento de niveles validado
  con la ley de Weyl (1.000).
- **E26** (`ps_bbl.py`, `var_alturas.py`): a t ≈ 4·10⁴ la P(s) de los ceros es más estrecha que GUE (χ²/bin 27.7, suelo
  del método 1.7; var(s) 0.1607 frente a 0.1801). Un CUE de N finito (N = 4–5) explica solo una parte (χ²/bin 19;
  var 0.168–0.172); la continuación a N_eff = 2 no normaliza. Hasta t ≈ 1.1·10⁶, el exceso de ⟨r⟩ sobre GUE es
  compatible con 1/ln²(t/2π) (⟨r⟩∞ = 0.5998); la asíntota de var(s) no queda determinada con ese rango. El fichero
  `ceros_1millon.txt` contiene 2 001 052 ceros (idéntico a `ceros_2M.txt.gz` descomprimido). A t ≈ 10¹²–10²² (una ventana de 10⁴ ceros por altura, `var_alto.py`) var(s) = 0.1767, 0.1795, 0.1758 (± 0.003 cada una; media ponderada 0.1772 ± 0.0016, GUE a −1.7σ) y ⟨r⟩ = 0.6000, 0.5972, 0.6019: compatible con GUE y con 1/ln² para ⟨r⟩; descarta la asíntota 0.1715 (ajuste 1/ln³, p = 0.003) pero no distingue las demás. Acotado, no cerrado.

- **E27** (`alpoge_claude/`): reproducidos los números de la Parte I de la guía de Rubinstein–Claude–Codex–Gemini (v2, 22 nov 2026): G(10⁴…2·10⁶), exponentes de p en A_n, T_n y r_k (30 valores racionales de denominador 4^k), ejemplo de I.5 (M = 84463.394; excesos 237.64, −300.26, −176.73, 229.13; R = −2.163). Frente a E07, G se reconstruye con K ceros con RMS 1.3·10⁻⁷ (ψ: 0.022 con 10⁵). No comprueba (M); la cota de G hasta 2·10⁶ es circular.

- **E28** (`ley_resolucion/`): con X = 5…23, −log₁₀ λ_min = 5.264 X − 9.89 y −log₁₀ err₁ = 5.245 X − 13.46 (rms 0.09 dex); error ∝ e^(~γ); T* ≈ 11.5 X − 23. Predicción fuera de muestra a X = 19 y 23 con error de 0.1 dex; control (pesos en n+1): λ_min = −0.78 y 0 ceros. Empírico, sin teoría; X = 100 pendiente (> 520 dígitos).
- **E28, actualización (2 dic):** con X = 29 y N = 190 la predicción falló por 1.2 dex (umbral 0.3). En X = 23, N = 130 → 190 mejora 0.75 dex: la serie con N ≤ 130 estaba truncada por N. Retirado el plateau T\*/X ≈ 10.4 (10.6 y 11.0 con N = 190). Se mantiene err₁/λ_min ≈ 10^3.96–10^3.98 (independiente de N). Pendiente: tercera N (X = 23, N = 250).
- **E28, ley corregida (3 dic):** con N/X ≥ 9 (X = 13, 16, 17, 19, 23, 25) −log₁₀ err₁ = 5.334 X − 14.76 (rms 0.067 dex) y −log₁₀ λ_min = 5.343 X − 11.02. Predicciones escritas antes: X = 17 (75.91; medido 75.88) y X = 25 (118.56 y 122.54; medido 118.61 y 122.58), dentro del umbral de 0.15 dex. En X = 23, N = 130, 190 y 250 dan 107.13, 107.88 y 107.96. T\*/X sigue creciendo (9.8 → 10.9). Pendiente: X = 29 (N ≳ 9X), 31 y 37; sin derivación teórica.
- **E28, X = 29 (5 dic):** N = 260 da −log₁₀ err₁ = 140.11 y −log₁₀ λ_min = 144.09, frente a 139.92 y 143.93 predichos (+0.19 y +0.16; umbral 0.15): no pasa, por poco. Con siete puntos el rms lineal es 0.082 dex y un término cuadrático (+0.0026 ± 0.0006) lo baja a 0.041: curvatura leve sugerida, no concluyente. Pendiente: X = 31 y 37 (predicciones 150.71 / 150.89 y 182.76 / 183.35) con N ≳ 9X.
- **E28, X = 31 y 37 (6 dic):** X = 29 con N = 320 da 140.18 (N = 260 estaba casi convergido, +0.07) y queda +0.26 dex sobre el ajuste lineal de seis puntos. X = 31 (N = 295): −log₁₀ err₁ = 150.88, dentro de 0.15 de las dos formas (lineal 150.75, cuadrática 150.98). X = 37 (N = 350): 183.25, +0.34 sobre la lineal (182.91, no pasa) y −0.13 sobre la cuadrática (183.38, pasa). Con nueve puntos rms 0.13 (lineal) frente a 0.046 (cuadrático, a₂ = +0.0021 ± 0.0003 formal); pendiente creciente de ≈ 5.3 a ≈ 5.5. Cautela: truncamiento por N de ~0.05 – 0.1 dex en N/X ≈ 9.5 sin medir. X = 31 y 37 con `resolucion2.py` (verificado contra el original en tres casos pequeños).
- **E28, X = 31 con N = 340 (6 dic):** −log₁₀ err₁ = 150.93 y −log₁₀ λ_min = 154.92, +0.05 y +0.04 dex sobre N = 295 (previsto +0.03 a +0.12): el truncamiento a N/X ≈ 9.5 es pequeño. Con nueve puntos: lineal rms 0.129, cuadrático 0.050 (a₂ = +0.0021 ± 0.0003 formal). Sumando +0.05 o +0.10 dex supuestos a los puntos de N/X ≈ 9.5, la curvatura se mantiene (a₂ = +0.0021 y +0.0022). Pendiente: X = 41 con N ≈ 390.
- **E28, X = 41 con N = 390 (7 dic):** −log₁₀ err₁ = 204.86 y −log₁₀ λ_min = 208.88, frente a lo predicho antes (lineal 204.53 / 208.59, cuadrática 204.96 / 208.96): +0.33 y +0.29 sobre la lineal (no pasa), −0.10 y −0.08 sobre la cuadrática (pasa). Con diez puntos: lineal rms 0.150, cuadrático 0.050 (a₂ = +0.0018 ± 0.0002 formal, antes +0.0021). Pendiente local de ≈ 5.3 a ≈ 5.4; con un cúbico, a₃ ≈ −6·10⁻⁵. No sé si la pendiente satura. Pendiente: X = 43 – 50 con N ≈ 9.5·X.
- **E28, hipótesis e^(−4πX) (7 dic):** con X = 13…41 el ajuste libre da s = 5.4586 ± 0.008 dex por unidad (4π/ln 10 = 5.4575); la constante la elegí viendo los datos. Ajustado con X ≥ 13 y s = 4π/ln 10, las predicciones escritas antes dieron: λ_min en X = 7, 9, 11 a +0.03, +0.04, −0.02 (pasa); err₁ en X = 9 y 11 a +0.12 y +0.02 (pasa), en X = 7 y 5 a +0.19 y +0.38 (falla). Con 14 puntos (X = 5…41): λ_min rms 0.032 (dos parámetros libres, s fija); err₁ necesita un término 4.43/X (rms 0.032 frente a 0.075 sin él). El cuadrático da rms 0.22 en ese rango y se abandona. La pendiente local s + c/X (c ≈ −2.1) explica la curvatura aparente. Sin derivación teórica. Pendiente: X = 43–50 (X = 50: err₁ 253.56, λ_min 257.57).
- **E28, ciclo preregistrado 1 (31 dic 2026):** diez X no usados (6, 10, 12, 14, 15, 18, 20, 21, 22, 26; N = 10X, dps = 8X+40) pasan 10/10 dentro de tolerancia (λ_min y err₁ ≤ 0.091 dex, T* ≤ 5), con controles de N, dps+40 y segunda implementación (el truncamiento frenaba el acierto). Veredicto en `ley_resolucion/VEREDICTO_CICLO_E28.md`. El pase de err₁ en X = 26 fue sin margen (124.07 con dps/2 = 124.0): débil.
- **E28, ciclo 2 en curso (1 ene 2027):** X = 43–50 y salto a X = 100, preregistro escrito antes de medir y subido tras 5/9 resultados (`docs/PREREGISTRO_E28_CICLO2.md`). A 6/9: λ_min pasa en los seis; err₁ pasa en 43, 47 y 48 y falla muy fuera en 44–46 porque `tol = 10^(−dps//2)` no resuelve el err₁ predicho para X ≳ 23 (FAIL preregistrado, lectura «no informativo por diseño»; re-extracción exploratoria +0.047/+0.036/+0.037 dex). T* pasa en cinco y queda +6.4 fuera en X = 48, coherente con T*/X creciente. Enmienda en `docs/ENMIENDA_CICLO2_ERR1.md`; X = 100 necesita enmienda previa de tolerancia.

## Retractaciones y errores corregidos

- Atractor extraño, "red cósmica" y Takens 3D: retirados como evidencia.
- Criterio de Li como prueba: retirado (circular).
- Constante de GOE usada por error en Σ² de GUE: corregida.
- Media acumulada en vez de local en el chequeo de M₁: corregida.
- Ruido de K(τ) en SYK subestimado (±0.05–0.1; real ±0.3–0.5).
- "Berry–Keating exige romper T porque los ceros son GUE": es una sugerencia (Schumayer–Hutchinson,
  arXiv:1101.3116), no un teorema.
- E18: un primer cociente 1.971 contra ln²x/8π era un artefacto (la cota solo vale desde x ≈ 73.2); una estimación de
  \|S\| ≈ 0.7 con M = N_RS resultó ser 1.40 al medirla.
- E23: el barrido de raíces de `connes_mp.py` descartaba los ceros a menos de ~0.01 de un polo 2πn/L; corregido
  (intervalos con polo partidos en dos). Una versión pegada de otra fuente omitía el término arquimediano W02: error de
  ensamblado, no un resultado.
- E24: el primer control al azar usaba reales de 53 bits, que sí tienen relación entera; corregido con precisión completa.
- E25: tres scripts previos de grafos (`grafo_primos.py`, `grafo_traza.py`, `grafo_traza2.py`) se descartaron: detección
  de niveles por umbral manual sin validar con Weyl, sin control de longitudes y con un test de picos que no discrimina.

## Abiertos

- Pendiente 0.555 frente a 0.500 en Var ln\|ζ\|.
- Desviaciones de K(τ) a τ pequeño (el pico en τ = 1 queda explicado por E22).
- Máximo de ln\|ζ\| en ventanas frente a ln ln T − ¾ ln ln ln T (Fyodorov–Hiary–Keating).
- Operador de Hilbert–Pólya: sin candidato aceptado. E23 reproduce los ceros desde los primos con una forma de Weil,
  pero es una reformulación de RH, no un operador demostrado.
- Predicción completa de P(s) a t bajo (E26) y asíntota de var(s); residuo de R₂ a t ≈ 6.5·10⁵ (E21).
- Si la razón κ de BK tiende a 1 con la altura (la señal cae bajo el ruido a gran altura).
- Análogo en cuerpos de funciones de las correcciones de BK.
- Sin leer a fondo: Connes (1998, trazas en el espacio de clases de adeles), Katz–Sarnak, billares de microondas con
  ferritas, la réplica arXiv:1705.06767 y la sección numérica completa de arXiv:2511.22755.

## Literatura leída

- Schumayer–Hutchinson, arXiv:1101.3116: los ceros son GUE a corto alcance; sugiere un sistema que rompa T.
- Sierra, arXiv:1601.01797: con H = xp la simetría temporal se rompe; no lo deriva de GUE.
- Bender–Brody–Müller, arXiv:1608.03679: operador no hermitiano; realidad de autovalores heurística.
- Bellissard, arXiv:1704.02644: objeta autoadjunción y pertenencia a L².
- Bogomolny–Bohigas–Leboeuf–Monastra, arXiv:math/0602270: N_eff y CUE (E19–E21).
- Cotas explícitas de ψ(x) − x, arXiv:2312.05628: leída, no rederivada (E18).
- Connes–Consani–Moscovici, arXiv:2511.22755 («Zeta Spectral Triples»): leídos el Teorema 1.1 y las cifras numéricas;
  fórmulas cerradas solo parcialmente (E23).
