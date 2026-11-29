# E27. Parte I de Alpöge–Claude: reproducción numérica

Comprobación numérica independiente de la **Parte I** («How the proof works») de *The Alpöge–Claude proof of the Riemann hypothesis explained for the Riemann zeta function* (Claude Fable 5.2, Codex Astra 6.2 y Gemini Carbon, a instancias de Michael O. Rubinstein; versión 2, borrador de trabajo, 22 de noviembre de 2026, 265 páginas). El documento está en <https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/> (PDF y fuente LaTeX); **no se copia aquí**.

**Alcance.** Se comprueban las fórmulas, las identidades y los ejemplos numéricos de la Parte I. **No se comprueba ni se pretende comprobar la desigualdad principal (M)**: el propio documento dice que (M) no está demostrada en él, la reduce a 13 hipótesis numeradas (H0–H12), ninguna probada directamente, y toma su prueba del desarrollo en Lean (~17 millones de líneas, y una reescritura de ~76 000 líneas del 25 de noviembre). Que los números del texto salgan bien es una condición necesaria de su exposición, no una verificación de la prueba. Sobre la verificación formal en Lean, ver «Contexto externo» del README principal; este ensayo no la verifica.

## Qué se comprueba

| Script | Parte I | Resultado |
|---|---|---|
| `lemniscata.py` | I.1 valores de G(x); I.3 A_n y exponentes de p | G(10⁴)=1.749, G(10⁵)=3.671, G(10⁶)=11.040, G(2·10⁶)=−12.268; A₁₇=21224560896; exponentes (6,2,1), (19,7,4), (37,14,9), (75,29,18) para n=17, 49, 101, 201; primos escindidos 5 y 13: 0; 0 violaciones de v_p(A_n) ≥ ⌊n·p/(p²−1)⌋ (n ≤ 202, p ∈ {3,7,11,19,23,31}) |
| `i41_theta.py` | I.4.1 T_n y r_k | T₀=√2·ϖ/π=1.18034059902; r₁…r₅ = 1/4, 17/16, −111/64, 12513/256, −146079/1024; los 30 r_k son racionales de denominador 4^k (error al entero ≤ 9·10⁻¹²²); log\|T₁₂₀\|=119.025; el exponente de 3 en r₃₀ es 14, no 45: la theta simple de ℤ[i] no tiene la divisibilidad completa, como avisa el texto |
| `i5_tabla.py` | I.5 ejemplo q=11, d=1319 | M=84463.394; P=84701.032; excesos 237.64, −300.26, −176.73, 229.13; media −2.5545; R_{11,1319}(1000)=−2.163 y (10/8)R=−2.703 (el resto, +0.148, es el de las celdas no distinguidas) |
| `g_vs_psi.py` | I.1 fórmula explícita de G | ver abajo |

## G(x) frente a ψ(x) (contraste con E05 y E07)

G(x) = ln 2π − Σ_ρ x^ρ/(ρ(ρ−1)) + O(x⁻²) tiene el peso 1/(ρ(ρ−1)) ~ 1/γ², absolutamente convergente; ψ(x) (E07) tiene 1/ρ ~ 1/γ. Error RMS en [2, 60] reconstruyendo con K ceros (con el término de los ceros triviales para G):

| K | G(x) | ψ(x) (E07) |
|---|---|---|
| 10 | 7.9·10⁻³ | 0.743 |
| 100 | 9.3·10⁻⁴ | 0.373 |
| 1000 | 6.2·10⁻⁵ | 0.148 |
| 10⁴ | 3.5·10⁻⁶ | 0.071 |
| 10⁵ | 1.3·10⁻⁷ | 0.022 |

Control con 1000 γ al azar: G 0.135 (frente a 6.2·10⁻⁵ de los ceros reales, ~2000×) y ψ 2.60 (frente a 0.148, ~17×): el suavizado separa mucho mejor los ceros reales del control. Sin el término de los ceros triviales el error de G se estanca en 4.8·10⁻³, que es el O(x⁻²) del texto.

Σ 1/(ρ(1−ρ)) con 10⁵ ceros = 0.046147 (teórico 2+γ−ln 4π = 0.046191). G(x) con 10⁵ ceros coincide con G(x) con primos a 3 decimales en x = 10⁴…2·10⁶. Sobre 1500 valores de x en [10³, 2·10⁶], máx |G − ln 2π|/√x = 0.0226, frente a la cota 0.0462 (que vale si todos los ceros están en la recta).

**Limitación.** Que G cumpla la cota hasta 2·10⁶ se sigue de que los ceros conocidos están en la recta: es circular (como E08) y no apoya la prueba, cuya cota es asintótica y depende de (M). La relación con E05 es la dirección dual: de los ceros salen picos en x = ln n solo para potencias de primo; aquí la transformada de Mellin de G tiene polos en los ceros.

## Cómo reproducir

```bash
cd alpoge_claude
python3 lemniscata.py                                  # ~3 s
python3 i41_theta.py                                   # ~5 s (400 dígitos)
python3 g_vs_psi.py ../analisis_avanzado/ceros_100k.txt  # ~25 s
python3 i5_tabla.py                                    # ~4 min en PC, más en móvil (14509 constantes de Stieltjes)
```

Requisitos: `numpy`, `mpmath`.

## Cautelas del propio documento

Casi todas las referencias del censo (195 resultados externos que toma el desarrollo en Lean) están «de memoria»; un revisor independiente halló 4 filas erróneas y 42 incompletas en su muestra de 102. La primera versión del ejemplo de I.5 usaba q=3, d=23, que incumplía varias condiciones; la actual usa q=11, d=1319 (que tampoco las cumple todas, como dice el texto).

## Pendiente

Parte II (detalles y pruebas), la sección de la lemniscata en la Parte III (el único caso completo con números) y el censo. No leído: el desarrollo en Lean.
