# Enmienda 1 al preregistro E28

Fecha: 8 dic 2026. Se commitea **antes** de ejecutar ninguna corrida de la tanda. No modifica las leyes, las predicciones ni las tolerancias de `docs/PREREGISTRO_E28.md` (commit de congelación `033b706e3e845d93162b2749b8a5cf50f056fd92`); solo precisa definiciones y reglas que allí quedaron implícitas. El documento original no se edita.

## 1. Cómo se emparejan las raíces (tal como lo hace `resolucion2.py`)

- Raíces: ceros reales de g(z) = Σ c_n/(z − a_n), con a_n = 2πn/ln X, buscados por cambio de signo en una rejilla de paso 0.01 en (0, z_max], con z_max = min(a_N − 1, tmax), y refinados con el solver de Anderson (tolerancia 10^(−dps/2)). Alrededor de cada polo a_n se excluye una banda de 10⁻¹². Las raíces a menos de 10⁻⁸ entre sí se fusionan.
- Ceros de referencia: γ_k = `mp.zetazero(k).imag`, tomando los que cumplen γ_k ≤ z_max − 1.
- err_k = **mínimo de |r − γ_k| sobre todas las raíces r** (la más cercana). El emparejamiento **no es uno a uno**: una misma raíz puede ser la más cercana a dos ceros. Las raíces que no son la más cercana a ningún cero se cuentan como espurias y no entran en ninguna observable.
- −log₁₀ err₁ usa err_1.
- T\* = γ_m con m = número de ceros **consecutivos desde k = 1** con err_k < 10⁻⁶; la serie se corta en el primer k con err_k ≥ 10⁻⁶ aunque haya ceros posteriores bien reproducidos. Si todos los ceros del rango cumplen err_k < 10⁻⁶, T\* queda **censurado** por z_max (no se evalúa como pasa/falla; se reporta como cota inferior).
- Limitación conocida: si dos raíces caen en el mismo intervalo de 0.01, el cambio de signo no se ve y esa raíz se pierde; eso afectaría a err_k y a T\*, y es parte de lo que se mide.

## 2. Qué cuenta como fallo, qué como no completada

- **Corrida no completada** por causa externa (proceso matado, apagado, falta de memoria, corte de batería): se relanza con los mismos parámetros (el caché y el autovector se reutilizan). No cuenta ni como pasa ni como falla; se anota cada interrupción.
- **Fallo del código** (excepción, p. ej. lista de raíces vacía, o JSON no generado con el proceso terminado): cuenta como **falla** en ese punto y se reporta el mensaje.
- **Primera raíz lejana** (err₁ grande): es un valor medido, no un error; se evalúa contra la tolerancia (casi seguro falla).
- Límite de reintentos por causa externa: 30 por X; si se agota, el punto se declara **no evaluable** y se excluye del recuento, con un mínimo de 8 puntos evaluables para dar veredicto global; con menos, no hay veredicto.
- Criterio global (precisado): la ley sobrevive si pasa en al menos 80 % de los puntos evaluables y ninguna desviación supera 3 veces su tolerancia.

## 3. Qué se sella: código y entorno

- Código: `docs/SHA256_E28.txt` cubre `ley_resolucion/*.py` y `ley_resolucion/*.json` en el commit de congelación (incluye `resolucion2.py`, `resolucion.py`, `analisis.py`, `contraste.py`). Las corridas deben usar exactamente esos archivos; se verifica con `sha256sum -c docs/SHA256_E28.txt` antes de lanzar, y se anota cualquier desviación.
- Entorno: Python, mpmath, `uname -a`, backend de mpmath (python o gmpy2) y número de procesos (PFI_WORKERS) de **cada** máquina se guardan en `docs/ENTORNO_E28_<máquina>.txt` y se commitean antes de lanzar. Un cambio de backend puede cambiar los últimos dígitos; las observables (dex) deben coincidir al nivel del ruido ya medido, y si no, se reporta.
- Datos nuevos: tras cada corrida, `sha256sum` de su `.json` y `.log`, añadidos a un fichero aparte `docs/SHA256_E28_resultados.txt` (no se sobrescribe el de congelación).
