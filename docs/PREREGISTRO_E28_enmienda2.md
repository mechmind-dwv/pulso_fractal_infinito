# Enmienda 2 al preregistro E28 (fe de erratas del manifiesto)

Fecha: 8 dic 2026. No cambia leyes, predicciones, tolerancias ni reglas.

El manifiesto `docs/SHA256_E28.txt` (commit de congelación 033b706e3e845d93162b2749b8a5cf50f056fd92) se generó con `sha256sum ley_resolucion/*.json ley_resolucion/*.py` en la máquina de origen y por ello incluye dos salidas de prueba que no están versionadas (ignoradas por `.gitignore`): `ley_resolucion/prueba_n13.json` y `ley_resolucion/prueba_o13.json`. Las corridas preregistradas no las leen. En un clon público esas dos entradas figuran como no encontradas.

Verificación correcta en un clon:

    grep -v 'ley_resolucion/prueba_' docs/SHA256_E28.txt | sha256sum -c -

Resultado esperado: OK en los cuatro scripts y en los JSON versionados. La diferencia se anota aquí como desviación documentada; el manifiesto original no se modifica.

Observación de reproducción (verificador externo, 8 dic 2026): Linux/aarch64, Python 3.12.3, mpmath 1.4.1 (backend Python), frente a Android, Python 3.14.10, mpmath 1.4.1 en la máquina de origen. Se registra cada entorno en `docs/ENTORNO_E28_<máquina>.txt` antes de lanzar corridas.
