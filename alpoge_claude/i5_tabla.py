import time
import numpy as np
import mpmath as mp

# Uso: python3 i5_tabla.py            (~4 min en PC; mas en movil)
# Ejemplo de I.5: q = 11, d = 1319, N = 16 (n = 4), x = 1000, b = 10, a = 1e4, peso 10 en la celda distinguida
# (fila 1) y 0.05 en las demas. Reproduce P, M y los excesos P - M al mover la celda por las 4 columnas, y R_{q,d}(1000).
mp.mp.dps = 20
q, d, N, a, b, x = 11, 1319, 16, 10 ** 4, 10.0, 1000
gam = float(mp.euler)
def leg(r, p):
    r %= p
    return 0 if r == 0 else (1 if pow(r, (p - 1) // 2, p) == 1 else -1)
chi_d = lambda r: leg(r, d)
chi_q = lambda r: leg(r, q)
chi_qd = lambda r: chi_q(r) * chi_d(r)
def Lp_over_L(chi, mod):   # L'/L(1,chi) con Hurwitz: L(s) = mod^-s sum chi(r) zeta(s, r/mod); se evita el polo con digamma y Stieltjes
    F0 = F1 = mp.mpf(0)
    for r in range(1, mod):
        c = chi(r)
        if c:
            al = mp.mpf(r) / mod
            F0 -= c * mp.digamma(al); F1 -= c * mp.stieltjes(1, al)
    return float(-mp.log(mod) + F1 / F0)
t0 = time.time(); LpL = Lp_over_L(chi_d, d)
print("L'/L(1,chi_d) = %.6f  (%.0f s)" % (LpL, time.time() - t0), flush=True)
lim = int(a / 0.05) + 1
sv = np.ones(lim + 1, bool); sv[:2] = False
for i in range(2, int(lim ** .5) + 1):
    if sv[i]: sv[i * i::i] = False
primes = [int(p) for p in np.nonzero(sv)[0]]
col = lambda r: min(r % N, N - r % N)
def P_sum(dc):
    tot = 0.0
    for p in primes:
        if p in (2, q): continue
        r = p
        while r <= lim:
            coef = 1 - chi_d(r)
            if coef:
                v = (1 + chi_q(r)) // 2
                w = b if (v == 1 and col(r) == dc) else 0.05
                if a / r - w > 0: tot += coef * np.log(p) * (a / r - w)
            r *= p
    return tot
wlog = (np.log(b) + 7 * np.log(0.05)) / 8
M = a * (np.log(a) - 1 - gam + LpL - wlog)
print("M = %.3f   (texto 84463.394)" % M)
ex = []
for c in (1, 3, 5, 7):
    P = P_sum(c); ex.append(P - M)
    print(f"celda distinguida en la columna [{c}]: P = {P:.3f}  P - M = {P - M:.2f}")
print("(texto: P = 84701.032 en [1]; excesos 237.64, -300.26, -176.73, 229.13; media -2.55)  media = %.4f" % np.mean(ex))
tab = {}
for p in primes:
    if p >= 62: break
    if p in (2, q) or chi_d(p) != -1: continue
    tab.setdefault(((1 + chi_q(p)) // 2, col(p)), []).append(p)
print("tabla (fila, columna): primos < 62 con coeficiente no nulo:", dict(sorted(tab.items())))
def Gchi(chi, lpl):
    s = 0.0
    for p in primes:
        if p > x: break
        r = p
        while r <= x: s += np.log(p) * chi(r) * (x / r - 1); r *= p
    return s + x * lpl
G0 = Gchi(lambda r: 1, 0.0) - x * np.log(x) + (1 + gam) * x
Gq, Gd, Gqd = Gchi(chi_q, Lp_over_L(chi_q, q)), Gchi(chi_d, LpL), Gchi(chi_qd, Lp_over_L(chi_qd, q * d))
R = G0 + Gq - Gd - Gqd
print("G = %.3f  G_q = %.3f  G_d = %.3f  G_qd = %.3f   R_{q,d}(1000) = %.3f (texto -2.163);  (10/8) R = %.3f (texto -2.70)" % (G0, Gq, Gd, Gqd, R, 1.25 * R))
