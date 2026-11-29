import numpy as np
from fractions import Fraction
from math import factorial

# Uso: python3 lemniscata.py            (~3 s)
# 1) I.1: valores de G(x) con primos.  2) I.3: A_n = sl^(n)(0), sl'' = -2 sl^3; exponentes de p en A_n.
N = 2_000_000
sv = np.ones(N + 1, bool); sv[:2] = False
for i in range(2, int(N ** .5) + 1):
    if sv[i]: sv[i * i::i] = False
Lam = np.zeros(N + 1)
for p in np.nonzero(sv)[0]:
    k = p
    while k <= N: Lam[k] = np.log(p); k *= p
g = 0.5772156649015329
print("G(x) con primos (texto: 1.749, 3.671, 11.040, -12.268)")
for x in (10 ** 4, 10 ** 5, 10 ** 6, 2 * 10 ** 6):
    m = np.arange(1, x + 1)
    print(x, round(float(np.sum(Lam[1:x + 1] * (x / m - 1)) - x * np.log(x) + (1 + g) * x), 3))
M = 202
c = [Fraction(0)] * (M + 1); c[1] = Fraction(1)
for n in range(3, M + 1):
    s = Fraction(0)
    for i in range(1, n - 2):
        for j in range(1, n - 2 - i):
            k = n - 2 - i - j
            if k >= 1: s += c[i] * c[j] * c[k]
    c[n] = -2 * s / (n * (n - 1))
def vp(x, p):
    x = abs(x); v = 0
    while x % p == 0: x //= p; v += 1
    return v
print("\nexponente de p en A_n (texto: n=17 -> 6,2,1; 49 -> 19,7,4; 101 -> 37,14,9; 201 -> 75,29,18; split 0)")
print("   n      p=3  p=7 p=11 | p=5 p=13")
for n in (17, 49, 101, 201):
    A = c[n] * factorial(n); assert A.denominator == 1; A = int(A)
    print(f"{n:4d}  {[vp(A, p) for p in (3, 7, 11)]}  {[vp(A, p) for p in (5, 13)]}" + (f"   A_17 = {A}" if n == 17 else ""))
bad = 0
for n in range(1, M + 1, 4):
    A = int(c[n] * factorial(n))
    for p in (3, 7, 11, 19, 23, 31):
        if vp(A, p) < (n * p) // (p * p - 1): bad += 1
print("violaciones de v_p(A_n) >= floor(n p/(p^2-1)) para n<=%d, n=1 mod 4, p inerte en {3,7,11,19,23,31}: %d" % (M, bad))
