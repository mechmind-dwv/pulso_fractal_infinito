import mpmath as mp
from fractions import Fraction

# Uso: python3 i41_theta.py            (~5 s, 400 digitos)
# I.4.1: T_n = sum_{lambda in Z[i]} lambda^n exp(-pi|lambda|^2);  r_k = T_4k / (T_0 (varpi/pi)^4k) racional, den | 4^k
mp.mp.dps = 400
R = 17
pts = [(i, j) for i in range(-R, R + 1) for j in range(-R, R + 1) if i * i + j * j <= R * R]
w = {p: mp.exp(-mp.pi * (p[0] ** 2 + p[1] ** 2)) for p in pts}
lam = {p: mp.mpc(*p) for p in pts}
T = lambda n: mp.re(mp.fsum(lam[p] ** n * w[p] for p in pts))
varpi = 2 * mp.quad(lambda t: 1 / mp.sqrt(1 - t ** 4), [0, 1])
T0 = T(0)
print("T0 =", mp.nstr(T0, 12), "  sqrt2*varpi/pi =", mp.nstr(mp.sqrt(2) * varpi / mp.pi, 12), "  varpi =", mp.nstr(varpi, 12))
print("T4/T0 =", mp.nstr(T(4) / T0, 10), "  (1/4)(varpi/pi)^4 =", mp.nstr((varpi / mp.pi) ** 4 / 4, 10))
c = varpi / mp.pi
rk = {}
for k in range(1, 31):
    num = T(4 * k) / (T0 * c ** (4 * k)) * 4 ** k
    rk[k] = (int(mp.nint(num)), float(abs(num - mp.nint(num))))
    if k <= 5 or k == 30: print(k, Fraction(rk[k][0], 4 ** k) if k <= 5 else "(entero/4^30)", " error al entero:", mp.nstr(abs(num - mp.nint(num)), 3))
print("peor error al entero (k <= 30):", max(v[1] for v in rk.values()))
print("log|T_120| = %s;  0.5 log(120!/pi^120) = %s;  log 120! = %s" % (
    mp.nstr(mp.log(abs(T(120))), 6), mp.nstr(0.5 * (mp.log(mp.factorial(120)) - 120 * mp.log(mp.pi)), 6), mp.nstr(mp.log(mp.factorial(120)), 6)))
x = abs(rk[30][0]); v = 0
while x % 3 == 0: x //= 3; v += 1
print("exponente de 3 en el numerador de r_30:", v, " (n*3/8 = 45: la theta simple NO tiene la divisibilidad completa)")
