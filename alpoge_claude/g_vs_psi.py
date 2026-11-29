import sys
import numpy as np

# Uso: python3 g_vs_psi.py [archivo_ceros]     (por defecto ../analisis_avanzado/ceros_100k.txt; ~25 s)
# Parte I de Alpoge-Claude: G(x) = sum Lambda(n)(x/n-1)_+ - x ln x + (1+gamma)x tiene la formula explicita
#   G(x) = ln 2pi - sum_rho x^rho/(rho(rho-1)) + O(x^-2).
# Se compara con la reconstruccion de psi(x) de E07 (peso 1/rho en lugar de 1/(rho(rho-1))).
t = np.loadtxt(sys.argv[1] if len(sys.argv) > 1 else "../analisis_avanzado/ceros_100k.txt")
gam = 0.5772156649015329
N = 2_000_001
sv = np.ones(N, bool); sv[:2] = False
for i in range(2, int(N ** .5) + 1):
    if sv[i]: sv[i * i::i] = False
Lam = np.zeros(N)
for p in np.nonzero(sv)[0]:
    k = p
    while k < N: Lam[k] = np.log(p); k *= p


def G_exact(x):
    m = np.arange(1, int(x) + 1)
    return np.sum(Lam[1:int(x) + 1] * (x / m - 1)) - x * np.log(x) + (1 + gam) * x


def psi_exact(x):
    return np.sum(Lam[1:int(x) + 1]) - 0.5 * Lam[int(x)] * (x == int(x))


def triv(x):  # ceros triviales -2k: el termino O(x^-2)
    return -sum(x ** (-2.0 * k) / (2 * k * (2 * k + 1)) for k in range(1, 40))


def G_zeros(x, g):
    rho = 0.5 + 1j * g
    return np.log(2 * np.pi) - 2 * np.real(np.sum(x ** rho / (rho * (rho - 1)))) + triv(x)


def psi_zeros(x, g):
    lx = np.log(x)
    a = 0.5 * np.cos(g * lx) + g * np.sin(g * lx)
    return x - 2 * np.sqrt(x) * np.sum(a / (0.25 + g ** 2)) - np.log(2 * np.pi) - 0.5 * np.log(1 - x ** -2.0)


print("sum 1/(rho(1-rho)) con K ceros (teorico 2+gamma-ln 4pi = %.6f):" % (2 + gam - np.log(4 * np.pi)))
for K in (100, 1000, 100000):
    if K <= len(t): print(f"  K = {K:6d}: {2 * np.sum(1 / (0.25 + t[:K] ** 2)):.6f}")
xs = np.linspace(2.0, 60.0, 1500) + 1e-9
Ge = np.array([G_exact(x) for x in xs]); Pe = np.array([psi_exact(x) for x in xs])
print("\nRMS en [2,60] al reconstruir con K ceros")
print(f"{'K':>7s} {'G(x)':>11s} {'psi(x) (E07)':>13s}")
for K in (10, 100, 1000, 10000, 100000):
    if K > len(t): break
    eg = np.sqrt(np.mean((np.array([G_zeros(x, t[:K]) for x in xs]) - Ge) ** 2))
    ep = np.sqrt(np.mean((np.array([psi_zeros(x, t[:K]) for x in xs]) - Pe) ** 2))
    print(f"{K:7d} {eg:11.2e} {ep:13.3f}")
rng = np.random.default_rng(0)
g = np.sort(rng.uniform(t[0], t[999], 1000))
print("control, 1000 gammas al azar:  G %.3f   psi %.3f" % (
    np.sqrt(np.mean((np.array([G_zeros(x, g) for x in xs]) - Ge) ** 2)),
    np.sqrt(np.mean((np.array([psi_zeros(x, g) for x in xs]) - Pe) ** 2))))
print("\nG(x) exacto (primos) frente a G(x) con 1e5 ceros, y la cota 0.0462 sqrt(x) (vale si todos los ceros estan en la recta)")
for x in (1e4, 1e5, 1e6, 2e6):
    print(f"{x:9.0f}  primos {G_exact(x):9.3f}  ceros {G_zeros(x, t):9.3f}  G-ln2pi {G_exact(x) - np.log(2 * np.pi):8.3f}  cota {0.0462 * x ** .5:6.1f}")
xs2 = np.exp(np.random.default_rng(1).uniform(np.log(1e3), np.log(2e6), 1500))
r = np.array([(G_exact(x) - np.log(2 * np.pi)) / np.sqrt(x) for x in xs2])
print("max |G - ln 2pi|/sqrt(x) en 1500 x en [1e3, 2e6]: %.4f  (cota 0.0462)" % np.abs(r).max())
