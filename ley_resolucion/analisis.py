import sys, glob, json
import numpy as np

# Uso: python3 analisis.py [carpeta_con_x*.json]   (los JSON los escribe resolucion.py)
# Para cada X: lam_min de la forma de Weil, error del cero 1, pendiente de log10(error) frente a gamma,
# nº de ceros consecutivos reproducidos a < 1e-6 y altura T*; ajuste lineal de -log10(err1) en X.
ruta = sys.argv[1] if len(sys.argv) > 1 else "."
D = {}
for f in glob.glob(ruta + "/x*.json"):
    d = json.load(open(f))
    if "_" in f.split("/")[-1]: continue          # variantes de N (x13_130.json) se ignoran
    D[d["X"]] = d
Xs = sorted(D)
def pp(X):  # potencias de primo <= X
    n = 0
    for k in range(2, X + 1):
        for p in range(2, k + 1):
            if k % p == 0:
                m = k
                while m % p == 0: m //= p
                n += (m == 1); break
    return n
print("  X   N  dps    lam_min   log10err1  dex/gamma  ceros<1e-6   T*(1e-6)  T*/X  pot.primo  ceros/pot.primo")
fil = []
for X in Xs:
    d = D[X]; g = np.array(d["gamma"]); e = np.array([float(x) for x in d["err"]])
    le = np.log10(np.maximum(e, 1e-300)); m = (le > -d["dps"] / 2 + 4) & (le < -3)
    b = np.polyfit(g[m], le[m], 1)[0]
    c = 0
    for x in e:
        if x < 1e-6: c += 1
        else: break
    T = g[c - 1] if c else 0.0
    fil.append((X, float(d["eig"][0]), le[0], b, c, T))
    print(f"{X:3d} {d['N']:3d} {d['dps']:4d}  {float(d['eig'][0]):9.2e}  {le[0]:8.2f}   {b:7.4f}   {c:5d}     {T:8.2f}  {T / X:5.2f}   {pp(X):4d}      {c / pp(X):5.2f}")
f = np.array(fil); sel = f[:, 0] >= 8
if sel.sum() >= 3:
    for nom, col in (("-log10(err1)", -f[:, 2]), ("-log10(lam_min)", -np.log10(f[:, 1]))):
        p = np.polyfit(f[sel, 0], col[sel], 1); r = col[sel] - np.polyval(p, f[sel, 0])
        print(f"{nom} = {p[0]:.4f} X {p[1]:+.3f}   (X >= 8; rms {r.std():.3f} dex; {p[0] * np.log(10):.2f} nats por unidad de X)")
if (f[:, 0] >= 11).sum() >= 3:
    p = np.polyfit(f[f[:, 0] >= 11, 0], f[f[:, 0] >= 11, 5], 1)
    print(f"T*(1e-6) = {p[0]:.2f} X {p[1]:+.1f}   (X >= 11)")
