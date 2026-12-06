import sys, os, time, json
import multiprocessing as mpc
import mpmath as mp

# E28 (v2). Misma construccion y mismos resultados que resolucion.py, pero:
#  - las integrales J_n y D_n (el 90 % del coste) se calculan en paralelo (PFI_WORKERS procesos, por defecto 4)
#    y se guardan una a una en <salida>.cache: si el proceso muere, al relanzar se continua donde se quedo;
#  - la parte de primos de la matriz usa tablas (A[m], B[n]) en vez de recalcular senos;
#  - el autovector se guarda en <salida>.eig (si el calculo muere en la busqueda de raices, no se repite eigsy);
#  - el barrido de raices y los ceros de Riemann se reparten entre los mismos procesos.
# Uso: python3 resolucion2.py X N dps tmax salida.json [control]     (variable opcional PFI_WORKERS=4)
X = int(sys.argv[1]) if len(sys.argv) > 1 else 13
N = int(sys.argv[2]) if len(sys.argv) > 2 else 40
mp.mp.dps = int(sys.argv[3]) if len(sys.argv) > 3 else 60
TMAX = float(sys.argv[4]) if len(sys.argv) > 4 else 1e9
OUT = sys.argv[5] if len(sys.argv) > 5 else "out.json"
CONTROL = len(sys.argv) > 6 and sys.argv[6] == 'control'
NW = int(os.environ.get("PFI_WORKERS", "4"))
t0 = time.time()
def T(): return f"{time.time() - t0:.0f} s"
L = mp.log(X); pi = mp.pi
DPS = int(mp.mp.dps)
def S(v): return mp.nstr(v, DPS + 5)
def den(x): return mp.exp(x) - mp.exp(-x)

def tarea(a):
    tag, n = a
    if tag == "J":
        v = mp.quad(lambda x: mp.exp(x / 2) * mp.sin(2 * pi * n * x / L) / den(x), [0, L / 2, L])
    else:
        v = mp.quad(lambda x: (mp.exp(x / 2) * 2 * (1 - x / L) * mp.cos(2 * pi * n * x / L) - 2) / den(x), [0, L / 2, L])
    return tag, n, S(v)

CACHE = OUT + ".cache"
cab = f"#X={X} N={N} dps={DPS}"
J, Dd = {}, {}
if os.path.exists(CACHE):
    with open(CACHE) as f:
        lines = f.read().split("\n")
    if lines and lines[0] == cab:
        for ln in lines[1:]:
            p = ln.split(" ")
            if len(p) == 3:   # linea completa (la ultima puede estar cortada)
                (J if p[0] == "J" else Dd)[int(p[1])] = mp.mpf(p[2])
    else:
        os.remove(CACHE)
if not os.path.exists(CACHE):
    with open(CACHE, "w") as f: f.write(cab + "\n")
pend = [("J", n) for n in range(2 * N, -1, -1) if n not in J] + [("D", n) for n in range(N, -1, -1) if n not in Dd]
print(f"cache: {len(J)} J y {len(Dd)} D ya hechas; pendientes {len(pend)}; procesos {NW}", flush=True)
ctx = mpc.get_context("fork")
pool = ctx.Pool(NW) if NW > 1 else None
if pend:
    it = pool.imap_unordered(tarea, pend, chunksize=1) if pool else map(tarea, pend)
    hechas = 0
    with open(CACHE, "a") as f:
        for tag, n, s in it:
            (J if tag == "J" else Dd)[n] = mp.mpf(s)
            f.write(f"{tag} {n} {s}\n"); f.flush()
            hechas += 1
            if hechas % 50 == 0: print(f"  integrales {hechas}/{len(pend)}  ({T()})", flush=True)
Jf = lambda n: J[n] if n >= 0 else -J[-n]
cte = mp.euler + mp.log(4 * pi * (mp.exp(L) - 1) / (mp.exp(L) + 1))
print(f"integrales listas ({T()})", flush=True)

ks, lam = [], []
for p in [q for q in range(2, X + 1) if all(q % r for r in range(2, int(q ** 0.5) + 1))]:
    k = p
    while k <= X:
        ks.append(k); lam.append(mp.log(p)); k *= p
if CONTROL: ks = [k + 1 for k in ks]
w = [l / mp.sqrt(k) for k, l in zip(ks, lam)]
yy = [mp.log(k) for k in ks]
A = [mp.fsum(wi * mp.sin(2 * pi * m * y / L) for wi, y in zip(w, yy)) for m in range(N + 1)]
B = [mp.fsum(wi * 2 * (1 - y / L) * mp.cos(2 * pi * n * y / L) for wi, y in zip(w, yy)) for n in range(N + 1)]
Af = lambda m: A[m] if m >= 0 else -A[-m]

def QW(m, n):
    W02 = 32 * L * mp.sinh(L / 4) ** 2 * (L ** 2 - 16 * pi ** 2 * m * n) / ((L ** 2 + 16 * pi ** 2 * m ** 2) * (L ** 2 + 16 * pi ** 2 * n ** 2))
    Wp = B[abs(n)] if m == n else (Af(m) - Af(n)) / (pi * (n - m))
    WR = (cte + Dd[abs(n)]) if m == n else (Jf(m) - Jf(n)) / (pi * (n - m))
    return W02 - WR - Wp

EIG = OUT + ".eig"
ev = None
if os.path.exists(EIG):
    d = json.load(open(EIG))
    if d.get("cab") == cab:
        ev8 = [mp.mpf(s) for s in d["ev8"]]; v = [mp.mpf(s) for s in d["v"]]; ev = True
if ev is None:
    Q = mp.matrix(N + 1, N + 1)
    for j in range(N + 1):
        for k in range(j, N + 1):
            if j == 0 and k == 0: val = QW(0, 0)
            elif j == 0: val = mp.sqrt(2) * QW(0, k)
            else: val = QW(j, k) + QW(j, -k)
            Q[j, k] = Q[k, j] = val
    print(f"matriz construida en {T()}", flush=True)
    E, V = mp.eigsy(Q)
    evl = [E[i] for i in range(N + 1)]
    order = sorted(range(N + 1), key=lambda i: evl[i])
    ev8 = [evl[i] for i in order[:8]]
    i0 = order[0]
    v = [V[j, i0] for j in range(N + 1)]
    json.dump({"cab": cab, "ev8": [S(x) for x in ev8], "v": [S(x) for x in v]}, open(EIG, "w"))
    del Q, V, E
else:
    print(f"autovector recuperado de {EIG} ({T()})", flush=True)
print("menores autovalores de QW (par):", [mp.nstr(x, 6) for x in ev8[:6]])
c = {0: v[0]}
for j in range(1, N + 1): c[j] = c[-j] = v[j] / mp.sqrt(2)
a = {n: 2 * pi * n / L for n in range(-N, N + 1)}
def g(z): return mp.fsum(c[n] / (z - a[n]) for n in range(-N, N + 1))

zmax = min(float(a[N]) - 1, TMAX)
nz = int(zmax * 100) - 1          # puntos zz[i] = (i+1)/100
delta = mp.mpf(10) ** -12
def zzf(i): return mp.mpf(i + 1) / 100
def intenta(lo, hi, out):
    if g(lo) * g(hi) < 0:
        try:
            r = mp.findroot(g, (lo, hi), solver="anderson", tol=mp.mpf(10) ** (-mp.mp.dps // 2), maxsteps=200, verify=False)
            if lo <= r <= hi: out.append(r)
        except Exception: pass
def barrido(rng):
    i0, i1 = rng
    out = []
    gprev = g(zzf(i0))
    for i in range(i0, i1):
        gnext = g(zzf(i + 1))
        polos = [a[n] for n in range(0, N + 1) if zzf(i) < a[n] < zzf(i + 1)]
        if not polos:
            if gprev * gnext < 0: intenta(zzf(i), zzf(i + 1), out)
        else:
            pp = polos[0]
            intenta(zzf(i), pp - delta, out)
            intenta(pp + delta, zzf(i + 1), out)
        gprev = gnext
    return out
def cero(k): return mp.zetazero(k).imag
if pool: pool.close(); pool.join()
pool = ctx.Pool(NW) if NW > 1 else None      # nuevo pool: ya ven c, a, g
nch = max(1, NW * 8)
cortes = [round(nz * i / nch) for i in range(nch + 1)]
rngs = [(cortes[i], cortes[i + 1]) for i in range(nch) if cortes[i + 1] > cortes[i]]
res = pool.map(barrido, rngs, chunksize=1) if pool else [barrido(r) for r in rngs]
raices = sorted(r for rr in res for r in rr)
uniq = []
for r in raices:
    if not uniq or abs(r - uniq[-1]) > mp.mpf(10) ** -8: uniq.append(r)
raices = uniq
print(f"{len(raices)} raices reales positivas en (0, {zmax:.0f})  (t = {T()})", flush=True)
nzer = int(mp.nzeros(zmax)) + 3
zl = pool.map(cero, range(1, nzer + 1), chunksize=4) if pool else [cero(k) for k in range(1, nzer + 1)]
zeros = []
for z in zl:
    if z > zmax - 1: break
    zeros.append(z)
if pool: pool.close(); pool.join()
print("  k   cero de Riemann (mp.zetazero)        raiz mas cercana - cero     coincide?")
usadas = set()
for k, z in enumerate(zeros, 1):
    d, j = min(((abs(r - z), j) for j, r in enumerate(raices)), key=lambda t: t[0])
    usadas.add(j)
    if k <= 12 or k % 5 == 0 or d > 1e-6:
        print(f"{k:3d}   {mp.nstr(z, 15):>22s}   {mp.nstr(raices[j] - z, 3):>22s}")
print(f"ceros en el rango: {len(zeros)}; reproducidos a < 1e-30: {sum(1 for z in zeros if min(abs(r - z) for r in raices) < mp.mpf(10) ** -30)}; a < 1e-6: {sum(1 for z in zeros if min(abs(r - z) for r in raices) < mp.mpf(10) ** -6)}")
consec = 0
for z in zeros:
    if min(abs(r - z) for r in raices) < mp.mpf(10) ** -6: consec += 1
    else: break
print(f"ceros consecutivos desde k=1 a < 1e-6: {consec} (hasta t = {mp.nstr(zeros[consec-1], 6) if consec else 0}); X = {X}, t/X = {float(zeros[consec-1])/X if consec else 0:.2f}")
esp = [r for j, r in enumerate(raices) if j not in usadas]
print(f"raices que no son ceros de Riemann (espurias): {len(raices) - len(usadas)}", [mp.nstr(r, 6) for r in esp][:12])

data = {"X": X, "N": N, "dps": int(mp.mp.dps), "zmax": zmax,
        "eig": [mp.nstr(x, 15) for x in ev8],
        "gamma": [float(z) for z in zeros],
        "err": [mp.nstr(min(abs(r - z) for r in raices), 8) for z in zeros]}
json.dump(data, open(OUT, "w"))
print("guardado", OUT)
