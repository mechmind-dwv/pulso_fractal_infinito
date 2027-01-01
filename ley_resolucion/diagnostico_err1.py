# Diagnostico (no forma parte del contraste preregistrado): re-extrae la raiz
# cercana a gamma1 desde el autovector guardado (.eig) a dps alto, para
# comprobar si el fallo de err1 en X=44,45,46 es suelo del extractor sellado.
import json
import mpmath as mp
mp.mp.dps = 700
GAMMA1 = mp.zetazero(1).imag
for X, N, pred in [(44,440,221.09),(45,450,226.50),(46,460,231.91),(47,470,237.32)]:
    d = json.load(open(f'x{X}_{N}.json.eig'))
    v = [mp.mpf(s) for s in d['v']]
    L = mp.log(X); pi = mp.pi
    c = {0: v[0]}
    for j in range(1, N+1): c[j] = c[-j] = v[j]/mp.sqrt(2)
    a = {n: 2*pi*n/L for n in range(-N, N+1)}
    def g(z): return mp.fsum(c[n]/(z-a[n]) for n in range(-N, N+1))
    # Newton desde gamma1: la raiz esta a <1e-190, un paso basta y sobra
    h = mp.mpf('1e-30')
    gp = (g(GAMMA1+h)-g(GAMMA1-h))/(2*h)
    r = GAMMA1 - g(GAMMA1)/gp
    err = abs(r - GAMMA1)
    print(f'X={X} err1 re-extraido -log10 = {-mp.log10(err):.3f}  predicho {pred}', flush=True)
