import sys, json, math
d = json.load(open(sys.argv[1])); X = d["X"]
e = [float(x) for x in d["err"]]; g = d["gamma"]
lam = float(d["eig"][0])
c = 0
for x in e:
    if x < 1e-6: c += 1
    else: break
T = g[c-1] if c else 0.0
pe = 5.245*X - 13.46; pl = 5.264*X - 9.89; pT = 11.5*X - 23
print(f"X={X} N={d['N']} dps={d['dps']}")
print(f"-log10 err1: medido {-math.log10(e[0]):.2f}  predicho {pe:.2f}  dif {-math.log10(e[0])-pe:+.2f} dex")
print(f"-log10 lam : medido {-math.log10(lam):.2f}  predicho {pl:.2f}  dif {-math.log10(lam)-pl:+.2f} dex")
print(f"T* (1e-6)  : medido {T:.1f}  predicho {pT:.1f}   ({c} ceros consecutivos)")
print("autovalores:", d["eig"])
