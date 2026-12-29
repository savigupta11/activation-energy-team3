import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

Ns = np.array([52, 106, 214])
res = {}
for kind, folder in (("linear", "part1"), ("tailed", "part3")):
    for N in Ns:
        step, r = np.loadtxt(f"{folder}/rg2_{kind}_{N}.dat", unpack=True)
        blocks = [b.mean() for b in np.array_split(r, 5)]
        res[kind, N] = (r.mean(), np.std(blocks, ddof=1)/np.sqrt(5))
        print(kind, N, "samples=%d Rg2 = %.3f +/- %.3f" % (len(r), *res[kind, N]))
        plt.plot(step, r, lw=0.5)
        plt.xlabel("step"); plt.ylabel("Rg^2"); plt.title(f"{kind} N={N}")
        plt.savefig(f"time_{kind}_{N}.png", dpi=200); plt.close()

# Part 1: slope of ln<Rg^2> against ln N is 2 nu
x = np.log(Ns)
mean = np.array([res["linear", N][0] for N in Ns])
dy = np.array([res["linear", N][1] for N in Ns])/mean
slope, c = np.polyfit(x, np.log(mean), 1)
w = (x - x.mean())/np.sum((x - x.mean())**2)
nu, dnu = slope/2, np.sqrt(np.sum((w*dy)**2))/2
print("nu = %.3f +/- %.3f" % (nu, dnu))
plt.errorbar(x, np.log(mean), yerr=dy, fmt="o", capsize=4, label="Simulation")
plt.plot(x, slope*x + c, label=f"Fit: nu = {nu:.3f} +/- {dnu:.3f}")
plt.xlabel("ln N"); plt.ylabel("ln <Rg^2>"); plt.legend()
plt.savefig("linear_fit.png", dpi=200); plt.close()

# Part 3: contraction factor
for N in Ns:
    (a, da), (b, db) = res["tailed", N], res["linear", N]
    g = a/b
    print(N, "g_MD = %.3f +/- %.3f  diff = %+.3f"
          % (g, g*np.hypot(da/a, db/b), g - 31/81))
