import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def stats(filename):
    step, r = np.loadtxt(filename, unpack=True)
    blocks = [b.mean() for b in np.array_split(r, 5)]   # 5 block averages
    return step, r, r.mean(), np.std(blocks, ddof=1)/np.sqrt(5)

g_theory = 31/81                                        # from Part 2

for N in (52, 106, 214):
    step, r, a, da = stats(f"rg2_tailed_{N}.dat")        # tailed molecule
    _, _, b, db = stats(f"../part1/rg2_linear_{N}.dat")  # linear chain
    g = a/b
    dg = g*np.hypot(da/a, db/b)                          # error of a ratio
    print("N=%d samples=%d" % (N, len(r)))
    print("  tailed Rg2 = %.3f +/- %.3f" % (a, da))
    print("  linear Rg2 = %.3f +/- %.3f" % (b, db))
    print("  g_MD = %.3f +/- %.3f, g_MD - g_theory = %+.3f" % (g, dg, g - g_theory))

    plt.plot(step, r, lw=0.5)
    plt.xlabel("step"); plt.ylabel("Rg^2"); plt.title(f"Tailed N={N}")
    plt.savefig(f"time_tailed_{N}.png", dpi=200); plt.close()
