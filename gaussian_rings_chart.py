"""Chart: ring-averaged Var/mean vs K for primes, the matched-z Granville model, and its floor, at 1e8..1e10."""

import json
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import plots

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
fig, axes = plt.subplots(1, 3, figsize=(15, 4.8), sharey=True, constrained_layout=True)
table = []
for ax, e in zip(axes, [8, 9, 10]):
    r = json.load(open(os.path.join(OUT, f"gaussian_rings_1e{e}.json")))
    K = np.array(r["Ks"])
    z = r["z"]
    rings = r["rings"]
    g = f"granville_z{z}"
    vp = np.array([x["primes"]["var_over_mean"] for x in rings])
    vg = np.array([x[g]["var_over_mean"] for x in rings])
    fl = np.array([x["floor"] for x in rings])
    n = len(rings)
    mp, sp = vp.mean(0), vp.std(0, ddof=1) / math.sqrt(n)
    mg, sg = vg.mean(0), vg.std(0, ddof=1) / math.sqrt(n)
    ax.errorbar(K, mp, yerr=2 * sp, color=plots.S1, marker="o", ms=3.5, lw=1.6, capsize=2, label="Gaussian primes")
    ax.errorbar(K, mg, yerr=2 * sg, color=plots.S2, marker="o", ms=3.5, lw=1.2, ls="--", capsize=2,
                label=f"Granville model, z = {z:,} (u = 3)")
    ax.axhline(fl.mean(), color=plots.S2, lw=1.1, ls=":", label=f"Independent-selection floor (ring mean {fl.mean():.2f})")
    ax.set_xscale("log")
    ax.invert_xaxis()
    ax.set_ylim(0, 1.05)
    ax.set_xlabel("Number of arcs K (fewer arcs = larger arcs →)")
    ax.set_title(f"Norms up to $10^{{{e}}}$: {n} dyadic rings, mean ± 2 SE", fontsize=10)
    d = fl[:, None] - vp
    zsc = d.mean(0) / (d.std(0, ddof=1) / math.sqrt(n))
    for k_show in (10, 25, 63, 100):
        i = int(np.argmin(np.abs(K - k_show)))
        table.append({"X": 10**e, "z": z, "K": int(K[i]), "primes": float(mp[i]), "se": float(sp[i]),
                      "model": float(mg[i]), "floor": float(fl.mean()), "z_below_floor": float(zsc[i])})
axes[0].set_ylabel("Variance ÷ mean of the arc count")
axes[0].legend(loc="lower left", fontsize=8)
fig.suptitle("With the sieve level matched across scales ($z = X^{1/3}$), the primes break the floor by more as X grows",
             x=0.01, ha="left", fontsize=12, fontweight="semibold", color=plots.INK)
fig.savefig(os.path.join(OUT, "12_gaussian_rings.png"), dpi=200, bbox_inches="tight")
json.dump(table, open(os.path.join(OUT, "gaussian_rings_summary.json"), "w"), indent=1)
for t in table:
    print(f"X=1e{round(math.log10(t['X']))} K={t['K']:>3}: primes {t['primes']:.3f}±{t['se']:.3f} model {t['model']:.3f} "
          f"floor {t['floor']:.3f}  below floor by {t['z_below_floor']:+.1f} sigma")
