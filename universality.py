"""Gaussian vs. Eisenstein prime angles at the same X: universality of the rigidity curve.

Panel 1: Var/mean of arc counts vs m/sqrt(N) for primes, Granville z=1000, and the z=1000 floor, both systems.
Panel 2: primes only, divided by each system's small-arc plateau (the lattice factor), vs m/sqrt(N),
         with the Rudnick-Waxman-type leading-order curve min(1, 2(1 - ln m/ln N)).
"""

import json
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import plots

E = int(sys.argv[1]) if len(sys.argv) > 1 else 9
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
g = json.load(open(os.path.join(OUT, f"gaussian_angles_1e{E}.json")))
e = json.load(open(os.path.join(OUT, f"eisenstein_angles_1e{E}.json")))
gfl = json.load(open(os.path.join(OUT, f"gaussian_floors_1e{E}.json")))
efl = e["floors"]


def curve(r, key):
    sv = r["sets"][key]["Sigma2"]
    m = np.array([x["m"] for x in sv])
    v = np.array([x["var"] / x["mean"] for x in sv])
    return m, v


fig, (a, b) = plt.subplots(1, 2, figsize=(13.5, 5), constrained_layout=True)
summary = {}
for r, fl, name, col in [(g, gfl["1000"] if "1000" in gfl else gfl.get(1000), "Gaussian Z[i]", plots.S1),
                         (e, efl["granville_z1000"], "Eisenstein Z[ω]", plots.S2)]:
    N = r["sets"]["primes"]["N"]
    m, vp = curve(r, "primes")
    _, vg = curve(r, "granville_z1000")
    keep = N / m >= 20
    x = m / math.sqrt(N)
    a.plot(x[keep], vp[keep], color=col, lw=1.8, label=f"{name} primes (N={N:,})")
    a.plot(x[keep], vg[keep], color=col, lw=1.1, ls="--", label=f"{name} Granville z=1000")
    a.axhline(fl, color=col, lw=1, ls=":", label=f"{name} independent-selection floor {fl:.2f}")
    plateau = float(np.median(vp[(m > 1) & (m < 0.02 * math.sqrt(N))]))
    b.plot(x[keep], vp[keep] / plateau, color=col, lw=1.8, label=f"{name}: primes ÷ plateau ({plateau:.3f})")
    err = np.sqrt(2 * m / N) * vp / plateau
    b.fill_between(x[keep], (vp / plateau - err)[keep], (vp / plateau + err)[keep], color=col, alpha=0.12, lw=0)
    i_big = np.where(keep)[0][-4:]
    summary[name] = {"N": N, "plateau": plateau, "floor_z1000": fl,
                     "largest_arcs": [{"m": float(m[i]), "K": float(N / m[i]), "primes": float(vp[i]),
                                       "granville_z1000": float(vg[i]), "se": float(math.sqrt(2 * m[i] / N) * vp[i])}
                                      for i in i_big]}
    # knee
    for lvl in (0.9, 0.7):
        rel = vp / plateau
        i = int(np.argmax(rel < lvl))
        if i > 0:
            t = (rel[i - 1] - lvl) / (rel[i - 1] - rel[i])
            mk = math.exp(math.log(m[i - 1]) + t * (math.log(m[i]) - math.log(m[i - 1])))
            summary[name][f"knee_{lvl}"] = mk / math.sqrt(N)
Nm = summary["Gaussian Z[i]"]["N"]
mm = np.logspace(-3, math.log10(Nm / 20), 300)
b.plot(mm / math.sqrt(Nm), np.minimum(1, 2 * (1 - np.log(mm) / math.log(Nm))), color=plots.INK2, lw=1, ls="-.",
       label="Leading order min(1, 2(1 − ln m / ln N))")
for ax in (a, b):
    ax.set_xscale("log")
    ax.axvline(1, color=plots.AXIS, lw=1)
    ax.set_xlabel("Arc size m / √N")
    ax.set_ylim(0, 1.1)
    ax.legend(loc="lower left", fontsize=8)
a.set_ylabel("Variance ÷ mean of the arc count")
b.set_ylabel("Var/mean ÷ small-arc plateau")
a.set_title("Both systems: primes (solid) beat their sieve model (dashed) and its floor (dotted)", fontsize=10)
b.set_title("Primes only, normalized by the lattice plateau", fontsize=10)
fig.suptitle(f"Universality check at X = $10^{{{E}}}$: Gaussian vs. Eisenstein prime angles",
             x=0.01, ha="left", fontsize=12, fontweight="semibold", color=plots.INK)
fig.savefig(os.path.join(OUT, f"11_universality_1e{E}.png"), dpi=200, bbox_inches="tight")
json.dump(summary, open(os.path.join(OUT, f"universality_1e{E}.json"), "w"), indent=1)
print(json.dumps(summary, indent=1))
