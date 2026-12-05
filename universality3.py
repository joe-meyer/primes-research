"""Three imaginary quadratic fields at X = 1e9: Z[i] (4 units), Z[omega] (6 units), Z[sqrt-2] (2 units).

Chart: primes' Var/mean vs m/sqrt(N) for all three (left), and their sieve models + floors (right).
Stats: pairwise chi-square of the curves for arc sizes m >= 1000, K >= 20 (every 3rd m).
"""

import itertools
import json
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

import plots

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
SYS = {
    "Z[i] (square lattice, 4 units)": (json.load(open(os.path.join(OUT, "gaussian_angles_1e9.json"))),
                                       json.load(open(os.path.join(OUT, "gaussian_floors_1e9.json")))["1000"], plots.S1),
    "Z[ω] (hexagonal, 6 units)": (json.load(open(os.path.join(OUT, "eisenstein_angles_1e9.json"))), None, plots.S2),
    "Z[√−2] (rectangular, 2 units)": (json.load(open(os.path.join(OUT, "sqrt2_angles_1e9.json"))), None, plots.S3),
}
for k, (r, fl, c) in SYS.items():
    if fl is None:
        SYS[k] = (r, r["floors"]["granville_z1000"], c)


def curve(r, key):
    sv = r["sets"][key]["Sigma2"]
    return np.array([x["m"] for x in sv]), np.array([x["var"] / x["mean"] for x in sv])


fig, (a, b) = plt.subplots(1, 2, figsize=(13.5, 5), constrained_layout=True, sharey=True)
summary = {}
for name, (r, fl, col) in SYS.items():
    N = r["sets"]["primes"]["N"]
    m, vp = curve(r, "primes")
    _, vg = curve(r, "granville_z1000")
    keep = N / m >= 20
    x = m / math.sqrt(N)
    a.plot(x[keep], vp[keep], color=col, lw=1.8, label=f"{name}: N={N:,}")
    err = np.sqrt(2 * m / N) * vp
    a.fill_between(x[keep], (vp - err)[keep], (vp + err)[keep], color=col, alpha=0.12, lw=0)
    b.plot(x[keep], vg[keep], color=col, lw=1.4, ls="--", label=f"{name}: Granville z=1000")
    b.axhline(fl, color=col, lw=1, ls=":", label=f"{name}: floor {fl:.3f}")
    sp = r["sets"]["primes"]["spacing"]
    summary[name] = {"N": N, "floor_z1000": fl, "spacing_var": sp["var"], "acf1": sp["acf"][0],
                     "plateau": float(np.median(vp[(m > 1) & (m < 0.02 * math.sqrt(N))]))}
for ax in (a, b):
    ax.set_xscale("log")
    ax.axvline(1, color=plots.AXIS, lw=1)
    ax.set_xlabel("Arc size m / √N")
    ax.set_ylim(0, 1.05)
    ax.legend(loc="lower left", fontsize=8)
a.set_ylabel("Variance ÷ mean of the arc count")
a.set_title("Primes: one curve for three different lattices (±1 SE bands)", fontsize=10)
b.set_title("Sieve models (dashed) level off above their floors (dotted)", fontsize=10)
fig.suptitle("Prime-ideal angles in three imaginary quadratic fields, norms ≤ $10^9$",
             x=0.01, ha="left", fontsize=12, fontweight="semibold", color=plots.INK)
fig.savefig(os.path.join(OUT, "13_universality_three_fields.png"), dpi=200, bbox_inches="tight")

print("Per-system:", json.dumps(summary, indent=1, ensure_ascii=False))
print("\nPairwise chi-square, arc sizes m >= 1000 (K >= 20, every 3rd point):")
names = list(SYS)
for key in ["primes", "granville_z1000", "cramer2d"]:
    for p, q in itertools.combinations(names, 2):
        rp, rq = SYS[p][0], SYS[q][0]
        N = rp["sets"][key]["N"]
        zs = []
        for i, (u, v) in enumerate(zip(rp["sets"][key]["Sigma2"], rq["sets"][key]["Sigma2"])):
            K = N / u["m"]
            if K < 20 or u["m"] < 1000 or i % 3:
                continue
            va, vb = u["var"] / u["mean"], v["var"] / v["mean"]
            zs.append((va - vb) / (math.sqrt(2 / K) * math.hypot(va, vb)))
        zs = np.array(zs)
        c2 = float((zs**2).sum())
        print(f"  {key:>16}: {p.split(' ')[0]:>7} vs {q.split(' ')[0]:<7} chi2={c2:5.1f}/{len(zs)}  "
              f"p={stats.chi2.sf(c2, len(zs)):.3g}")
