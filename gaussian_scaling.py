"""Where do the sieve models part from the Gaussian primes, and does that point scale like sqrt(N)?

For each X, compare Var/mean of arc counts (primes vs Granville z) as a function of m / sqrt(N).
Departure point: the smallest m beyond which (model - primes) stays above 0.03 and above 2 sigma,
where sigma ~ sqrt(2/K) * value (single-realization variance estimate, K = N/m arcs).
"""

import json
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import plots

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
EXPS = [8, 9, 10]
COL = {8: plots.S3, 9: plots.S2, 10: plots.S1}


def curve(r, key):
    sv = r["sets"][key]["Sigma2"]
    m = np.array([x["m"] for x in sv])
    v = np.array([x["var"] / x["mean"] for x in sv])
    return m, v


def departure(m, vp, vm, N):
    K = N / m
    sig = np.sqrt(2 / K) * np.sqrt(vp**2 + vm**2)
    ok = ((vm - vp) > 0.03) & ((vm - vp) > 2 * sig) & (K >= 20)
    # first index after which the condition holds for all larger m with K >= 20
    idx = None
    for i in range(len(m)):
        if K[i] < 20:
            break
        if ok[i] and all(ok[j] for j in range(i, len(m)) if K[j] >= 20):
            idx = i
            break
    return None if idx is None else float(m[idx])


fig, axes = plt.subplots(1, 2, figsize=(13, 4.8), constrained_layout=True)
rows = []
for e in EXPS:
    path = os.path.join(OUT, f"gaussian_angles_1e{e}.json")
    if not os.path.exists(path):
        continue
    r = json.load(open(path))
    N = r["sets"]["primes"]["N"]
    m, vp = curve(r, "primes")
    keep = N / m >= 20
    for ax, key, title in [(axes[0], "granville_z1000", "z = 1000"), (axes[1], "granville_z100", "z = 100")]:
        _, vm = curve(r, key)
        ax.plot(m[keep] / math.sqrt(N), vp[keep], color=COL[e], lw=1.8, label=f"Primes, X = $10^{{{e}}}$")
        ax.plot(m[keep] / math.sqrt(N), vm[keep], color=COL[e], lw=1.2, ls="--", label=f"Granville {title}, X = $10^{{{e}}}$")
    # knee of the primes' own curve: where Var/mean first falls below 0.80 and 0.60 (log-interpolated)
    knees = {}
    for lvl in (0.80, 0.60):
        i = int(np.argmax(vp < lvl))
        if i > 0 and vp[i] < lvl:
            t = (vp[i - 1] - lvl) / (vp[i - 1] - vp[i])
            mk = math.exp(math.log(m[i - 1]) + t * (math.log(m[i]) - math.log(m[i - 1])))
            knees[lvl] = mk
            print(f"    primes cross {lvl:.2f} at m = {mk:,.0f} = {mk / math.sqrt(N):.3f} sqrtN = {mk / N:.2e} N")
    d1000 = departure(m, vp, curve(r, "granville_z1000")[1], N)
    d100 = departure(m, vp, curve(r, "granville_z100")[1], N)
    rows.append({"X": 10**e, "N": N, "sqrtN": math.sqrt(N), "depart_z1000": d1000, "depart_z100": d100,
                 "knee_080": knees.get(0.80), "knee_060": knees.get(0.60)})
    print(f"X=1e{e}: N={N:,} sqrtN={math.sqrt(N):,.0f}  departure z=1000: m={d1000} "
          f"({d1000 / math.sqrt(N) if d1000 else float('nan'):.2f} sqrtN)   z=100: m={d100} "
          f"({d100 / math.sqrt(N) if d100 else float('nan'):.2f} sqrtN)")
    # values at fixed multiples of sqrt(N)
    for mult in [1, 3, 10, 30, 100]:
        i = int(np.argmin(np.abs(m / math.sqrt(N) - mult)))
        if N / m[i] >= 20:
            print(f"    m/sqrtN~{m[i] / math.sqrt(N):6.1f} (K={N / m[i]:9.0f}): primes {vp[i]:.3f}  "
                  f"z1000 {curve(r, 'granville_z1000')[1][i]:.3f}  z100 {curve(r, 'granville_z100')[1][i]:.3f}  "
                  f"(±{math.sqrt(2 * m[i] / N) * vp[i]:.3f})")
for ax, title in zip(axes, ["Granville z = 1000", "Granville z = 100"]):
    ax.axvline(1, color=plots.AXIS, lw=1)
    ax.set_xscale("log")
    ax.set_xlim(1e-3, None)
    ax.set_ylim(0, 1.1)
    ax.set_xlabel("Arc size m / √N")
    ax.set_title(f"Primes (solid) vs. {title} (dashed)", fontsize=10)
    ax.legend(loc="lower left", fontsize=8)
axes[0].set_ylabel("Variance ÷ mean of the arc count")
fig.suptitle("Gaussian-prime angles: rigidity curves at three scales, arc size in units of √N",
             x=0.01, ha="left", fontsize=12, fontweight="semibold", color=plots.INK)
fig.savefig(os.path.join(OUT, "10_gaussian_scaling.png"), dpi=200, bbox_inches="tight")
json.dump(rows, open(os.path.join(OUT, "gaussian_scaling.json"), "w"), indent=1)
