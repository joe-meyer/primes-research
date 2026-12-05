"""Number-variance chart for Gaussian-prime angles vs sieve models, with the independent-thinning floor.

Floor: a model that keeps each candidate independently with probability p_i has, for an arc
holding m points on average, Var >= sum p_i (1 - p_i) (law of total variance), so
Var/mean >= 1 - sum p_i^2 / sum p_i  (times 1 - m/N for centring by the realized total).
Per-radius-bin p = primes / candidates is recomputed here with the same scan as the experiment.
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
from experiments import odd_window_mask, simple_sieve
from gaussian_angles import NBINS, Z_VALUES, scan_counts

X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**9
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
r = json.load(open(os.path.join(OUT, f"gaussian_angles_1e{round(math.log10(X))}.json")))

# floors
nodd = (X + 1) // 2
base = simple_sieve(int(math.isqrt(X)) + 2)
odd_prime = odd_window_mask(1, nodd, base, full_sieve=True)
small = simple_sieve(max(Z_VALUES))
rough = np.stack([odd_window_mask(1, nodd, small[small <= z], full_sieve=False) for z in Z_VALUES])
tot, pri, cand = scan_counts(X, odd_prime, rough, NBINS)
floors = {}
for j, z in enumerate(Z_VALUES):
    p = np.minimum(np.where(cand[j] > 0, pri / np.maximum(cand[j], 1), 0), 1.0)
    w = cand[j] * p  # expected accepted per bin
    floors[z] = 1 - float((w * p).sum() / w.sum())
    print(f"z={z}: mean acceptance {pri.sum() / cand[j].sum():.4f}, floor 1 - E[p] = {floors[z]:.4f}")
p_cr = np.where(tot > 0, pri / np.maximum(tot, 1), 0)
w = tot * p_cr
floors["cramer"] = 1 - float((w * p_cr).sum() / w.sum())
print(f"cramer2d floor {floors['cramer']:.4f}")

N = r["sets"]["primes"]["N"]
series = [("primes", "Gaussian primes", plots.S1), (f"granville_z{Z_VALUES[-1]}", f"Granville sieve model, z={Z_VALUES[-1]:,}", plots.S2),
          (f"granville_z{Z_VALUES[0]}", f"Granville sieve model, z={Z_VALUES[0]}", plots.S3), ("cramer2d", "Random visible lattice points (2D Cramér)", plots.S4),
          ("poisson", "Poisson", plots.MUTED)]
fig, ax = plt.subplots(figsize=(9.5, 5.2))
for key, lab, col in series:
    sv = r["sets"][key]["Sigma2"]
    m = np.array([x["m"] for x in sv])
    v = np.array([x["var"] / x["mean"] for x in sv])
    K = N / m
    err = v * np.sqrt(2 / np.maximum(K, 1))
    keep = K >= 20
    ax.plot(m[keep], v[keep], color=col, lw=1.6, marker="o", ms=3, label=lab, zorder=3)
    if key in ("primes", f"granville_z{Z_VALUES[-1]}"):
        ax.fill_between(m[keep], (v - err)[keep], (v + err)[keep], color=col, alpha=0.12, lw=0)
for z, ls in [(Z_VALUES[-1], "--"), (Z_VALUES[0], ":")]:
    ax.axhline(floors[z], color=plots.S2 if z == Z_VALUES[-1] else plots.S3, lw=1.1, ls=ls,
               label=f"Floor for any independent-selection model, z={z:,}: {floors[z]:.2f}")
mm = np.logspace(0, math.log10(N / 20), 200)
rw = np.minimum(1, 2 * (1 - np.log(mm) / math.log(N)))
ax.plot(mm, rw, color=plots.INK2, lw=1, ls="-.", label="Rudnick–Waxman leading order min(1, 2 ln K / ln N)")
ax.axvline(math.sqrt(N), color=plots.AXIS, lw=1)
ax.text(math.sqrt(N) * 1.08, 0.08, "m = √N", color=plots.MUTED, fontsize=9)
ax.set_xscale("log")
ax.set_ylim(0, 1.15)
ax.set_xlabel("Arc size m (expected number of angles in the arc)")
ax.set_ylabel("Variance ÷ mean of the arc count")
ax.set_title(f"Beyond m ≈ 2√N, Gaussian-prime angles (norms ≤ $10^{{{round(math.log10(X))}}}$) are more rigid than the sieve models")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), fontsize=8, ncol=2)
fig.savefig(os.path.join(OUT, f"9_gaussian_number_variance_1e{round(math.log10(X))}.png"), dpi=200, bbox_inches="tight")

print("\n m        K     primes   gr1000   gr100   cramer  (±rel)")
for i, x in enumerate(r["sets"]["primes"]["Sigma2"]):
    if i % 3 or N / x["m"] < 20:
        continue
    vals = [r["sets"][k]["Sigma2"][i]["var"] / r["sets"][k]["Sigma2"][i]["mean"]
            for k in ["primes", f"granville_z{Z_VALUES[-1]}", f"granville_z{Z_VALUES[0]}", "cramer2d"]]
    print(f"{x['m']:9.0f} {N / x['m']:8.0f}  " + "  ".join(f"{v:.3f}" for v in vals) + f"  {math.sqrt(2 * x['m'] / N):.3f}")
json.dump(floors, open(os.path.join(OUT, f"gaussian_floors_1e{round(math.log10(X))}.json"), "w"))
