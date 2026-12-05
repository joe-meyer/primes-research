"""Chart: information about the next prime gap versus sieve depth z, real primes vs the Granville model."""

import json
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import plots

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
tags = sys.argv[1:] or ["1e11"]
fig, ax = plt.subplots(figsize=(8.5, 5), constrained_layout=True)
cols = [plots.S1, plots.S2, plots.S3]
for tag, col in zip(tags, cols):
    d = json.load(open(os.path.join(OUT, f"gap_info2_{tag}.json")))
    z = np.array(d["Zs"], float)
    real = np.array([x[0] for x in d["real"]])
    err = np.array([x[1] for x in d["real"]])
    H = d["real"][0][2]
    ax.errorbar(z, real, yerr=2 * err, color=col, marker="o", ms=4, lw=1.6, capsize=2, label=f"Primes, window at {tag.replace('e', '·10^')}")
    zm = np.array([zz for zz, m in zip(d["Zs"], d["model"]) if m is not None], float)
    mm = np.array([m[0] for m in d["model"] if m is not None])
    ax.plot(zm, mm, color=col, ls="--", lw=1.2, label=f"Granville model ({tag.replace('e', '·10^')}, sieved to 10⁴)")
    ax.axvline(math.sqrt(d["X"]), color=col, lw=0.8, ls=":")
ax.axhline(H, color=plots.INK2, lw=1, label=f"H(next gap class) = {H:.2f} bits: the deterministic limit")
ax.set_xscale("log")
ax.set_xlabel("Sieve depth z (all primes ≤ z removed)")
ax.set_ylabel("Bits about the next gap given the survivor pattern")
ax.set_title("What sieving to depth z tells you about the next prime gap (dotted: z = √X)", fontsize=10)
ax.legend(fontsize=8, loc="upper left")
fig.savefig(os.path.join(OUT, "18_gap_info_vs_depth.png"), dpi=200, bbox_inches="tight")
print("ok")
