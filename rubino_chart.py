"""Chart: k*Cov/L vs lag k — our pooled data vs Rubino's published L=29 table, raw and drift-corrected."""

import csv
import json
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import plots

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
GAMMA = 0.5772156649015329
RUBINO = GAMMA - GAMMA**2 / math.pi

# Rubino's published table (data/autocorr_L28p1_L29p0.csv in his Zenodo package) and V(L)
# from his data/variance_18windows.csv. Path to the extracted package is passed as argv[1].
pkg = sys.argv[1]
rows = list(csv.DictReader(open(os.path.join(pkg, "data", "autocorr_L28p1_L29p0.csv"))))
V = {28.1: 644.7418, 29.0: 690.6504}


def var_lnp(L):
    """Var(ln p) for primes in [e^(L-1/2), e^(L+1/2)]: density of ln p proportional to e^u/u."""
    u = np.linspace(L - 0.5, L + 0.5, 200001)
    w = np.exp(u - L) / u
    m = np.average(u, weights=w)
    return float(np.average((u - m) ** 2, weights=w))


pooled = json.load(open(os.path.join(OUT, "rubino_compare.json")))["pooled"]

fig, ax = plt.subplots(figsize=(9, 4.8))
for L, col, colour in [(29.0, "mCkL_29p0", plots.S2)]:
    k = np.array([int(r["k"]) for r in rows])
    mckl = np.array([float(r[col]) for r in rows])
    raw = -mckl * V[L] / L**2  # k * Cov / L
    bias = k * L * var_lnp(L) / V[L]  # in -C k L units
    corr = -(mckl + bias) * V[L] / L**2
    ax.plot(k, raw, color=colour, lw=1.2, ls="--", marker="o", ms=3,
            label=f"Rubino's table, L={L:g} (unit-width log window, global mean)")
    ax.plot(k, corr, color=colour, lw=1.6, marker="o", ms=3.5,
            label="Same table, mean-drift bias k·L·Var(ln p)/V removed")
kc = [math.sqrt(p["lo"] * p["hi"]) for p in pooled if p["hi"] <= 100]
ax.errorbar(kc, [p["mean"] for p in pooled if p["hi"] <= 100],
            yerr=[2 * p["se"] for p in pooled if p["hi"] <= 100],
            color=plots.S1, marker="s", ms=6, lw=0, elinewidth=1.4, capsize=3, zorder=5,
            label="This work: 1e9-wide windows at 1e9–1e13, pooled (±2 SE)")
ax.axhline(-0.5, color=plots.INK2, lw=1.2, ls="--", label="−1/2: large-k limit from Montgomery–Soundararajan")
ax.axhline(-RUBINO, color=plots.MUTED, lw=1.2, ls=":", label="−(γ − γ²/π) ≈ −0.471: Rubino's Theorem 5.1 limit")
ax.set_xscale("log")
ax.set_xlim(0.8, 32)
ax.set_ylim(-0.62, -0.38)
ax.set_xlabel("Lag k")
ax.set_ylabel("k · Cov(gₙ, gₙ₊ₖ) / L")
ax.set_title("Removing the window-drift bias brings Rubino's lags into line with −1/2")
ax.legend(loc="lower left", fontsize=8.5)
fig.savefig(os.path.join(OUT, "8_rubino_comparison.png"), dpi=200, bbox_inches="tight")
print("Var(ln p) in Rubino's L=29 window:", round(var_lnp(29.0), 5))
k = np.array([int(r["k"]) for r in rows])
mckl = np.array([float(r["mCkL_29p0"]) for r in rows])
corr = -(mckl + k * 29 * var_lnp(29.0) / V[29.0]) * V[29.0] / 29**2
print("Rubino L=29 corrected k*Cov/L, mean over k=4..30:", round(float(corr[3:].mean()), 4),
      " k=1:", round(float(corr[0]), 4))
