"""Figure: arithmetic-specific rigidity (primes minus matched sieve model) against the conductor, three arc counts K."""

import json
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import plots

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
G = os.path.join(OUT, "gpu")
rows = json.load(open(os.path.join(G, "slope2_1e11_all.json")))
recs = {r["D"]: r for r in json.load(open(os.path.join(G, "cnh_model_1e11.json")))}
W = {-4: 4, -3: 6}
fig, axes = plt.subplots(1, 3, figsize=(15, 4.8), constrained_layout=True, sharey=False)
cm = plt.get_cmap("viridis")
for ax, K0 in zip(axes, (30, 300, 3000)):
    D, y, e, h, lq = [], [], [], [], []
    for d in sorted({r["D"] for r in rows}):
        p = {r["ring"]: r for r in rows if r["D"] == d and r["set"] == "primes"}
        m = {r["ring"]: r for r in rows if r["D"] == d and r["set"] == "z4642"}
        if not p or not m:
            continue
        diffs = np.array([(p[k]["icpt"] + p[k]["slope"] * math.log(K0)) - (m[k]["icpt"] + m[k]["slope"] * math.log(K0)) for k in p if k in m])
        w = W.get(d, 2)
        D.append(d); y.append(diffs.mean()); e.append(diffs.std(ddof=1) / math.sqrt(len(diffs)))
        h.append(recs[d]["h"]); lq.append(math.log(abs(d) * (w / 2) ** 2))
    y, e, h, lq = map(np.array, (y, e, h, lq))
    sc = ax.scatter(lq, y, c=np.log(h), cmap=cm, s=36, edgecolor=plots.INK, lw=0.4, zorder=3)
    ax.errorbar(lq, y, yerr=e, fmt="none", ecolor=plots.AXIS, lw=0.8, zorder=2)
    wt = 1 / np.hypot(e, 0.15) ** 2
    A = np.vstack([np.ones_like(lq), lq]).T
    cov = np.linalg.inv(A.T @ (wt[:, None] * A)); coef = cov @ A.T @ (wt * y)
    xx = np.linspace(lq.min(), lq.max(), 10)
    ax.plot(xx, coef[0] + coef[1] * xx, color=plots.S2, lw=1.6, label=f"slope {coef[1]:.2f} ± {math.sqrt(cov[1, 1]):.2f} per unit ln Q")
    ax.axhline(0, color=plots.AXIS, lw=1)
    ax.set_xlabel("ln Q,  Q = |D| (w/2)²")
    ax.set_title(f"K = {K0} arcs", fontsize=10)
    ax.legend(fontsize=8, loc="lower right")
axes[0].set_ylabel("y(primes) − y(matched sieve model)")
cb = fig.colorbar(sc, ax=axes, shrink=0.8)
cb.set_label("ln (class number h)")
fig.suptitle("What is left after subtracting the sieve model: prime rigidity rises with the conductor, fades with K, and ignores the class number",
             x=0.01, ha="left", fontsize=11.5, fontweight="semibold", color=plots.INK)
fig.savefig(os.path.join(OUT, "20_null_subtracted_conductor.png"), dpi=200, bbox_inches="tight")
print("ok", len(lq), "fields")
