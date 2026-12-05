"""Figure: real quadratic fields, null-subtracted rigidity vs ln Q_real, with the imaginary-field law overlaid (slope ~1 per ln Q)."""
import json, math, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import plots

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
a = json.load(open(os.path.join(OUT, "rq", "rq_analysis_1e10.json")))
rows = a["rows"]
fields = a["fields"]
fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), constrained_layout=True)
for ax, K0 in zip(axes, (30, 300, 3000)):
    x, y, e, lr = [], [], [], []
    for d, DK, R, Q in fields:
        p = {r["ring"]: r for r in rows if r["d"] == d and r["set"] == "primes"}
        m = {r["ring"]: r for r in rows if r["d"] == d and r["set"] == "z2154"}
        df = np.array([(p[k]["icpt"] + p[k]["slope"] * math.log(K0)) - (m[k]["icpt"] + m[k]["slope"] * math.log(K0)) for k in p if k in m])
        x.append(math.log(Q)); y.append(df.mean()); e.append(df.std(ddof=1) / math.sqrt(len(df))); lr.append(R)
    sc = ax.scatter(x, y, c=lr, cmap="viridis", s=36, edgecolor=plots.INK, lw=0.4, zorder=3)
    ax.errorbar(x, y, yerr=e, fmt="none", ecolor=plots.AXIS, lw=0.8, zorder=2)
    ax.axhline(0, color=plots.AXIS, lw=1)
    s = a["summary"][str(K0)]
    xx = np.linspace(min(x), max(x), 10)
    ax.plot(xx, s["a"] + s["s"] * xx, color=plots.S2, lw=1.6, label=f"slope {s['s']:+.2f} per unit ln Q")
    ax.set_xlabel("ln Q,  Q = D_K (pi / 2R)^2"); ax.set_title(f"K = {K0} arcs", fontsize=10); ax.legend(fontsize=8)
axes[0].set_ylabel("y(primes) - y(matched sieve model)")
fig.colorbar(sc, ax=axes, shrink=0.8).set_label("regulator R = ln(eps)")
fig.suptitle("Real quadratic fields (20, class number 1, X = 1e10): prime rigidity rises with the conductor D_K/R^2, as in imaginary fields", x=0.01, ha="left", fontsize=11.5, fontweight="semibold", color=plots.INK)
fig.savefig(os.path.join(OUT, "21_real_quadratic_conductor.png"), dpi=200, bbox_inches="tight")
print("ok")
