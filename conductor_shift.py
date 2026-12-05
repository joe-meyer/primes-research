"""What sets the position of the prime-angle rigidity curve? Fit horizontal shifts across 9 fields.

Fields (class number 1): D = -3 (w=6), -4 (w=4), and w=2: -7, -8, -11, -19, -43, -67, -163.
For each field: Var/mean of arc counts vs ln m for the primes. Shift Delta_f = the ln-m offset that best
aligns the field's curve with the Z[i] curve on the falling part (0.35 < Var/mean < 0.82), by least
squares on a grid. Then regress Delta_f against ln|D|, ln w, and ln(|D| (w/2)^2).
Delta > 0 means the curve sits at larger arcs (less rigid at a given m).
"""

import json
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import plots

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
FIELDS = [(-4, 4, "gaussian_angles_1e9.json"), (-3, 6, "eisenstein_angles_1e9.json"),
          (-7, 2, "iq_D7_angles_1e9.json"), (-8, 2, "sqrt2_angles_1e9.json"), (-11, 2, "iq_D11_angles_1e9.json"),
          (-19, 2, "iq_D19_angles_1e9.json"), (-43, 2, "iq_D43_angles_1e9.json"),
          (-67, 2, "iq_D67_angles_1e9.json"), (-163, 2, "iq_D163_angles_1e9.json")]


SET = os.environ.get("SHIFT_SET", "primes")  # primes | granville_z1000 | granville_z100 | cramer2d


def curve(r):
    sv = r["sets"][SET]["Sigma2"]
    m = np.array([x["m"] for x in sv])
    v = np.array([x["var"] / x["mean"] for x in sv])
    N = r["sets"][SET]["N"]
    keep = N / m >= 20
    return np.log(m[keep]), v[keep], N


data = {}
for D, w, f in FIELDS:
    p = os.path.join(OUT, f)
    if os.path.exists(p):
        data[D] = (w, *curve(json.load(open(p))))
print(f"Set: {SET}")
ref_x, ref_v = data[-4][1], data[-4][2]
grid = np.arange(-2.0, 2.0, 0.0025)
rows = []
for D, (w, x, v, N) in data.items():
    sel = (v > 0.35) & (v < 0.82)
    best, bd = None, None
    for d in grid:
        # compare v_f(x) with v_ref(x - d); ref must cover x - d
        xr = x[sel] - d
        ok = (xr >= ref_x.min()) & (xr <= ref_x.max())
        if ok.sum() < 6:
            continue
        resid = v[sel][ok] - np.interp(xr[ok], ref_x, ref_v)
        s = float((resid**2).mean())
        if best is None or s < best:
            best, bd = s, d
    rows.append({"D": D, "w": w, "N": N, "shift_ln_m": bd, "rms": math.sqrt(best),
                 "lnD": math.log(abs(D)), "lnw": math.log(w), "lnQ": math.log(abs(D) * (w / 2) ** 2),
                 "v_at": {str(mm): float(np.interp(math.log(mm), x, v)) for mm in (3000, 10000, 30000, 100000)}})
rows.sort(key=lambda r: r["lnQ"])
print(" D     w    |D|(w/2)^2  shift ln m   rms    Var/mean at m=3e3   1e4    3e4    1e5")
for r in rows:
    print(f"{r['D']:5d} {r['w']:3d} {abs(r['D']) * (r['w'] / 2) ** 2:10.0f}   {r['shift_ln_m']:+.3f}   {r['rms']:.4f}   "
          + "  ".join(f"{r['v_at'][k]:.3f}" for k in ("3000", "10000", "30000", "100000")))

y = np.array([r["shift_ln_m"] for r in rows])
print("\nRegressions of shift on candidate variables (slope, intercept, R^2):")
fits = {}
for key, lab in [("lnQ", "ln(|D| (w/2)^2)  [conductor]"), ("lnD", "ln|D|"), ("lnw", "ln w")]:
    xx = np.array([r[key] for r in rows])
    if np.ptp(xx) == 0:
        continue
    A = np.vstack([xx, np.ones_like(xx)]).T
    coef, res, *_ = np.linalg.lstsq(A, y, rcond=None)
    pred = A @ coef
    r2 = 1 - ((y - pred) ** 2).sum() / ((y - y.mean()) ** 2).sum()
    fits[key] = (float(coef[0]), float(coef[1]), float(r2))
    print(f"  {lab:32s} slope {coef[0]:+.3f}  intercept {coef[1]:+.3f}  R^2 {r2:.3f}")
w2 = [r for r in rows if r["w"] == 2]
if len(w2) >= 3:
    xx = np.array([r["lnD"] for r in w2])
    yy = np.array([r["shift_ln_m"] for r in w2])
    c = np.polyfit(xx, yy, 1)
    r2 = 1 - ((yy - np.polyval(c, xx)) ** 2).sum() / ((yy - yy.mean()) ** 2).sum()
    print(f"  w=2 fields only, shift vs ln|D|: slope {c[0]:+.3f}, R^2 {r2:.3f} (conductor hypothesis predicts +0.5)")
    fits["w2_lnD"] = (float(c[0]), float(c[1]), float(r2))

# charts
fig, (a, b) = plt.subplots(1, 2, figsize=(13.5, 5), constrained_layout=True)
cmap = plt.get_cmap("viridis")
lq = np.array([r["lnQ"] for r in rows])
for r in rows:
    w, x, v, N = data[r["D"]]
    c = cmap((r["lnQ"] - lq.min()) / (np.ptp(lq) or 1))
    ls = "-" if w == 2 else "--"
    a.plot(np.exp(x), v, color=c, lw=1.6, ls=ls, label=f"D={r['D']} (w={w})")
a.set_xscale("log")
a.set_ylim(0, 1.0)
a.set_xlabel("Arc size m (expected angles per arc), N ≈ 5.08×10⁷ in every field")
a.set_ylabel("Variance ÷ mean of the arc count")
a.set_title("Prime-angle rigidity curves; colour = ln(|D|·(w/2)²)", fontsize=10)
a.legend(fontsize=7.5, ncol=2, loc="lower left")
for r in rows:
    mk = "o" if r["w"] == 2 else "s"
    b.scatter(r["lnQ"], r["shift_ln_m"], color=cmap((r["lnQ"] - lq.min()) / (np.ptp(lq) or 1)), marker=mk, s=60,
              edgecolor=plots.INK, lw=0.5, zorder=3)
    b.annotate(str(r["D"]), (r["lnQ"], r["shift_ln_m"]), textcoords="offset points", xytext=(5, 4), fontsize=8, color=plots.INK2)
xx = np.linspace(lq.min() - 0.2, lq.max() + 0.2, 10)
b.plot(xx, 0.5 * (xx - math.log(16)), color=plots.INK2, ls="--", lw=1, label="Conductor prediction: slope 1/2 through Z[i]")
if "lnQ" in fits:
    b.plot(xx, fits["lnQ"][0] * xx + fits["lnQ"][1], color=plots.S2, lw=1.2,
           label=f"Least-squares fit: slope {fits['lnQ'][0]:+.2f}, R² {fits['lnQ'][2]:.2f}")
b.axhline(0, color=plots.AXIS, lw=1)
b.set_xlabel("ln(|D| · (w/2)²)   (circles: w = 2, squares: w = 4, 6)")
b.set_ylabel("Shift of the curve, Δ ln m (vs Z[i])")
b.set_title("Does the field's conductor set where the curve sits?", fontsize=10)
b.legend(fontsize=8, loc="upper left")
fig.suptitle("Prime-ideal angles in nine class-number-1 imaginary quadratic fields, norms ≤ $10^9$",
             x=0.01, ha="left", fontsize=12, fontweight="semibold", color=plots.INK)
suffix = "" if SET == "primes" else f"_{SET}"
fig.savefig(os.path.join(OUT, f"14_conductor_shift{suffix}.png"), dpi=200, bbox_inches="tight")
json.dump({"set": SET, "rows": rows, "fits": fits}, open(os.path.join(OUT, f"conductor_shift{suffix}.json"), "w"), indent=1)
