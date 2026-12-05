"""Does the intercept kappa follow the analytic conductor?  y = (Var/mean) ln X_r = 2 ln K - kappa.

Hecke/RMT heuristic: the variance is governed by ln of the analytic conductor Q_k = |D| (w k / 2)^2 summed over
frequencies k <= K, which gives y = ln(Q K^2) - c  (kappa = c - ln Q, with Q = |D| (w/2)^2).
Tests (weighted least squares over the fields; each field's kappa is the mean over the 6 rings, SE from ring scatter):
   H0: kappa constant
   H1: kappa = c - a ln Q                       (a free; theory a = 1)
   H2: kappa = c - 1 * ln Q                     (a = 1 fixed)
   H3: kappa = c - a ln|D| - b ln w             (units and discriminant separately)
Also the chart: y - ln Q against ln K for all nine fields (collapse), primes vs the matched sieve model.
"""

import json
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

import plots

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
G = os.path.join(OUT, "gpu")
E = sys.argv[1] if len(sys.argv) > 1 else "1e11"
FIELDS = [(-4, 4), (-3, 6), (-7, 2), (-8, 2), (-11, 2), (-19, 2), (-43, 2), (-67, 2), (-163, 2)]
rows = json.load(open(os.path.join(G, f"slope2_{E}.json")))


def wls(A, y, e):
    w = 1 / e**2
    cov = np.linalg.inv(A.T @ (w[:, None] * A))
    coef = cov @ A.T @ (w * y)
    chi2 = float((((y - A @ coef) / e) ** 2).sum())
    return coef, np.sqrt(np.diag(cov)), chi2


fields, lnq, lnd, lnw, kap, kap_e = [], [], [], [], [], []
for d, w in FIELDS:
    ks = np.array([r["kappa2"] for r in rows if r["D"] == d and r["set"] == "primes"])
    if len(ks) < 3:
        continue
    fields.append(d)
    lnq.append(math.log(abs(d) * (w / 2) ** 2))
    lnd.append(math.log(abs(d)))
    lnw.append(math.log(w))
    kap.append(ks.mean())
    kap_e.append(ks.std(ddof=1) / math.sqrt(len(ks)))
lnq, lnd, lnw, kap, kap_e = map(np.array, (lnq, lnd, lnw, kap, kap_e))
n = len(fields)
print(f"X={E}: {n} fields {fields}\nkappa per field (mean over rings +- SE):")
for d, k, e, q in zip(fields, kap, kap_e, lnq):
    print(f"  D={d:5d}  lnQ={q:5.2f}  kappa={k:6.3f} +- {e:5.3f}   kappa+lnQ={k + q:6.3f}")

res = {}
c0, c0e, chi0 = wls(np.ones((n, 1)), kap, kap_e)
print(f"\nH0 constant            : kappa = {c0[0]:.3f}                   chi2 = {chi0:6.1f} / {n - 1}  p = {stats.chi2.sf(chi0, n - 1):.2g}")
coef, se, chi1 = wls(np.vstack([np.ones(n), lnq]).T, kap, kap_e)
print(f"H1 c - a lnQ (free a)  : c = {coef[0]:.3f} +- {se[0]:.3f}, a = {-coef[1]:.3f} +- {se[1]:.3f}   chi2 = {chi1:6.1f} / {n - 2}  p = {stats.chi2.sf(chi1, n - 2):.2g}")
res["H1"] = {"c": coef[0], "c_e": se[0], "a": -coef[1], "a_e": se[1], "chi2": chi1, "dof": n - 2}
y2 = kap + lnq
c2, c2e, chi2_ = wls(np.ones((n, 1)), y2, kap_e)
print(f"H2 c - lnQ  (a = 1)    : c = {c2[0]:.3f} +- {c2e[0]:.3f}                 chi2 = {chi2_:6.1f} / {n - 1}  p = {stats.chi2.sf(chi2_, n - 1):.2g}")
res["H2"] = {"c": c2[0], "c_e": c2e[0], "chi2": chi2_, "dof": n - 1}
coef3, se3, chi3 = wls(np.vstack([np.ones(n), lnd, lnw]).T, kap, kap_e)
print(f"H3 c - a ln|D| - b ln w: c = {coef3[0]:.3f}, a = {-coef3[1]:.3f} +- {se3[1]:.3f}, b = {-coef3[2]:.3f} +- {se3[2]:.3f}   chi2 = {chi3:6.1f} / {n - 3}  p = {stats.chi2.sf(chi3, n - 3):.2g}")
res["H3"] = {"c": coef3[0], "a": -coef3[1], "a_e": se3[1], "b": -coef3[2], "b_e": se3[2], "chi2": chi3, "dof": n - 3}
print("\nTheory guess for H3 at Q = |D| (w/2)^2: a = 1, b = 2.")
c_eq = float((kap + lnq).mean())
c_sd = float((kap + lnq).std(ddof=1))
c_se = c_sd / math.sqrt(n)
print(f"Equal-weight mean of kappa + ln Q = {c_eq:.3f} +- {c_se:.3f} (SE), field-to-field sd {c_sd:.3f}; "
      f"range {(kap + lnq).min():.2f}..{(kap + lnq).max():.2f}")
res["c_equal_weight"] = {"c": c_eq, "se": c_se, "sd": c_sd}
# robustness: the same fit with an inflated error floor (ring scatter from 6 rings can be underestimated)
for floor in (0.1, 0.2):
    ee = np.hypot(kap_e, floor)
    cf, sf, chf = wls(np.vstack([np.ones(n), lnq]).T, kap, ee)
    print(f"  with error floor {floor}: a = {-cf[1]:.3f} +- {sf[1]:.3f}, c = {cf[0]:.3f}, chi2 {chf:.1f}/{n - 2}")
json.dump({"fields": fields, "lnq": lnq.tolist(), "kappa": kap.tolist(), "kappa_e": kap_e.tolist(), "fits": res},
          open(os.path.join(G, f"kappa_model_{E}.json"), "w"), indent=1, default=float)

# ---- chart
def ycurves(setname):
    out = {}
    for d, w in FIELDS:
        try:
            meta = json.load(open(os.path.join(G, f"hist_D{abs(d)}_{E}.json")))
            av = json.load(open(os.path.join(G, f"hist_D{abs(d)}_{E}.arcvar.json")))
        except FileNotFoundError:
            continue
        bins, X = meta["bins"], meta["X"]
        si = 0 if setname == "primes" else 1 + meta["z"].index(int(setname[1:]))
        slots = {(s["slot"], s["set"]): s for s in av["slots"]}
        ys = []
        for r in range(meta["rings"]):
            s = slots[(r, si)]
            K = bins / np.array(s["L"], float)
            y = np.array(s["var"]) / np.array(s["mean"]) * (math.log(X / 2**r) - 0.307)
            ys.append(y)
        out[d] = (K, np.mean(ys, 0), w)
    return out


fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2), constrained_layout=True, sharey=True)
cmap = plt.get_cmap("viridis")
cmin, cmax = lnq.min(), lnq.max()
for ax, setname, ttl in [(axes[0], "primes", "Primes"), (axes[1], f"z{int(round(1e11 ** (1 / 3)))}" if False else "z4642", "Matched sieve model (z = 4642, u = 3)")]:
    cur = ycurves(setname)
    for d, (K, y, w) in cur.items():
        q = math.log(abs(d) * (w / 2) ** 2)
        sel = (K >= 30) & (K <= 3e5)
        ax.plot(K[sel], (y - q)[sel], color=cmap((q - cmin) / (cmax - cmin)), lw=1.4, label=f"D={d}")
    kk = np.logspace(math.log10(30), math.log10(3e5), 50)
    if setname == "primes":
        ax.plot(kk, 2 * np.log(kk) - c_eq, color=plots.INK2, ls="--", lw=1.4,
                label=f"2 ln K − c, c = {c_eq:.2f}")
    ax.set_xscale("log")
    ax.set_xlabel("Number of arcs K")
    ax.set_title(ttl, fontsize=10)
    ax.legend(fontsize=7.5, ncol=2, loc="upper left")
axes[0].set_ylabel("(Var/mean) · ln X_r  −  ln Q   (ring average)")
fig.suptitle(f"Subtracting ln Q (Q = |D|(w/2)²) collapses nine fields' prime rigidity onto one 2 ln K line, X = {E.replace('e', '·10^')}",
             x=0.01, ha="left", fontsize=12, fontweight="semibold", color=plots.INK)
fig.savefig(os.path.join(OUT, "15_kappa_collapse.png"), dpi=200, bbox_inches="tight")

fig, ax = plt.subplots(figsize=(7.5, 5), constrained_layout=True)
ax.errorbar(lnq, kap, yerr=kap_e * 2, fmt="o", color=plots.S1, capsize=3, label="κ per field (±2 SE over rings)")
for d, q, k in zip(fields, lnq, kap):
    ax.annotate(str(d), (q, k), textcoords="offset points", xytext=(6, 4), fontsize=8, color=plots.INK2)
xx = np.linspace(lnq.min() - 0.2, lnq.max() + 0.2, 20)
ax.plot(xx, c_eq - xx, color=plots.INK2, ls="--", label=f"c − ln Q, c = {c_eq:.2f} (slope −1)")
ax.plot(xx, res["H1"]["c"] - res["H1"]["a"] * xx, color=plots.S2, label=f"free fit, slope −{res['H1']['a']:.2f} ± {res['H1']['a_e']:.2f}")
ax.set_xlabel("ln Q,  Q = |D| (w/2)²")
ax.set_ylabel("κ  (y = 2 ln K − κ)")
ax.set_title("The intercept follows the conductor", fontsize=10)
ax.legend(fontsize=8)
fig.savefig(os.path.join(OUT, "16_kappa_vs_lnQ.png"), dpi=200, bbox_inches="tight")
