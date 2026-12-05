"""Does the 2 ln K + ln Q law hold for class number > 1?

y = (Var/mean) ln X_r = 2 ln K - kappa; class number 1 gave kappa + ln Q = c = 6.27 +- 0.05 (field sd 0.14), Q = |D| (w/2)^2.
Here: the same constant for D = -15, -20, -23, -24, -31, -35, -39, -40, -47 (class numbers h = 2, 2, 3, 2, 3, 2, 4, 2, 5), and
a fit of c_f against ln h. Prediction if each class character contributes the same constant: no h dependence.
Run slope2.py 1e11 cn1 and slope2.py 1e11 cnh first.
"""

import json
import math
import os
import sys

import numpy as np

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "gpu")
E = sys.argv[1] if len(sys.argv) > 1 else "1e11"
H = {-4: 1, -3: 1, -7: 1, -8: 1, -11: 1, -19: 1, -43: 1, -67: 1, -163: 1,
     -15: 2, -20: 2, -23: 3, -24: 2, -31: 3, -35: 2, -39: 4, -40: 2, -47: 5}
W = {-4: 4, -3: 6}


def per_field(path):
    rows = json.load(open(path))
    out = {}
    for d in sorted({r["D"] for r in rows}, key=lambda x: -x):
        ks = np.array([r["kappa2"] for r in rows if r["D"] == d and r["set"] == "primes"])
        sl = np.array([r["slope"] for r in rows if r["D"] == d and r["set"] == "primes"])
        w = W.get(d, 2)
        lnq = math.log(abs(d) * (w / 2) ** 2)
        out[d] = {"lnQ": lnq, "kappa": float(ks.mean()), "se": float(ks.std(ddof=1) / math.sqrt(len(ks))),
                  "slope": float(sl.mean()), "slope_se": float(sl.std(ddof=1) / math.sqrt(len(sl))), "h": H[d]}
        out[d]["c"] = out[d]["kappa"] + lnq
    return out


TAG = os.environ.get("KHI_ABS")
sfx = f"_abs{TAG}" if TAG else ""
a = per_field(os.path.join(OUT, f"slope2_{E}{sfx}.json"))
b = per_field(os.path.join(OUT, f"slope2_{E}_cnh{sfx}.json"))
print(f"[window: {'K in [30, ' + TAG + '] for every field' if TAG else '[30, 0.33 sqrt(N_ring)]'}]")
c1 = np.array([v["c"] for v in a.values()])
c0, csd = c1.mean(), c1.std(ddof=1)
print(f"class number 1 (9 fields): c = kappa + ln Q = {c0:.3f} +- {csd / math.sqrt(len(c1)):.3f} (SE), sd {csd:.3f}")
print("\nclass number > 1:")
print("   D    h    ln Q    kappa  +-SE    c=kappa+lnQ   (c - c0)/sd   slope in ln K")
for d, v in b.items():
    print(f"{d:5d} {v['h']:3d}  {v['lnQ']:6.3f}  {v['kappa']:6.3f} {v['se']:5.3f}   {v['c']:7.3f}   {(v['c'] - c0) / csd:+7.2f}   {v['slope']:.3f} +- {v['slope_se']:.3f}")
cb = np.array([v["c"] for v in b.values()])
hb = np.array([v["h"] for v in b.values()], float)
print(f"\nmean c over class number > 1: {cb.mean():.3f} +- {cb.std(ddof=1) / math.sqrt(len(cb)):.3f}  (class number 1: {c0:.3f})")
print(f"mean slope (primes): cn1 {np.mean([v['slope'] for v in a.values()]):.3f}; cn>1 {np.mean([v['slope'] for v in b.values()]):.3f}")
allf = {**a, **b}
x = np.array([math.log(v["h"]) for v in allf.values()])
y = np.array([v["c"] for v in allf.values()])
A = np.vstack([np.ones_like(x), x]).T
coef, *_ = np.linalg.lstsq(A, y, rcond=None)
res = y - A @ coef
s2 = (res**2).sum() / (len(y) - 2)
cov = s2 * np.linalg.inv(A.T @ A)
print(f"fit c = c0 + d ln h over all {len(y)} fields: c0 = {coef[0]:.3f}, d = {coef[1]:+.3f} +- {math.sqrt(cov[1, 1]):.3f}")
# residual-sd comparison
print(f"scatter of c: cn1 sd {csd:.3f}, cn>1 sd {cb.std(ddof=1):.3f}")
json.dump({"cn1": a, "cnh": b, "c0": c0, "csd": csd, "d_lnh": [float(coef[1]), float(math.sqrt(cov[1, 1]))]},
          open(os.path.join(OUT, f"kappa_cnh_{E}.json"), "w"), indent=1)
