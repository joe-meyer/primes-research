"""Real quadratic fields: prime-ideal hyperbolic-angle rigidity vs the sieve null (same machinery as slope2.py / delta_fit.py).

For each field Q(sqrt d), class number 1 with generators in the fundamental domain 1 <= |x/y| < eps^2, angle phi = pi*u/ln(eps)
on the circle. Fit y = (Var/mean) ln X_r against ln K (K = number of equal arcs), take the primes-minus-Granville(z=2154) difference
at K0 = 30, 300, 3000, and regress on ln Q_real, Q_real = D_K (pi / (2 R))^2   (R = ln eps, D_K the field discriminant).
Imaginary-quadratic analogue: Q = |D| (w/2)^2, and the null-subtracted law was  dy ~ s * ln Q  (see delta_fit.py).
"""

import json
import math
import os
import sys

import numpy as np

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "rq")
E = sys.argv[1] if len(sys.argv) > 1 else "1e10"
MODEL = sys.argv[2] if len(sys.argv) > 2 else "z2154"
KLO = 30.0
KHI_FRAC = 0.1


def wls(x, y, e):
    w = 1.0 / e**2
    A = np.vstack([x, np.ones_like(x)]).T
    cov = np.linalg.inv(A.T @ (w[:, None] * A))
    coef = cov @ A.T @ (w * y)
    return float(coef[0]), float(coef[1])


rows = []
fields = []
for fn in sorted(os.listdir(OUT)):
    if not (fn.startswith("hist_RQ") and fn.endswith(f"_{E}.json")):
        continue
    meta = json.load(open(os.path.join(OUT, fn)))
    av = json.load(open(os.path.join(OUT, fn.replace(".json", ".arcvar.json"))))
    d = meta["D"]
    DK = meta["disc"]
    R = meta["regulator"]
    Q = DK * (math.pi / (2 * R)) ** 2
    fields.append((d, DK, R, Q))
    X = meta["X"]
    bins = meta["bins"]
    slots = {(s["slot"], s["set"]): s for s in av["slots"]}
    for r in range(meta["rings"]):
        lnX = math.log(X / 2**r) - 0.307
        for si, name in enumerate(["primes"] + [f"z{zz}" for zz in meta["z"]]):
            s = slots[(r, si)]
            N = s["N"]
            K = bins / np.array(s["L"], float)
            y = np.array(s["var"]) / np.array(s["mean"]) * lnX
            err = np.sqrt(2.0 / K) * y
            sel = (K >= KLO) & (K <= KHI_FRAC * 3.3 * math.sqrt(N))
            if sel.sum() < 4:
                continue
            sl, ic = wls(np.log(K[sel]), y[sel], err[sel])
            rows.append({"d": d, "ring": r, "set": name, "slope": sl, "icpt": ic})

print(f"{len(fields)} real quadratic fields at X={E}")
print("slope of y vs ln K (ring mean): primes / null")
for d, DK, R, Q in sorted(fields):
    out = []
    for s in ("primes", MODEL):
        v = np.array([r["slope"] for r in rows if r["d"] == d and r["set"] == s])
        out.append(f"{v.mean():6.3f}+-{v.std(ddof=1) / math.sqrt(len(v)):5.3f}")
    print(f"  d={d:3d} D_K={DK:4d} R={R:6.3f} ln Q={math.log(Q):6.3f}   " + "   ".join(out))

summary = {}
for K0 in (30, 300, 3000):
    lq, y, e = [], [], []
    for d, DK, R, Q in sorted(fields):
        p = {r["ring"]: r for r in rows if r["d"] == d and r["set"] == "primes"}
        m = {r["ring"]: r for r in rows if r["d"] == d and r["set"] == MODEL}
        diffs = np.array([(p[k]["icpt"] + p[k]["slope"] * math.log(K0)) - (m[k]["icpt"] + m[k]["slope"] * math.log(K0)) for k in p if k in m])
        if len(diffs) < 2:
            continue
        lq.append((math.log(DK), math.log(R), math.log(Q)))
        y.append(diffs.mean())
        e.append(math.hypot(diffs.std(ddof=1) / math.sqrt(len(diffs)), 0.15))
    lq = np.array(lq)
    y = np.array(y)
    e = np.array(e)
    wt = 1 / e**2
    # one-parameter: dy = a + s ln Q
    A = np.vstack([np.ones(len(y)), lq[:, 2]]).T
    cov = np.linalg.inv(A.T @ (wt[:, None] * A))
    c1 = cov @ A.T @ (wt * y)
    chi1 = float((((y - A @ c1) / e) ** 2).sum())
    # two-parameter: dy = a + s1 ln D_K + s2 ln R
    B = np.vstack([np.ones(len(y)), lq[:, 0], lq[:, 1]]).T
    cov2 = np.linalg.inv(B.T @ (wt[:, None] * B))
    c2 = cov2 @ B.T @ (wt * y)
    chi2 = float((((y - B @ c2) / e) ** 2).sum())
    print(f"\nK0={K0}: mean dy {y.mean():+.2f};  dy = a + s lnQ: s={c1[1]:+.2f}+-{math.sqrt(cov[1, 1]):.2f}, a={c1[0]:+.2f}, chi2 {chi1:.1f}/{len(y) - 2}")
    print(f"        dy = a + s1 ln D_K + s2 ln R: s1={c2[1]:+.2f}+-{math.sqrt(cov2[1, 1]):.2f}  s2={c2[2]:+.2f}+-{math.sqrt(cov2[2, 2]):.2f}, chi2 {chi2:.1f}/{len(y) - 3}")
    summary[K0] = {"s": c1[1], "a": c1[0], "chi2": chi1, "n": len(y)}
json.dump({"fields": fields, "rows": rows, "summary": summary}, open(os.path.join(OUT, f"rq_analysis_{E}.json"), "w"), indent=1)
