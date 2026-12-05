"""Arithmetic-specific part: delta(K0) = y_primes(K0) - y_model(K0), fitted per field from the ring-averaged free fits, regressed on
[1, ln|D|, ln w, ln h]. The model is the Granville model at z = 4642 (u = 3). Errors: ring SE of the difference (paired by ring) + 0.15 floor."""
import json, math, os
import numpy as np
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "gpu")
rows = json.load(open(os.path.join(OUT, "slope2_1e11_all.json")))
recs = {r["D"]: r for r in json.load(open(os.path.join(OUT, "cnh_model_1e11.json")))}
W = {-4: 4, -3: 6}
for mset in ("z4642", "z1000"):
    for K0 in (30, 300, 3000):
        D, y, e = [], [], []
        for d in sorted({r["D"] for r in rows}):
            p = {r["ring"]: r for r in rows if r["D"] == d and r["set"] == "primes"}
            m = {r["ring"]: r for r in rows if r["D"] == d and r["set"] == mset}
            if not p or not m: continue
            diffs = np.array([(p[k]["icpt"] + p[k]["slope"] * math.log(K0)) - (m[k]["icpt"] + m[k]["slope"] * math.log(K0)) for k in p if k in m])
            D.append(d); y.append(diffs.mean()); e.append(diffs.std(ddof=1) / math.sqrt(len(diffs)))
        D = np.array(D, float); y = np.array(y); e = np.hypot(e, 0.15)
        h = np.array([recs[int(d)]["h"] for d in D], float); w = np.array([W.get(int(d), 2) for d in D], float)
        A = np.vstack([np.ones_like(y), np.log(abs(D)), np.log(w), np.log(h)]).T
        wt = 1 / e**2
        cov = np.linalg.inv(A.T @ (wt[:, None] * A)); coef = cov @ A.T @ (wt * y)
        chi = float((((y - A @ coef) / e) ** 2).sum())
        print(f"delta(K={K0:4d}) primes - {mset}: mean {y.mean():+.2f}; ln|D| {coef[1]:+.2f}+-{math.sqrt(cov[1,1]):.2f}  ln w {coef[2]:+.2f}+-{math.sqrt(cov[2,2]):.2f}  ln h {coef[3]:+.2f}+-{math.sqrt(cov[3,3]):.2f}   chi2 {chi:.1f}/{len(y)-4}")
