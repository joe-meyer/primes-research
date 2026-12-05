"""Control: does the class-number dependence also appear in the sieve models (same lattices, same reduced counts)?
For each field and set: y(K0) from the free fit y = icpt + slope ln K at K0 = 100 and 1000, minus ln Q, regressed on ln h
(together with ln|D| and ln w free, as for the primes)."""
import json, math, os, sys
from math import gcd
import numpy as np
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "gpu")
rows = json.load(open(os.path.join(OUT, "slope2_1e11_all.json")))
recs = {r["D"]: r for r in json.load(open(os.path.join(OUT, "cnh_model_1e11.json")))}
W = {-4: 4, -3: 6}
sets = ["primes", "z100", "z1000", "z4642"]
for K0 in (100, 1000):
    print(f"\ny(K0={K0}) - ln Q regressed on [1, ln|D|, ln w, ln h] (weights: ring SE + 0.15 floor); coefficients +- SE")
    for s in sets:
        D, y, e = [], [], []
        for d in sorted({r["D"] for r in rows}):
            rr = [r for r in rows if r["D"] == d and r["set"] == s]
            if not rr: continue
            vals = np.array([r["icpt"] + r["slope"] * math.log(K0) for r in rr])
            D.append(d); y.append(vals.mean()); e.append(vals.std(ddof=1) / math.sqrt(len(vals)))
        D = np.array(D, float); y = np.array(y); e = np.hypot(e, 0.15)
        h = np.array([recs[int(d)]["h"] for d in D], float); w = np.array([W.get(int(d), 2) for d in D], float)
        A = np.vstack([np.ones_like(y), np.log(abs(D)), np.log(w), np.log(h)]).T
        wt = 1 / e**2
        cov = np.linalg.inv(A.T @ (wt[:, None] * A)); coef = cov @ A.T @ (wt * y)
        chi = float((((y - A @ coef) / e) ** 2).sum())
        print(f"  {s:>7}: ln|D| {coef[1]:+.3f}+-{math.sqrt(cov[1,1]):.3f}  ln w {coef[2]:+.3f}+-{math.sqrt(cov[2,2]):.3f}  ln h {coef[3]:+.3f}+-{math.sqrt(cov[3,3]):.3f}   chi2 {chi:.1f}/{len(y)-4}")
