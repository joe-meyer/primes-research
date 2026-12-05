"""Delta y(K) = y_primes - y_model on the torus, averaged over rings; slope of Delta y vs ln K."""
import json, math, os, sys
import numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ct_analyze.py"), encoding="utf-8").read().split("print(f\"field")[0])
mi = names.index(MODEL)
Ks = sorted({round(k, 4) for k, _, _ in res[(0, 0)]})
print(f"field {field} X={E}  Delta y = y(primes) - y({MODEL}), mean over {rings} rings +- SE")
rowsout = []
for k in Ks:
    d = []
    for r in range(rings):
        a = {round(kk, 4): yy for kk, yy, _ in res[(r, 0)]}
        b = {round(kk, 4): yy for kk, yy, _ in res[(r, mi)]}
        if k in a and k in b:
            d.append(a[k] - b[k])
    if len(d) >= 3 and 4 <= k <= 600:
        rowsout.append((k, np.mean(d), np.std(d, ddof=1) / math.sqrt(len(d))))
json.dump({"field": field, "E": E, "disc": meta.get("disc"), "regulator": meta["regulator"], "rows": rowsout}, open(os.path.join(OUT, f"delta_{field}_{E}.json"), "w"))
for k, m, e in rowsout[::3]:
    print(f"  K={k:7.1f}  dy={m:6.2f} +- {e:4.2f}")
for lo, hi in ((8, 40), (30, 150), (30, 400)):
    sel = [(math.log(k), m, e) for k, m, e in rowsout if lo <= k <= hi]
    if len(sel) < 4: continue
    x = np.array([s[0] for s in sel]); y = np.array([s[1] for s in sel]); w = 1 / np.maximum(np.array([s[2] for s in sel]), 0.05) ** 2
    A = np.vstack([x, np.ones_like(x)]).T
    cov = np.linalg.inv(A.T @ (w[:, None] * A)); c = cov @ A.T @ (w * y)
    print(f" slope of dy in [{lo},{hi}] = {c[0]:+.3f} +- {math.sqrt(cov[0, 0]):.3f}   dy(K=30) = {c[0] * math.log(30) + c[1]:+.2f}")
