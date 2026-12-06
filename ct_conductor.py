"""Rank-2 torus: how does the null-subtracted gap dy(K) depend on the field (D, R)?  Regress dy(K0) on [1, ln D] and on [1, ln D, ln R]."""
import glob, json, math, os, sys
import numpy as np
ROOT = os.path.dirname(os.path.abspath(__file__))
E = sys.argv[1] if len(sys.argv) > 1 else "1e10"
recs = []
for sub in os.environ.get("CTDIR", "ct10").split(","):
    recs += [json.load(open(f)) for f in sorted(glob.glob(os.path.join(ROOT, "out", sub, f"delta_*_{E}.json")))]
_by = {}
for r in recs:
    _by[r["field"]] = r          # a field present in several dirs (float in ctg, exact in ctgx): the later dir in CTDIR wins
recs = sorted(_by.values(), key=lambda r: r["disc"])
print("fields:", [(int(r["field"]), r["disc"], round(r["regulator"], 3)) for r in recs])
for K0 in (20, 30, 50, 80):
    y, e, X = [], [], []
    for r in recs:
        rows = r["rows"]
        k = min(rows, key=lambda t: abs(t[0] - K0))
        y.append(k[1]); e.append(max(k[2], 0.1)); X.append((math.log(r["disc"]), math.log(r["regulator"])))
    y = np.array(y); e = np.array(e); X = np.array(X); w = 1 / e**2
    out = f"K~{K0:3d}: dy = " + ", ".join(f"{a:+.2f}" for a in y) + " | "
    for name, A in (("ln D", np.vstack([np.ones(len(y)), X[:, 0]]).T), ("ln D, ln R", np.vstack([np.ones(len(y)), X[:, 0], X[:, 1]]).T)):
        cov = np.linalg.inv(A.T @ (w[:, None] * A)); c = cov @ A.T @ (w * y)
        chi = float((((y - A @ c) / e) ** 2).sum())
        out += f"{name}: " + " ".join(f"{c[i]:+.2f}+-{math.sqrt(cov[i, i]):.2f}" for i in range(1, len(c))) + f" (chi2 {chi:.1f}/{len(y) - len(c)}) | "
    print(out)
    # one-parameter law dy = a + s ln(D/R^2)  (the prediction if gap depends on the conductor-like invariant D/R^2)
    A = np.vstack([np.ones(len(y)), X[:, 0] - 2 * X[:, 1]]).T
    cov = np.linalg.inv(A.T @ (w[:, None] * A)); c = cov @ A.T @ (w * y)
    chi = float((((y - A @ c) / e) ** 2).sum())
    print(f"        ln(D/R^2) law: s={c[1]:+.2f}+-{math.sqrt(cov[1, 1]):.2f}, a={c[0]:+.2f}, chi2 {chi:.1f}/{len(y) - 2}")
