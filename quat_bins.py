"""Robust quaternion statistic: average S_set(l)/S_pois(l) over windows of degrees l, using only degrees whose symmetric harmonic space
is populated (S_pois >= SMIN). Errors by bootstrap over l. The per-l ratio is heavy-tailed (few modes per degree)."""
import json, math, sys
import numpy as np
d = json.load(open(sys.argv[1]))
SMIN = float(sys.argv[2]) if len(sys.argv) > 2 else 1.5
X = d["x"]; lnX = math.log(X)
sets = d["sets"]
l = np.array(sets["primes"]["l"], float)
S = {k: np.array(v["S"]) for k, v in sets.items()}
pois = S["poisson"]
use = pois >= SMIN
print(f"X={X}  degrees used (S_pois >= {SMIN}): {int(use.sum())} of {len(l)}; ln X = {lnX:.2f}")
names = [k for k in S if k != "poisson"]
rng = np.random.default_rng(3)
edges = [12, 24, 40, 64, 97]
print("window       n   " + "   ".join(f"{k:>16}" for k in names) + "      primes/last-model")
out = []
for lo, hi in zip(edges[:-1], edges[1:]):
    sel = use & (l >= lo) & (l < hi)
    if sel.sum() < 3: continue
    R = {k: S[k][sel] / pois[sel] for k in names}
    row = []
    for k in names:
        bs = [R[k][rng.integers(0, sel.sum(), sel.sum())].mean() for _ in range(2000)]
        row.append((R[k].mean(), np.std(bs)))
    # ratio of window means primes / last model, bootstrap jointly
    idx = np.arange(sel.sum())
    rat = []
    for _ in range(2000):
        b = rng.integers(0, sel.sum(), sel.sum())
        rat.append(R["primes"][b].mean() / R[names[-1]][b].mean())
    out.append((lo, hi, int(sel.sum()), row, float(np.mean(rat)), float(np.std(rat))))
    print(f"[{lo:2d},{hi:2d})  {int(sel.sum()):3d}   " + "   ".join(f"{m:8.3f}+-{e:6.3f}" for m, e in row) + f"      {np.mean(rat):.2f} +- {np.std(rat):.2f}")
