"""Cubic-field torus: number variance of prime-norm points in L x L boxes (all M^2 positions, periodic), vs the sieve null.

Input: out/ct/hist_CT<field>_<X>.bin/.json from cubictorus.rs. y = (Var/mean) * ln X_r (the same normalization as the 1D arcs);
K = M / L boxes per side. For the circle, y = 2 ln K - c for primes while the sieve null flattens. Here we measure the slope
of y vs ln K on the 2-torus (K^2 boxes) for primes and for the matched models, ring by ring, and the null-subtracted gap.
"""

import json
import math
import os
import sys

import numpy as np

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", os.environ.get("CTDIR", "ct"))
field = sys.argv[1] if len(sys.argv) > 1 else "7"
E = sys.argv[2] if len(sys.argv) > 2 else "1e9"
MODEL = sys.argv[3] if len(sys.argv) > 3 else "z2154"
stem = os.path.join(OUT, f"hist_CT{field}_{E}")
meta = json.load(open(stem + ".json"))
M = meta["m"]
rings = meta["rings"]
zs = meta["z"]
sets = 1 + len(zs)
names = ["primes"] + [f"z{z}" for z in zs]
raw = np.fromfile(stem + ".bin", dtype="<u4").reshape(rings + 1, sets, M, M)
X = meta["X"]


def box_stats(H, L):
    P = np.pad(H.astype(np.float64), ((0, L), (0, L)), mode="wrap")
    C = np.zeros((M + L + 1, M + L + 1))
    C[1:, 1:] = P.cumsum(0).cumsum(1)
    S = C[L : M + L, L : M + L] - C[0:M, L : M + L] - C[L : M + L, 0:M] + C[0:M, 0:M]
    return S.mean(), S.var()


Ls = sorted({max(1, int(round(M / k))) for k in np.geomspace(2, M / 2, 40)})
Ls = [L for L in Ls if 1 <= L < M // 2]
res = {}  # (ring, set) -> list of (K, y)
for r in range(rings):
    lnX = math.log(X / 2**r) - 0.307
    for s in range(sets):
        H = raw[r, s]
        N = H.sum()
        rows = []
        for L in Ls:
            mean, var = box_stats(H, L)
            if mean < 20 or (M // L) < 4:
                continue
            rows.append((M / L, var / mean * lnX, mean))
        res[(r, s)] = rows


def fit(rows, klo, khi):
    sel = [(math.log(k), y) for k, y, _ in rows if klo <= k <= khi]
    if len(sel) < 4:
        return float("nan"), float("nan")
    x = np.array([a for a, _ in sel])
    y = np.array([b for _, b in sel])
    A = np.vstack([x, np.ones_like(x)]).T
    c = np.linalg.lstsq(A, y, rcond=None)[0]
    return c[0], c[1]


print(f"field {field}, X={E}, M={M}, regulator {meta['regulator']:.4f}; y = (Var/mean) ln X_r in L x L boxes; ring 0 table:")
print("     K   boxes  mean/box   " + "  ".join(f"{n:>8}" for n in names))
base = res[(0, 0)]
for i, (k, y0, mean) in enumerate(base):
    if i % 3:
        continue
    vals = []
    for s in range(sets):
        d = {round(kk, 6): yy for kk, yy, _ in res[(0, s)]}
        vals.append(d.get(round(k, 6), float("nan")))
    print(f"{k:7.1f} {k * k:8.0f} {mean:8.1f}   " + "  ".join(f"{v:8.2f}" for v in vals))

print("\nslope of y vs ln K (K in [8, K_max]), mean over rings +- SE; and intercept at K = 30 (y(30)):")
for lo, hi in ((8, 40), (30, 150), (30, 400)):
    print(f" K in [{lo}, {hi}]")
    for s, n in enumerate(names):
        sl = []
        y30 = []
        for r in range(rings):
            a, b = fit(res[(r, s)], lo, hi)
            if not math.isnan(a):
                sl.append(a)
                y30.append(a * math.log(30) + b)
        if len(sl) > 1:
            print(f"   {n:>7}: slope {np.mean(sl):.3f} +- {np.std(sl, ddof=1) / math.sqrt(len(sl)):.3f}    y(K=30) {np.mean(y30):.2f} +- {np.std(y30, ddof=1) / math.sqrt(len(y30)):.2f}")
