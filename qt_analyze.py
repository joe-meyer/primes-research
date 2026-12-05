"""Quartic-field 3-torus: number variance of prime-norm points in L x L x L boxes vs the sieve null (see ct_analyze.py)."""
import json, math, os, sys
import numpy as np

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", os.environ.get("QTDIR", "qt"))
E = sys.argv[1] if len(sys.argv) > 1 else "1e8"
MODEL = sys.argv[2] if len(sys.argv) > 2 else "z2154"
stem = os.path.join(OUT, f"hist_QT16_{E}")
meta = json.load(open(stem + ".json"))
M, rings, zs, X = meta["m"], meta["rings"], meta["z"], meta["X"]
sets = 1 + len(zs)
names = ["primes"] + [f"z{z}" for z in zs]
raw = np.fromfile(stem + ".bin", dtype="<u4").reshape(rings + 1, sets, M, M, M)


def box_stats(H, L):
    P = np.pad(H.astype(np.float64), ((0, L), (0, L), (0, L)), mode="wrap")
    C = np.zeros((M + L + 1,) * 3)
    C[1:, 1:, 1:] = P.cumsum(0).cumsum(1).cumsum(2)
    a, b = slice(L, M + L), slice(0, M)
    S = (C[a, a, a] - C[b, a, a] - C[a, b, a] - C[a, a, b] + C[b, b, a] + C[b, a, b] + C[a, b, b] - C[b, b, b])
    return S.mean(), S.var()


Ks = sorted({k for k in range(3, M // 2 + 1) if M % k == 0 or True})
Ls = sorted({max(1, int(round(M / k))) for k in np.geomspace(3, M / 2, 24)})
Ls = [L for L in Ls if 2 <= L <= M // 3]
res = {}
for r in range(rings):
    lnX = math.log(X / 2**r) - 0.307
    for s in range(sets):
        H = raw[r, s]
        rows = []
        for L in Ls:
            mean, var = box_stats(H, L)
            if mean < 20:
                continue
            rows.append((M / L, var / mean * lnX, mean))
        res[(r, s)] = rows
mi = names.index(MODEL)
print(f"Q(zeta16)+ X={E} M={M}: y = (Var/mean) ln X_r in L^3 boxes; K = boxes per side (K^3 boxes)")
print("    K   K^3   mean/box(ring0)  " + "  ".join(f"{n:>8}" for n in names) + "    dy(primes-%s)" % MODEL)
ks = sorted({round(k, 3) for k, _, _ in res[(0, 0)]})
for k in ks:
    vals, dys = [], []
    for s in range(sets):
        v = [dict((round(kk, 3), yy) for kk, yy, _ in res[(r, s)]).get(k, np.nan) for r in range(rings)]
        vals.append(np.nanmean(v))
        if s == mi:
            vp = [dict((round(kk, 3), yy) for kk, yy, _ in res[(r, 0)]).get(k, np.nan) for r in range(rings)]
            dd = np.array(vp) - np.array(v)
            dd = dd[~np.isnan(dd)]
            dys = (dd.mean(), dd.std(ddof=1) / math.sqrt(len(dd)) if len(dd) > 1 else float("nan"))
    mean0 = [m for kk, _, m in res[(0, 0)] if round(kk, 3) == k][0]
    print(f"{k:6.1f} {k**3:7.0f} {mean0:10.1f}   " + "  ".join(f"{v:8.2f}" for v in vals) + f"    {dys[0]:+.2f} +- {dys[1]:.2f}")
