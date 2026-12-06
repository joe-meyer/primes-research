"""I13: predict dy(K) = y_primes - y_null(z=2154) from C13/C14/C16/C20 and compare with measured out/<sub>/delta_<field>_1e10.json.
Usage: python ct_hecke_dy.py   (env LMAX=1500, RINGS=6)"""
import glob, json, math, os, sys
import numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ct_hecke_summary.py")).read().split('print("dir field')[0])
L = int(os.environ.get("LMAX", 1500)); NR = int(os.environ.get("RINGS", 6)); Ks = [20.0, 30.0, 50.0]; X = 1e10; Z = 2154
uq = np.array([1.99, 2.12, 2.39, 2.95, 4.43]); qq = np.array([0.995, 0.897, 0.754, 0.604, 0.415])
m = np.arange(-L, L + 1); sk = {K: np.sinc(m / K) ** 2 for K in Ks}
fields = [("ct10", f) for f in "7 9 13 19 37 79 97".split()] + [("ctg", f) for f in "148 316 321 404 469 473 564 785".split()] + [("ctgx", "621"), ("ctgx", "733")]
res = []
for sub, field in fields:
    meta = json.load(open(os.path.join(ROOT, "out", sub, f"hist_CT{field}_1e10.json")))
    pj = lattice(field, meta); l1 = np.array(pj["l1"], float); l2 = np.array(pj["l2"], float); D = float(meta["disc"])
    Ainv = np.linalg.inv(np.array([l1, l2, [1.0, 1, 1]]))
    acc = {(K, r): 0.0 for K in Ks for r in range(NR)}
    for i0 in range(0, len(m), 150):
        mi = m[i0:i0 + 150]; m1, m2 = np.meshgrid(mi, m, indexing="ij")
        kap = np.einsum("ab,bn->an", Ainv[:, :2], np.stack([m1.ravel(), m2.ravel()]))
        lnC = (math.log(D) + (digamma(0.25 + 1j * np.pi * kap).real - math.log(math.pi)).sum(axis=0)).reshape(m1.shape)
        zero = (m1 == 0) & (m2 == 0)
        for r in range(NR):
            lnXr = math.log(X) - (r + 0.5) * math.log(2); u = lnXr / math.log(Z)
            q = float(np.interp(u, uq, qq)); b = 1 + 1.37 * (u - 2); a = 1 + 0.19 * (u - 2)
            pred = np.minimum(1.0, lnC / lnXr); SP = pred; SR = np.minimum(1.0, a * np.maximum(pred, 0.0) ** b); SN = (1 - q) + q * SR
            gap = (SP - SN) * lnXr; gap[zero] = 0
            for K in Ks:
                w = np.outer(sk[K][i0:i0 + 150], sk[K]); w[zero] = 0
                acc[(K, r)] += float((w * gap).sum())
    rows = json.load(open(os.path.join(ROOT, "out", sub, f"delta_{field}_1e10.json")))["rows"]
    pr = [np.mean([acc[(K, r)] / K / K for r in range(NR)]) for K in Ks]
    ms = [min(rows, key=lambda t: abs(t[0] - K))[1] for K in Ks]
    res.append((field, D, pr, ms)); print(field, f"D={D:.0f}", "pred", [round(x, 2) for x in pr], "meas", [round(x, 2) for x in ms], flush=True)
P = np.array([r[2] for r in res]); Mm = np.array([r[3] for r in res])
for j, K in enumerate(Ks):
    d = P[:, j] - Mm[:, j]; print(f"K={K:.0f}: bias {d.mean():+.2f} rms {np.sqrt((d ** 2).mean()):.2f} corr {np.corrcoef(P[:, j], Mm[:, j])[0, 1]:+.2f}; sd(pred) {P[:, j].std():.2f} sd(meas) {Mm[:, j].std():.2f}")
