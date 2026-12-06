"""Offset delta = <S_p ln X_r - ln C> (binned, |m| >= 8, rings 0-2) per cubic field, regressed on ln D, ln R, ln(rho) with rho = 4R/sqrt(D) (Dedekind residue, h = 1)."""
import json, math, os, numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ct_hecke_summary.py")).read().split('print("dir field')[0])
rows = []
for sub, fl in (("ct10", "7 9 13 19 37 79 97"), ("ctg", "148 316 321 404 469 473 564 785"), ("ctgx", "621 733")):
    for field in fl.split():
        stem = os.path.join(ROOT, "out", sub, f"hist_CT{field}_1e10"); meta = json.load(open(stem + ".json")); M = meta["m"]; rings = meta["rings"]; sets = 1 + len(meta["z"])
        pj = lattice(field, meta); l1 = np.array(pj["l1"]); l2 = np.array(pj["l2"]); D = float(meta["disc"]); R = abs(l1[0] * l2[1] - l1[1] * l2[0]) / 4
        raw = np.memmap(stem + ".bin", dtype="<u4", mode="r").reshape(rings + 1, sets, M, M)
        freq = np.fft.fftfreq(M, 1.0 / M); m1, m2 = np.meshgrid(freq, freq, indexing="ij")
        kap = np.linalg.solve(np.array([l1, l2, [1.0, 1, 1]]), np.stack([m1.ravel(), m2.ravel(), np.zeros(M * M)]))
        lnC = (math.log(D) + (digamma(0.25 + 1j * np.pi * kap).real - math.log(math.pi)).sum(axis=0)).reshape(M, M)
        mm = np.hypot(m1, m2); edges = np.unique(np.round(np.geomspace(8, M / 2, 30)).astype(int)); ds = []
        for ring in (0, 1, 2):
            lnXr = math.log(1e10) - (ring + 0.5) * math.log(2)
            H = np.asarray(raw[ring, 0], float); S = np.abs(np.fft.fft2(H)) ** 2 / H.sum()
            ds.append(np.mean([S[(mm >= lo) & (mm < hi)].mean() * lnXr - lnC[(mm >= lo) & (mm < hi)].mean() for lo, hi in zip(edges[:-1], edges[1:])]))
        rows.append((field, D, R, float(np.mean(ds))))
d = np.array([r[3] for r in rows]); lnD = np.log([r[1] for r in rows]); lnR = np.log([r[2] for r in rows]); lnrho = np.log([4 * r[2] / math.sqrt(r[1]) for r in rows])
print("field D R delta:", " ".join(f"{r[0]}:{r[3]:+.2f}" for r in rows)); print(f"delta mean {d.mean():.3f} sd {d.std(ddof=1):.3f}, ring spread (not shown) small")
for name, x in (("ln D", lnD), ("ln R", lnR), ("ln rho", lnrho)):
    A = np.vstack([np.ones(len(d)), x]).T; c, res, *_ = np.linalg.lstsq(A, d, rcond=None); r = np.corrcoef(x, d)[0, 1]
    print(f"  delta ~ a + b {name}: b = {c[1]:+.3f}, corr {r:+.2f}")
A = np.vstack([np.ones(len(d)), lnD, lnR]).T; c = np.linalg.lstsq(A, d, rcond=None)[0]; print("  delta ~ a + b lnD + c lnR:", c.round(3), "resid sd", float(np.std(d - A @ c, ddof=3)).__round__(3))
