"""I0a test: for each field/ring regress binned S_primes(m) (and S_null) on pred = ln C(m)/ln X_r over |m| >= 8; slope 1, intercept 0 predicted.
Usage: python ct_hecke_summary.py ct10:7,9,13  ctg:148,404  ctgx:621 ..."""
import json, math, os, sys
import numpy as np
ROOT = os.path.dirname(os.path.abspath(__file__))
def digamma(z):
    z = np.asarray(z, dtype=complex); acc = np.zeros_like(z)
    for _ in range(8):
        acc -= 1.0 / z; z = z + 1
    z2 = 1.0 / (z * z)
    return acc + np.log(z) - 0.5 / z - z2 * (1/12 - z2 * (1/120 - z2 * (1/252 - z2 / 240)))
def lattice(field, meta):
    for c in (f"params_gen_{field}.json", f"params_{field}.json"):
        p = os.path.join(ROOT, "out", c)
        if os.path.exists(p):
            return json.load(open(p))
    t = 2 * np.cos(2 * np.pi * np.array([1, 2, 3 if field == "7" else 4]) / (7 if field == "7" else 9))
    u1, u2 = ([0, 1, 0], [1, 1, 0]) if field == "7" else ([0, 1, 0], [-2, 0, 1])
    lg = lambda u: list(2 * np.log(np.abs(u[0] + u[1] * t + u[2] * t * t)))
    return {"l1": lg(u1), "l2": lg(u2)}
print("dir field  D     R    ring  slope  icpt  rms(S-pred)  | null: slope icpt rms | mean(S_p/pred)")
for arg in sys.argv[1:]:
    sub, fl = arg.split(":")
    for field in fl.split(","):
        stem = os.path.join(ROOT, "out", sub, f"hist_CT{field}_1e10")
        meta = json.load(open(stem + ".json")); M = meta["m"]; rings = meta["rings"]; sets = 1 + len(meta["z"])
        pj = lattice(field, meta); l1 = np.array(pj["l1"], float); l2 = np.array(pj["l2"], float); D = float(meta["disc"])
        raw = np.memmap(stem + ".bin", dtype="<u4", mode="r").reshape(rings + 1, sets, M, M)
        freq = np.fft.fftfreq(M, 1.0 / M); m1, m2 = np.meshgrid(freq, freq, indexing="ij")
        kap = np.linalg.solve(np.array([l1, l2, [1.0, 1, 1]]), np.stack([m1.ravel(), m2.ravel(), np.zeros(M * M)]))
        lnC = (math.log(D) + (digamma(0.25 + 1j * np.pi * kap).real - math.log(math.pi)).sum(axis=0)).reshape(M, M)
        mm = np.hypot(m1, m2); sel = (mm >= 8) & (mm < M / 2)
        edges = np.unique(np.round(np.geomspace(8, M / 2, 30)).astype(int))
        for ring in (0, 1, 2):
            lnXr = math.log(1e10) - (ring + 0.5) * math.log(2)
            pred_f = lnC / lnXr
            res = []
            for s in (0, sets - 1):
                H = np.asarray(raw[ring, s], dtype=np.float64); S = np.abs(np.fft.fft2(H)) ** 2 / H.sum()
                xs, ys = [], []
                for lo, hi in zip(edges[:-1], edges[1:]):
                    b = (mm >= lo) & (mm < hi)
                    xs.append(pred_f[b].mean()); ys.append(S[b].mean())
                xs = np.array(xs); ys = np.array(ys)
                sl, ic = np.polyfit(xs, ys, 1)
                res.append((sl, ic, float(np.sqrt(np.mean((ys - xs) ** 2))), float(np.mean(ys / xs))))
            print(f"{sub:5s} {field:>4s} {D:6.0f} {meta['regulator']:5.2f}  {ring}   {res[0][0]:5.2f} {res[0][1]:+.2f}  {res[0][2]:.3f}      | {res[1][0]:5.2f} {res[1][1]:+.2f} {res[1][2]:.3f} | {res[0][3]:.3f}")
