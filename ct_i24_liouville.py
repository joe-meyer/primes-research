"""I24: variance of the Liouville-weighted ideal sum on the unit torus versus the prime law.
Usage: python ct_i24_liouville.py FIELD DIR   (DIR holds hist_CT<FIELD>_1e9.json and hist_CT<FIELD>_1e9_lam.bin from cubictorus --liouville)"""
import json, math, os, sys
import numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ct_hecke_summary.py")).read().split('print("dir field')[0])
field, d = sys.argv[1], sys.argv[2]; E = "1e9"; lnX = math.log(1e9)
stem = os.path.join(ROOT, d, f"hist_CT{field}_{E}"); meta = json.load(open(stem + ".json")); M = meta["m"]; rings = meta["rings"]; D = float(meta["disc"])
pj = lattice(field, meta); l1 = np.array(pj["l1"], float); l2 = np.array(pj["l2"], float)
raw = np.fromfile(stem + "_lam.bin", dtype="<u4").reshape(rings + 1, 2, M, M)
allh = raw[:, 0].astype(np.float64); lam = raw[:, 1].view(np.int32).astype(np.float64)
freq = np.fft.fftfreq(M, 1.0 / M); m1, m2 = np.meshgrid(freq, freq, indexing="ij"); mm = np.hypot(m1, m2)
kap = np.linalg.solve(np.array([l1, l2, [1.0, 1, 1]]), np.stack([m1.ravel(), m2.ravel(), np.zeros(M * M)]))
lnC = (math.log(D) + (digamma(0.25 + 1j * np.pi * kap).real - math.log(math.pi)).sum(axis=0)).reshape(M, M)
edges = np.unique(np.round(np.geomspace(8, M / 2, 16)).astype(int)); out = {}
for ring in range(3):
    N = allh[ring].sum(); Sa = np.abs(np.fft.fft2(allh[ring])) ** 2 / N; Sl = np.abs(np.fft.fft2(lam[ring])) ** 2 / N
    pred = lnC / (lnX - (ring + 0.5) * math.log(2)); xs, ys, ya = [], [], []
    print(f"field {field} ring {ring}: odd-norm points {int(N)}, sum lambda {int(lam[ring].sum())}; bins [lo,hi) pred S_lam S_all S_lam/pred")
    for lo, hi in zip(edges[:-1], edges[1:]):
        b = (mm >= lo) & (mm < hi); xs.append(pred[b].mean()); ys.append(Sl[b].mean()); ya.append(Sa[b].mean())
        print(f"   [{lo:3d},{hi:3d}) {xs[-1]:.3f}  {ys[-1]:.3f}  {ya[-1]:.4f}  {ys[-1] / xs[-1]:.2f}")
    xs, ys, ya = map(np.array, (xs, ys, ya)); sl = np.polyfit(np.log(xs), np.log(ys), 1)[0]
    near = int(np.sum(np.abs(ys / xs - 1) <= 0.5))
    print(f"   log-log slope S_lam vs pred {sl:+.2f}; S_lam range [{ys.min():.2f}, {ys.max():.2f}]; max S_all {ya.max():.4f}; bins with |S_lam/pred - 1| <= 0.5: {near}/{len(xs)}")
    out[ring] = (ys.copy(), sl)
print(f"ring0 vs ring2 S_lam bin-mean: {out[0][0].mean():.3f} vs {out[2][0].mean():.3f} (relative difference {abs(out[0][0].mean() - out[2][0].mean()) / out[0][0].mean():.2f})")
