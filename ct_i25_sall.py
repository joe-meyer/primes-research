"""I25 exploratory fit: variance of the unweighted sum over ALL odd-norm ideals, S_all(m) = |sum e(m.theta)|^2 / N, against the analytic conductor C(m) and the ring size N.
Usage: python ct_i25_sall.py FIELD DIR [E=1e9]  -> fits S_all = c * (C/N)^alpha for S_all < 0.3 (no modes with m = 0)"""
import json, math, os, sys
import numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ct_hecke_summary.py")).read().split('print("dir field')[0])
field, d = sys.argv[1], sys.argv[2]; E = sys.argv[3] if len(sys.argv) > 3 else "1e9"
stem = os.path.join(ROOT, d, f"hist_CT{field}_{E}"); meta = json.load(open(stem + ".json")); M = meta["m"]; rings = meta["rings"]; D = float(meta["disc"])
pj = lattice(field, meta); l1 = np.array(pj["l1"], float); l2 = np.array(pj["l2"], float)
raw = np.fromfile(stem + "_lam.bin", dtype="<u4").reshape(rings + 1, 2, M, M); allh = raw[:, 0].astype(np.float64)
freq = np.fft.fftfreq(M, 1.0 / M); m1, m2 = np.meshgrid(freq, freq, indexing="ij"); mm = np.hypot(m1, m2)
kap = np.linalg.solve(np.array([l1, l2, [1.0, 1, 1]]), np.stack([m1.ravel(), m2.ravel(), np.zeros(M * M)]))
lnC = (math.log(D) + (digamma(0.25 + 1j * np.pi * kap).real - math.log(math.pi)).sum(axis=0)).reshape(M, M)
edges = np.unique(np.round(np.geomspace(8, M / 2, 16)).astype(int)); X, Y, tag = [], [], []
for ring in range(3):
    N = allh[ring].sum(); Sa = np.abs(np.fft.fft2(allh[ring])) ** 2 / N
    for lo, hi in zip(edges[:-1], edges[1:]):
        b = (mm >= lo) & (mm < hi); s = Sa[b].mean(); x = math.exp(lnC[b].mean()) / N   # C/N with C = exp(mean ln C of the bin)
        if s < 0.3: X.append(math.log(x)); Y.append(math.log(s)); tag.append(ring)
X, Y = np.array(X), np.array(Y); alpha, lc = np.polyfit(X, Y, 1); res = Y - (lc + alpha * X)
print(f"field {field} X={E}: S_all = {math.exp(lc):.2f} * (C/N)^{alpha:.3f}  ({len(X)} bins, S_all < 0.3; rms of ln residual {res.std():.2f})")
a5 = np.mean(Y - 0.5 * X); print(f"   with alpha fixed at 0.5: prefactor {math.exp(a5):.2f}, rms ln residual {np.std(Y - 0.5 * X - a5):.2f}")
