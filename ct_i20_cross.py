"""I20 cross-spectrum of the prime layer and the composite layer of the z-rough set.
Usage: python ct_i20_cross.py FIELD DIR [DIR ...]   (DIR holds hist_CT<FIELD>_1e9; the last set is the raw rough set R, set 0 the primes)"""
import json, math, os, sys
import numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ct_hecke_summary.py")).read().split('print("dir field')[0])
lnX = math.log(1e9); field = sys.argv[1]
for d in sys.argv[2:]:
    stem = os.path.join(ROOT, d, f"hist_CT{field}_1e9"); meta = json.load(open(stem + ".json")); M = meta["m"]; rings = meta["rings"]; sets = 1 + len(meta["z"])
    pj = lattice(field, meta); l1 = np.array(pj["l1"], float); l2 = np.array(pj["l2"], float); D = float(meta["disc"])
    raw = np.fromfile(stem + ".bin", dtype="<u4").reshape(rings + 1, sets, M, M)
    freq = np.fft.fftfreq(M, 1.0 / M); m1, m2 = np.meshgrid(freq, freq, indexing="ij"); mm = np.hypot(m1, m2)
    kap = np.linalg.solve(np.array([l1, l2, [1.0, 1, 1]]), np.stack([m1.ravel(), m2.ravel(), np.zeros(M * M)]))
    lnC = (math.log(D) + (digamma(0.25 + 1j * np.pi * kap).real - math.log(math.pi)).sum(axis=0)).reshape(M, M)
    edges = np.unique(np.round(np.geomspace(8, M / 2, 8)).astype(int)); z = meta["z"][-1]
    for ring in (0, 1):
        P = raw[ring, 0].astype(float); R = raw[ring, sets - 1].astype(float); C = R - P
        if C.min() < 0: print("WARNING: R < P in some cell", C.min())
        A1 = np.fft.fft2(P); A2 = np.fft.fft2(C); u = (lnX - (ring + 0.5) * math.log(2)) / math.log(z)
        print(f"field {field} {d} z={z} ring {ring} u={u:.2f} q={P.sum() / R.sum():.3f}: bins [lo,hi) pred beta kappa |A_R|^2/|A_1|^2")
        ks, bs = [], []
        for lo, hi in zip(edges[:-1], edges[1:]):
            s = (mm >= lo) & (mm < hi); pred = (lnC / (lnX - (ring + 0.5) * math.log(2)))[s].mean()
            c = np.mean((A2[s] * np.conj(A1[s])).real); a1 = np.mean(np.abs(A1[s]) ** 2); a2 = np.mean(np.abs(A2[s]) ** 2); aR = np.mean(np.abs(A1[s] + A2[s]) ** 2)
            ks.append(c / math.sqrt(a1 * a2)); bs.append(c / a1); print(f"   [{lo:3d},{hi:3d}) pred {pred:.3f}  beta {c / a1:+.3f}  kappa {ks[-1]:+.3f}  {aR / a1:.3f}")
        print(f"   mean kappa {np.mean(ks):+.3f}, mean beta {np.mean(bs):+.3f}")
