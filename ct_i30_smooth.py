"""I30: are y-smooth-norm points a random thinning of the lattice (odd-norm) points on the unit torus?
Usage: python ct_i30_smooth.py FIELD[,FIELD...] [DIR=out/i30]   (needs hist_CT<F>_1e9.json, _lam.bin, _sm.bin from cubictorus --smooth 1000000,31623,1000,178)
Per (field, ring, y): S_sm = <|FFT H_sm|^2>/N_sm per |m| bin, S_thin = (1-d) + d S_all with d = N_sm/N_all.  Scored on the mean over the four lowest bins."""
import json, math, os, sys
import numpy as np
ROOT = os.path.dirname(os.path.abspath(__file__))
fields = sys.argv[1].split(","); d = sys.argv[2] if len(sys.argv) > 2 else "out/i30"
YS = [1000000, 31623, 1000, 178]; E = "1e9"; X = 1e9
rows = []   # (field, ring, y, u, diff_low)
for field in fields:
    stem = os.path.join(ROOT, d, f"f{field}", f"hist_CT{field}_{E}")
    meta = json.load(open(stem + ".json")); M = meta["m"]; rings = meta["rings"]
    allh = np.fromfile(stem + "_lam.bin", dtype="<u4").reshape(rings + 1, 2, M, M)[:, 0].astype(np.float64)
    sm = np.fromfile(stem + "_sm.bin", dtype="<u4").reshape(rings + 1, len(YS), M, M).astype(np.float64)
    freq = np.fft.fftfreq(M, 1.0 / M); m1, m2 = np.meshgrid(freq, freq, indexing="ij"); mm = np.hypot(m1, m2)
    edges = np.unique(np.round(np.geomspace(8, M / 2, 16)).astype(int)); sel = [(mm >= a) & (mm < b) for a, b in zip(edges[:-1], edges[1:])]
    for ring in (0, 1):
        Na = allh[ring].sum(); Sa = np.abs(np.fft.fft2(allh[ring])) ** 2 / Na
        for j, y in enumerate(YS):
            H = sm[ring, j]; Ns = H.sum(); dl = Ns / Na; Ss = np.abs(np.fft.fft2(H)) ** 2 / Ns
            St = (1 - dl) + dl * Sa
            ssm = np.array([Ss[s].mean() for s in sel]); sth = np.array([St[s].mean() for s in sel])
            u = math.log(X) / math.log(y); diff = float((ssm - sth)[:4].mean()); hi = float((ssm - sth)[-4:].mean())
            rows.append((field, ring, y, u, diff, hi))
            print(f"field {field} ring {ring} y={y:>7d} u={u:.2f} smooth fraction d={dl:.3f} | S_sm - S_thin: lowest 4 bins {diff:+.3f}, highest 4 bins {hi:+.3f} | S_sm {ssm[0]:.3f} {ssm[1]:.3f} ... {ssm[-1]:.3f}; S_thin {sth[0]:.3f} {sth[1]:.3f} ... {sth[-1]:.3f}")
lo = [r for r in rows if r[3] <= 2.01]; hi_u = [r for r in rows if r[3] > 2.01]
n1, n2 = len(lo), len(hi_u)
p1 = sum(r[4] <= -0.10 for r in lo); null = sum(abs(r[4]) < 0.05 for r in lo); other = sum(r[4] >= 0.10 for r in lo); p2 = sum(abs(r[4]) < 0.05 for r in hi_u)
print(f"u<=2 combos {n1}: P1 (diff <= -0.10) {p1}; null reading (|diff| < 0.05) {null}; other direction (diff >= +0.10) {other}.   u>=3 combos {n2}: P2 (|diff| < 0.05) {p2}")
need = math.ceil(0.8333 * n1)
print(f"thresholds scaled to {n1} combos: need {need}")
