"""I30 control: S of a hash-thinned copy of the odd-norm points (keep if splitmix(norm) < d) against S_thin = (1-d)+d S_all.  Usage: python ct_i30_control.py F1,F2 [DIR=out/i30hc]"""
import json, os, sys
import numpy as np
ROOT = os.path.dirname(os.path.abspath(__file__)); fields = sys.argv[1].split(","); d = sys.argv[2] if len(sys.argv) > 2 else "out/i30hc"
DS = [0.5, 0.2, 0.024, 0.001]
for field in fields:
    stem = os.path.join(ROOT, d, f"f{field}", f"hist_CT{field}_1e9"); meta = json.load(open(stem + ".json")); M = meta["m"]; rings = meta["rings"]
    allh = np.fromfile(stem + "_lam.bin", dtype="<u4").reshape(rings + 1, 2, M, M)[:, 0].astype(np.float64)
    hc = np.fromfile(stem + "_hc.bin", dtype="<u4").reshape(rings + 1, len(DS), M, M).astype(np.float64)
    freq = np.fft.fftfreq(M, 1.0 / M); m1, m2 = np.meshgrid(freq, freq, indexing="ij"); mm = np.hypot(m1, m2)
    edges = np.unique(np.round(np.geomspace(8, M / 2, 16)).astype(int)); sel = [(mm >= a) & (mm < b) for a, b in zip(edges[:-1], edges[1:])]
    for ring in (0, 1):
        Na = allh[ring].sum(); Sa = np.abs(np.fft.fft2(allh[ring])) ** 2 / Na
        for j, dd in enumerate(DS):
            H = hc[ring, j]; Ns = H.sum(); dl = Ns / Na; Ss = np.abs(np.fft.fft2(H)) ** 2 / Ns; St = (1 - dl) + dl * Sa
            diff = np.array([Ss[s].mean() - St[s].mean() for s in sel])
            print(f"field {field} ring {ring} d={dl:.4f}: hash-thinned minus S_thin: lowest 4 bins {diff[:4].mean():+.3f}, highest 4 bins {diff[-4:].mean():+.3f}, all bins rms {np.sqrt((diff**2).mean()):.3f}")
