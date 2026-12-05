"""Null model test on raw (unthinned) z-rough candidate histograms: S_P (primes), S_R (all z-rough candidates), q = P/R,
thinned null S_z = (1-q) + q S_R.  Compares each with pred = ln C / ln X_r.  Usage: python ct_hecke_null.py ctraw:148,473,7 [1e9]"""
import json, math, os, sys
import numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ct_hecke_summary.py")).read().split('print("dir field')[0])
E = sys.argv[2] if len(sys.argv) > 2 else "1e9"; lnX = math.log(float(E))
sub, fl = sys.argv[1].split(":")
for field in fl.split(","):
    stem = os.path.join(ROOT, "out", sub, f"hist_CT{field}_{E}")
    meta = json.load(open(stem + ".json")); M = meta["m"]; rings = meta["rings"]; sets = 1 + len(meta["z"])
    pj = lattice(field, meta); l1 = np.array(pj["l1"], float); l2 = np.array(pj["l2"], float); D = float(meta["disc"])
    raw = np.fromfile(stem + ".bin", dtype="<u4").reshape(rings + 1, sets, M, M)
    freq = np.fft.fftfreq(M, 1.0 / M); m1, m2 = np.meshgrid(freq, freq, indexing="ij")
    kap = np.linalg.solve(np.array([l1, l2, [1.0, 1, 1]]), np.stack([m1.ravel(), m2.ravel(), np.zeros(M * M)]))
    lnC = (math.log(D) + (digamma(0.25 + 1j * np.pi * kap).real - math.log(math.pi)).sum(axis=0)).reshape(M, M)
    mm = np.hypot(m1, m2); edges = np.unique(np.round(np.geomspace(8, M / 2, 12)).astype(int))
    for ring in (0, 1):
        lnXr = lnX - (ring + 0.5) * math.log(2); pred = lnC / lnXr
        P = raw[ring, 0].astype(float); R = raw[ring, sets - 1].astype(float); q = P.sum() / R.sum()
        SP = np.abs(np.fft.fft2(P)) ** 2 / P.sum(); SR = np.abs(np.fft.fft2(R)) ** 2 / R.sum()
        print(f"field {field} D={D:.0f} ring {ring} M={M} q=P/R={q:.3f} z={meta['z'][-1]}   bins: pred | S_P | S_R | thinned null (1-q)+q S_R")
        for lo, hi in zip(edges[:-1], edges[1:]):
            b = (mm >= lo) & (mm < hi)
            print(f"   [{lo:4d},{hi:4d}) {pred[b].mean():6.3f} | {SP[b].mean():6.3f} | {SR[b].mean():6.3f} | {(1 - q) + q * SR[b].mean():6.3f}")
