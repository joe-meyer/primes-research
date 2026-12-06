"""Q3 (exploratory, no numeric prediction was registered): does the conductor-law offset delta and the fit quality of one cubic field change
between X = 1e10 and X = 1e11?  Prime layer only.  Usage: python ct_hecke_q3.py 733"""
import json, math, os, sys
import numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ct_hecke_summary.py")).read().split('print("dir field')[0])
field = sys.argv[1] if len(sys.argv) > 1 else "733"
srcs = [("1e10", "out/ctgx/hist_CT%s_1e10" % field, True), ("1e10 gpu", "out/ctgpu/hist_CT%s_1e10" % field, False), ("1e11 gpu", "out/ctgpu/hist_CT%s_1e11" % field, False)]
for label, rel, has_sets in srcs:
    stem = os.path.join(ROOT, rel)
    if not os.path.exists(stem + ".bin"):
        continue
    meta = json.load(open(stem + ".json")); M = meta["m"]; rings = meta["rings"]; sets = 1 + len(meta["z"]); X = float(meta["X"])
    pj = lattice(field, meta); l1 = np.array(pj["l1"]); l2 = np.array(pj["l2"]); D = float(meta["disc"])
    raw = np.memmap(stem + ".bin", dtype="<u4", mode="r").reshape(rings + 1, sets, M, M)
    freq = np.fft.fftfreq(M, 1.0 / M); m1, m2 = np.meshgrid(freq, freq, indexing="ij")
    kap = np.linalg.solve(np.array([l1, l2, [1.0, 1, 1]]), np.stack([m1.ravel(), m2.ravel(), np.zeros(M * M)]))
    lnC = (math.log(D) + (digamma(0.25 + 1j * np.pi * kap).real - math.log(math.pi)).sum(axis=0)).reshape(M, M)
    mm = np.hypot(m1, m2); edges = np.unique(np.round(np.geomspace(8, M / 2, 30)).astype(int))
    out = []
    for ring in (0, 1, 2):
        lnXr = math.log(X) - (ring + 0.5) * math.log(2)
        H = np.asarray(raw[ring, 0], float); S = np.abs(np.fft.fft2(H)) ** 2 / H.sum()
        sp = np.array([S[(mm >= lo) & (mm < hi)].mean() for lo, hi in zip(edges[:-1], edges[1:])])
        pr = np.array([lnC[(mm >= lo) & (mm < hi)].mean() for lo, hi in zip(edges[:-1], edges[1:])]) / lnXr
        A = np.vstack([pr, np.ones_like(pr)]).T; c = np.linalg.lstsq(A, sp, rcond=None)[0]
        out.append((float(np.mean(sp * lnXr - pr * lnXr)), float(c[0]), float(np.sqrt(np.mean((sp - pr) ** 2)))))
    print(f"field {field} X={label:9s}: " + " | ".join(f"ring {r}: delta {d:+.3f} slope {s:.3f} rms {e:.3f}" for r, (d, s, e) in enumerate(out)) + f" | mean delta {np.mean([o[0] for o in out]):+.3f}")
