"""Cubic offset profile delta(|m| bin) at X = 1e9 (out/ctraw) vs 1e10 (out/ctraw10, ct10, ctg) for the same fields: does delta rise with X at fixed |m| as in the quartic?"""
import json, math, os, numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ct_hecke_summary.py")).read().split('print("dir field')[0])
edges = [8, 16, 32, 64, 128, 256, 512, 1024]
def prof(sub, field, E, X):
    stem = os.path.join(ROOT, "out", sub, f"hist_CT{field}_{E}"); meta = json.load(open(stem + ".json")); M = meta["m"]; rings = meta["rings"]; sets = 1 + len(meta["z"])
    pj = lattice(field, meta); l1 = np.array(pj["l1"]); l2 = np.array(pj["l2"]); D = float(meta["disc"])
    raw = np.memmap(stem + ".bin", dtype="<u4", mode="r").reshape(rings + 1, sets, M, M)
    freq = np.fft.fftfreq(M, 1.0 / M); m1, m2 = np.meshgrid(freq, freq, indexing="ij")
    kap = np.linalg.solve(np.array([l1, l2, [1.0, 1, 1]]), np.stack([m1.ravel(), m2.ravel(), np.zeros(M * M)]))
    lnC = (math.log(D) + (digamma(0.25 + 1j * np.pi * kap).real - math.log(math.pi)).sum(axis=0)).reshape(M, M); mm = np.hypot(m1, m2)
    res = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        if hi > M / 2: continue
        b = (mm >= lo) & (mm < hi); ds = []
        for ring in (0, 1):
            lnXr = math.log(X) - (ring + 0.5) * math.log(2)
            H = np.asarray(raw[ring, 0], float); S = np.abs(np.fft.fft2(H)) ** 2 / H.sum()
            ds.append(S[b].mean() * lnXr - lnC[b].mean())
        res.append((np.mean(ds), lnC[b].mean() / math.log(X)))
    return res
for field, a, b in (("7", "ctraw", "ctraw10"), ("473", "ctraw", "ctraw10")):
    p9 = prof(a, field, "1e9", 1e9); p10 = prof(b, field, "1e10", 1e10)
    print(f"field {field} (ring-avg 0,1): bin  delta@1e9 (pred) | delta@1e10 (pred)")
    for (lo, hi), x, y in zip(zip(edges[:-1], edges[1:]), p9, p10): print(f"   [{lo:4d},{hi:4d})  {x[0]:+.2f} ({x[1]:.2f}) | {y[0]:+.2f} ({y[1]:.2f})")
