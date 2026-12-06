"""Offset anatomy for the quartic: delta(bin) = <S_p ln X_r - ln C> by |m| bin, ring and X (Q(zeta16)+, out/qt). Usage: python ct_hecke_qdelta.py [label]"""
import json, math, os, sys
import numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ct_hecke_quartic.py")).read().split("E = sys.argv")[0])
LAB = sys.argv[1] if len(sys.argv) > 1 else "16"
for E in ("1e8", "1e9", "1e10", "1e11"):
    stem = os.path.join(ROOT, "out", os.environ.get("QTDIR", "qt"), f"hist_QT{LAB}_{E}")
    if not os.path.exists(stem + ".json"): continue
    meta = json.load(open(stem + ".json")); M = meta["m"]; rings = meta["rings"]; sets = 1 + len(meta["z"]); D = float(meta["disc"]); X = float(meta["X"])
    lv = np.array([[2 * math.log(abs(math.sin(math.pi * a * j / 16) / math.sin(math.pi * j / 16))) for j in (1, 3, 5, 7)] for a in (3, 5, 7)])
    if LAB != "16":
        pj = json.load(open(os.path.join(ROOT, "out", f"params_q_{LAB}.json"))); lv = np.array([pj["l1"], pj["l2"], pj["l3"]])
    raw = np.memmap(stem + ".bin", dtype="<u4", mode="r").reshape(rings + 1, sets, M, M, M)
    freq = np.fft.fftfreq(M, 1.0 / M); m1, m2, m3 = np.meshgrid(freq, freq, freq, indexing="ij")
    kap = np.linalg.solve(np.vstack([lv, np.ones(4)]), np.stack([m1.ravel(), m2.ravel(), m3.ravel(), np.zeros(M ** 3)]))
    g = (digamma(0.25 + 1j * np.pi * kap).real - math.log(math.pi)).sum(axis=0).reshape(M, M, M)
    mm = np.sqrt(m1 ** 2 + m2 ** 2 + m3 ** 2); lnC = math.log(D) + g
    edges = [8, 12, 16, 24, 32, 48, 64]
    print(f"== X={E}: delta by |m| bin (rings 0,1,2) and pred")
    for ring in range(3):
        lnXr = math.log(X) - (ring + 0.5) * math.log(2)
        H = np.asarray(raw[ring, 0], dtype=np.float64); S = np.abs(np.fft.fftn(H)) ** 2 / H.sum()
        out = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            b = (mm >= lo) & (mm < hi)
            out.append(f"[{lo},{hi}) d={np.mean(S[b] * lnXr - lnC[b]):+.2f} p={np.mean(lnC[b]) / lnXr:.2f}")
        print(f" ring {ring}: " + " | ".join(out))
