"""I21 for the angle histograms (rank 0: imaginary quadratic, rank 1: real quadratic): plain vs nearest-grid-point model with the C22/C23 statistic
(delta = mean of S ln X_r - ln C over log bins of m with 0.1 < pred < 0.75, rings 0-2).  Usage: python ct_hecke_ngp_1d.py iq out/iq10 4 | rq out/rq10 5 ..."""
import json, math, os, sys
import numpy as np
ROOT = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, ROOT)
from ct_hecke_torus import digamma
kind, sub = sys.argv[1], sys.argv[2]
for d in sys.argv[3:]:
    stem = os.path.join(ROOT, sub, f"hist_{'D' if kind == 'iq' else 'RQ'}{d}_1e10"); meta = json.load(open(stem + ".json")); B = meta["bins"]; rings = meta["rings"]; sets = 1 + len(meta["z"]); X = float(meta["X"])
    raw = np.memmap(stem + ".bin", dtype="<u4", mode="r").reshape(rings + 1, sets, B); m = np.arange(1, B // 2).astype(float)
    if kind == "iq":
        D = abs(float(meta["D"])); w = meta["w"]; lnC = lambda q: math.log(D) + 2 * digamma(0.5 + w * q / 2.0).real - 2 * math.log(2 * math.pi)
    else:
        D = float(meta["disc"]); eps = meta["eps"]; lnC = lambda q: math.log(D) + 2 * (digamma(0.25 + 1j * np.pi * q / (2 * math.log(eps))).real - math.log(math.pi))
    g0 = lnC(m); acc = np.zeros_like(m); wsum = np.zeros_like(m)
    for k in range(-2, 3):
        w2 = np.sinc(m / B + k) ** 2; acc += w2 * (g0 if k == 0 else lnC(m + k * B)); wsum += w2
    edges = np.unique(np.round(np.geomspace(4, B // 2 - 1, 40)).astype(int)); res = {"plain": [], "ngp": []}
    for ring in range(3):
        lnXr = math.log(X) - (ring + 0.5) * math.log(2)
        H = np.asarray(raw[ring, 0], dtype=np.float64); S = (np.abs(np.fft.rfft(H)) ** 2 / H.sum())[1:B // 2]
        for name, P in (("plain", g0 / lnXr), ("ngp", acc / lnXr + (1 - wsum))):
            xs, ys = [], []
            for lo, hi in zip(edges[:-1], edges[1:]):
                b = (m >= lo) & (m < hi)
                if b.any(): xs.append(P[b].mean()); ys.append(S[b].mean())
            xs, ys = np.array(xs), np.array(ys); sel = (xs > 0.1) & (xs < 0.75)
            res[name].append((float(np.mean((ys[sel] - xs[sel]) * lnXr)), float(np.sqrt(np.mean((ys[sel] - xs[sel]) ** 2)))))
    for name in res: print(f"{kind} {d} {name}: delta {' '.join('%+.3f' % r[0] for r in res[name])} (mean {np.mean([r[0] for r in res[name]]):+.3f})  rms {' '.join('%.3f' % r[1] for r in res[name])}")
