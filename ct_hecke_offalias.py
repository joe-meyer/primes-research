"""I22 follow-up: carry a constant intrinsic offset d0 inside the aliasing convolution.
S_model(m) = sum_k w_k(m) [pred(m + Mk) + d0/ln X_r] + (1 - sum_k w_k) * 1; d0 fitted per ring by least squares over the log bins.
Usage: python ct_hecke_offalias.py STEM PARAMS.json lo hi nbins"""
import itertools, json, math, os, sys
import numpy as np
ROOT = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, ROOT)
from ct_hecke_torus import pred_maps, load_l, bins
stem, params, lo, hi, nb = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
meta = json.load(open(stem + ".json")); M = meta["m"]; rings = meta["rings"]; sets = 1 + len(meta.get("z", [])); D = float(meta["disc"]); X = float(meta["X"])
lv, r = load_l(params); raw = np.memmap(stem + ".bin", dtype="<u4", mode="r").reshape((rings + 1, sets) + (M,) * r)
mm, plain, ngp = pred_maps(lv, r, M, D, X, 1)
freq = np.fft.fftfreq(M, 1.0 / M); ms = np.meshgrid(*([freq] * r), indexing="ij"); wsum = np.zeros((M,) * r)
for shift in itertools.product(range(-1, 2), repeat=r):
    w2 = np.ones((M,) * r)
    for m, s_ in zip(ms, shift): w2 = w2 * np.sinc(m / M + s_) ** 2
    wsum += w2
edges = bins(lo, hi, nb); sel = [(mm >= a) & (mm < b) for a, b in zip(edges[:-1], edges[1:])]
out = []
for ring in range(3):
    lnXr = math.log(X) - (ring + 0.5) * math.log(2)
    H = np.asarray(raw[ring, 0], dtype=np.float64); S = np.abs(np.fft.fftn(H)) ** 2 / H.sum()
    ys = np.array([S[s].mean() for s in sel]); x0 = np.array([ngp[ring][s].mean() for s in sel]); ws = np.array([(wsum[s] / lnXr).mean() for s in sel])
    d0 = float(np.sum((ys - x0) * ws) / np.sum(ws ** 2)); res0 = (ys - x0) * lnXr; res1 = (ys - x0 - d0 * ws) * lnXr
    out.append((d0, float(np.sqrt(np.mean((ys - x0) ** 2))), float(np.sqrt(np.mean((ys - x0 - d0 * ws) ** 2))), res0, res1))
    print(f" ring {ring}: d0 {d0:+.2f}  rms {out[-1][1]:.3f} -> {out[-1][2]:.3f}  residual*lnXr lowest/middle/top bin: before {res0[0]:+.2f}/{res0[len(res0)//2]:+.2f}/{res0[-1]:+.2f}  after {res1[0]:+.2f}/{res1[len(res1)//2]:+.2f}/{res1[-1]:+.2f}")
print(f"mean d0 {np.mean([o[0] for o in out]):+.2f}  rms {np.mean([o[1] for o in out]):.3f} -> {np.mean([o[2] for o in out]):.3f}")
