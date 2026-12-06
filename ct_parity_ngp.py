"""Sign-character check for the low-|m| excess: delta = (S - ngp pred) * ln X_r split by the parity vector (m_j mod 2) of the frequency.
Usage: python ct_parity_ngp.py STEM PARAMS.json lo1,hi1,lo2,hi2,... (|m| bin edges)   [K from env, default 1]"""
import itertools, json, math, os, sys
import numpy as np
ROOT = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, ROOT)
from ct_hecke_torus import pred_maps, load_l
stem, params = sys.argv[1], sys.argv[2]; edges = [float(x) for x in sys.argv[3].split(",")]
meta = json.load(open(stem + ".json")); M = meta["m"]; rings = meta["rings"]; sets = 1 + len(meta.get("z", [])); D = float(meta["disc"]); X = float(meta["X"])
lv, r = load_l(params); raw = np.memmap(stem + ".bin", dtype="<u4", mode="r").reshape((rings + 1, sets) + (M,) * r)
mm, plain, ngp = pred_maps(lv, r, M, D, X, int(os.environ.get("K", "1")))
freq = np.rint(np.fft.fftfreq(M, 1.0 / M)).astype(int); ms = np.meshgrid(*([freq] * r), indexing="ij")
par = sum(((m % 2) << j) for j, m in enumerate(ms))   # parity class id 0..2^r-1
acc = {}
for ring in range(3):
    lnXr = math.log(X) - (ring + 0.5) * math.log(2)
    H = np.asarray(raw[ring, 0], dtype=np.float64); S = np.abs(np.fft.fftn(H)) ** 2 / H.sum(); d = (S - ngp[ring]) * lnXr
    for bi, (a, b) in enumerate(zip(edges[::2], edges[1::2])):
        sel = (mm >= a) & (mm < b)
        for c in range(2 ** r):
            s = sel & (par == c)
            if s.any(): acc.setdefault((bi, c), []).append((d[s].mean(), int(s.sum())))
print("parity class (m_1..m_r mod 2, j=1 first) : mean delta over rings 0-2 per |m| bin   [n modes per ring]")
for c in range(2 ** r):
    bits = "".join(str((c >> j) & 1) for j in range(r)); row = []
    for bi in range(len(edges) // 2):
        v = acc.get((bi, c));
        row.append(f"{np.mean([x[0] for x in v]):+.2f} [{v[0][1]}]" if v else "  -  ")
    print(f"  {bits}: " + "   ".join(row))
for bi in range(len(edges) // 2):
    vals = [np.mean([x[0] for x in acc[(bi, c)]]) for c in range(2 ** r) if (bi, c) in acc]
    print(f"bin {bi} [{edges[2*bi]:g},{edges[2*bi+1]:g}): spread across classes max-min {max(vals)-min(vals):.2f}, sd {np.std(vals, ddof=1):.2f}, mean {np.mean(vals):+.2f}")
