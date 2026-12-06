"""I11: conductor law on the rank-3 torus of Q(zeta_16)^+.  Prediction (fixed beforehand): S_primes(m) = ln C(m)/ln X_r,
ln C = ln D + sum_{i=1..4}[Re psi(1/4 + i t_i/2) - ln pi], t_i = 2 pi kappa_i, kappa in R^4, sum 0, kappa.l_j = m_j, l_j = 2 log|xi_a|, a = 3,5,7.
Usage: [QTDIR=qtgpu] python ct_hecke_quartic.py [E=1e10] [label]"""
import json, math, os, sys
import numpy as np
ROOT = os.path.dirname(os.path.abspath(__file__))
def digamma(z):
    z = np.asarray(z, dtype=complex); acc = np.zeros_like(z)
    for _ in range(8):
        acc -= 1.0 / z; z = z + 1
    z2 = 1.0 / (z * z)
    return acc + np.log(z) - 0.5 / z - z2 * (1/12 - z2 * (1/120 - z2 * (1/252 - z2 / 240)))
E = sys.argv[1] if len(sys.argv) > 1 else "1e10"
LAB = sys.argv[2] if len(sys.argv) > 2 else "16"   # 16 = Q(zeta16)+ (built-in); otherwise out/params_q_<LAB>.json
stem = os.path.join(ROOT, "out", os.environ.get("QTDIR", "qt"), f"hist_QT{LAB}_{E}")
meta = json.load(open(stem + ".json")); M = meta["m"]; rings = meta["rings"]; sets = 1 + len(meta["z"]); D = float(meta["disc"]); X = float(meta["X"])
js = [1, 3, 5, 7]
lv = np.array([[2 * math.log(abs(math.sin(math.pi * a * j / 16) / math.sin(math.pi * j / 16))) for j in js] for a in (3, 5, 7)])
if LAB != "16":
    pj = json.load(open(os.path.join(ROOT, "out", f"params_q_{LAB}.json"))); lv = np.array([pj["l1"], pj["l2"], pj["l3"]])
raw = np.memmap(stem + ".bin", dtype="<u4", mode="r").reshape(rings + 1, sets, M, M, M)
freq = np.fft.fftfreq(M, 1.0 / M); m1, m2, m3 = np.meshgrid(freq, freq, freq, indexing="ij")
Amat = np.vstack([lv, np.ones(4)])                       # rows: l_1..l_3, sum
kap = np.linalg.solve(Amat, np.stack([m1.ravel(), m2.ravel(), m3.ravel(), np.zeros(M ** 3)]))
g = (digamma(0.25 + 1j * np.pi * kap).real - math.log(math.pi)).sum(axis=0).reshape(M, M, M)
mm = np.sqrt(m1 ** 2 + m2 ** 2 + m3 ** 2)
edges = np.unique(np.round(np.geomspace(8, M / 2, 14)).astype(int))
print_hdr=1
print(f"quartic {LAB} D={D:.0f} X={X:.0e} M={M}; per ring: slope/intercept/rms of binned S_p vs pred (|m| in [8, {M//2}));  variants rms: no ln D | full")
for ring in range(3):
    lnXr = math.log(X) - (ring + 0.5) * math.log(2)
    H = np.asarray(raw[ring, 0], dtype=np.float64); S = np.abs(np.fft.fftn(H)) ** 2 / H.sum()
    xs, ys, xs2, rows = [], [], [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        b = (mm >= lo) & (mm < hi)
        if not b.any(): continue
        xs.append(((math.log(D) + g[b]) / lnXr).mean()); xs2.append((g[b] / lnXr).mean()); ys.append(S[b].mean()); rows.append((lo, hi, xs[-1], ys[-1]))
    xs, ys, xs2 = map(np.array, (xs, ys, xs2))
    sl, ic = np.polyfit(xs, ys, 1)
    delta = float(np.mean(ys * lnXr - xs * lnXr))
    print(f" ring {ring}: slope {sl:.3f} icpt {ic:+.3f} rms {np.sqrt(np.mean((ys - xs) ** 2)):.3f}  mean S/pred {np.mean(ys / xs):.3f} delta=<S lnXr - lnC> {delta:+.2f} | no-lnD rms {np.sqrt(np.mean((ys - xs2) ** 2)):.3f}")
    if ring == 0:
        for lo, hi, x, y in rows: print(f"     [{lo:3d},{hi:3d}) pred {x:6.3f}  S_p {y:6.3f}")
