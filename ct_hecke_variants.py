"""Do the D and R terms matter? Pooled rms of binned S_primes(m) - prediction for variants of the conductor (ring 0, |m| >= 8, all fields).
A full: ln D + sum_i [Re psi(1/4+i t_i/2) - ln pi];  B: A without ln D;  C: no R (ln D + 3 ln|m|, free additive constant fitted once on all fields);
E: per-field linear fit a + b ln|m| (2 free parameters per field, benchmark)."""
import json, math, os, sys
import numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ct_hecke_summary.py")).read().split('print("dir field')[0])
fields = [("ct10", f) for f in "7 9 13 19 37 79 97".split()] + [("ctg", f) for f in "148 316 321 404 469 473 564 785".split()] + [("ctgx", "621")]
data = []
for sub, field in fields:
    stem = os.path.join(ROOT, "out", sub, f"hist_CT{field}_1e10")
    meta = json.load(open(stem + ".json")); M = meta["m"]; rings = meta["rings"]; sets = 1 + len(meta["z"])
    pj = lattice(field, meta); l1 = np.array(pj["l1"], float); l2 = np.array(pj["l2"], float); D = float(meta["disc"])
    raw = np.memmap(stem + ".bin", dtype="<u4", mode="r").reshape(rings + 1, sets, M, M)
    freq = np.fft.fftfreq(M, 1.0 / M); m1, m2 = np.meshgrid(freq, freq, indexing="ij")
    kap = np.linalg.solve(np.array([l1, l2, [1.0, 1, 1]]), np.stack([m1.ravel(), m2.ravel(), np.zeros(M * M)]))
    g = (digamma(0.25 + 1j * np.pi * kap).real - math.log(math.pi)).sum(axis=0).reshape(M, M)
    mm = np.hypot(m1, m2)
    H = np.asarray(raw[0, 0], dtype=np.float64); S = np.abs(np.fft.fft2(H)) ** 2 / H.sum()
    edges = np.unique(np.round(np.geomspace(8, M / 2, 30)).astype(int))
    lnXr = math.log(1e10) - 0.5 * math.log(2)
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        b = (mm >= lo) & (mm < hi)
        rows.append((S[b].mean(), g[b].mean(), np.log(mm[b]).mean()))
    data.append((field, D, lnXr, np.array(rows)))
def rms(fn):
    r = []
    for field, D, lnXr, a in data:
        r.append(np.mean((a[:, 0] - fn(D, lnXr, a)) ** 2))
    return math.sqrt(np.mean(r)), [math.sqrt(x) for x in r]
A = lambda D, L, a: (math.log(D) + a[:, 1]) / L
B = lambda D, L, a: a[:, 1] / L
# C: ln D + 3 ln|m| + c, c fitted once (least squares over all fields)
num = sum(np.sum((a[:, 0] * L - math.log(D) - 3 * a[:, 2])) for _, D, L, a in data); den = sum(len(a) for *_, a in data); c = num / den
C = lambda D, L, a: (math.log(D) + 3 * a[:, 2] + c) / L
def E(D, L, a):
    sl, ic = np.polyfit(a[:, 2], a[:, 0], 1); return sl * a[:, 2] + ic
for name, fn in (("A full conductor (0 free params)", A), ("B drop ln D", B), (f"C no R: ln D + 3 ln|m| + {c:.2f}", C), ("E per-field a+b ln|m| (2 params/field)", E)):
    t, per = rms(fn)
    print(f"{name:42s} pooled rms {t:.4f}   worst field {max(per):.3f}")
