"""Structure factor of prime-ideal points on the rank-2 torus: S(m) = |sum_x e^{-2 pi i m.x}|^2 / N from the M x M histogram.
S = 1 for Poisson points; S << 1 at small |m| = hyperuniform; isolated large S = Bragg-like peaks.
Compares primes with the matched sieve models; prints radial profile (log bins in |m|), the largest peaks and whether they stand out from the model."""
import json, math, os, sys
import numpy as np

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", os.environ.get("CTDIR", "ct10"))
field = sys.argv[1]; E = sys.argv[2]; ring = int(sys.argv[3]) if len(sys.argv) > 3 else 0
stem = os.path.join(OUT, f"hist_CT{field}_{E}")
meta = json.load(open(stem + ".json")); M = meta["m"]; rings = meta["rings"]; zs = meta["z"]; sets = 1 + len(zs)
names = ["primes"] + [f"z{z}" for z in zs]
raw = np.memmap(stem + ".bin", dtype="<u4", mode="r").reshape(rings + 1, sets, M, M)
freq = np.fft.fftfreq(M, 1.0 / M)
mm = np.hypot(*np.meshgrid(freq, freq, indexing="ij"))
edges = np.unique(np.round(np.geomspace(1, M / 2, 22)).astype(int))
print(f"field {field} X={E} ring {ring}: structure factor S(|m|) = |F|^2/N  (Poisson = 1)")
S = {}
for s, n in enumerate(names):
    H = np.asarray(raw[ring, s], dtype=np.float64)
    N = H.sum()
    F = np.fft.fft2(H)
    S[n] = (np.abs(F) ** 2 / N, N)
print("  |m| range      " + "".join(f"{n:>10}" for n in names))
for lo, hi in zip(edges[:-1], edges[1:]):
    sel = (mm >= lo) & (mm < hi) & (mm > 0)
    print(f"  [{lo:4d},{hi:4d})   " + "".join(f"{S[n][0][sel].mean():10.3f}" for n in names))
print("\nlargest peaks (m1, m2, S) for primes and for the z2154 model, with the mean S in the same annulus:")
for n in ("primes", names[-1]):
    A = S[n][0].copy(); A[0, 0] = 0
    idx = np.dstack(np.unravel_index(np.argsort(A.ravel())[::-1][:6], A.shape))[0]
    ann = lambda r: A[(mm >= r * 0.8) & (mm <= r * 1.25)].mean()
    print(f"  {n}: " + ", ".join(f"({int(freq[i])},{int(freq[j])}): {A[i, j]:.2f} (mean {ann(mm[i, j]):.2f})" for i, j in idx))
# distribution check: is the max over annuli consistent with exponential tails (Poisson-like speckle)?
for n in ("primes", names[-1]):
    A = S[n][0]
    sel = (mm > 20) & (mm < M / 2)
    v = A[sel]
    print(f"  {n}: S at 20<|m|<M/2: mean {v.mean():.3f}, max/mean {v.max() / v.mean():.1f} (exponential speckle expects ~ ln(#modes) = {math.log(v.size):.1f})")
