"""Test the Rudnick-Waxman conductor model on the cubic unit torus (I0a).
Prediction: for a Hecke character xi_m of the unit-log torus, S_primes(m)/S_poisson = min(1, ln C(m) / ln X_r), with ln C(m) = ln D + sum_i [Re psi(1/4 + i t_i/2) - ln pi],
t_i = 2 pi kappa_i, kappa in H (sum 0) with kappa.l1 = m1, kappa.l2 = m2 (l1, l2 = lattice of totally positive units).  (Sign characters, which shift 1/4 to 3/4, are ignored.)
Usage: CTDIR=ctgx python ct_hecke_model.py 621 [ring]"""
import json, math, os, sys
import numpy as np

def digamma(z):
    z = np.asarray(z, dtype=complex); acc = np.zeros_like(z)
    for _ in range(8):  # recurrence psi(z) = psi(z+1) - 1/z until Re z >= 8
        acc -= 1.0 / z; z = z + 1
    z2 = 1.0 / (z * z)
    return acc + np.log(z) - 0.5 / z - z2 * (1/12 - z2 * (1/120 - z2 * (1/252 - z2 / 240)))
ROOT = os.path.dirname(os.path.abspath(__file__))
sub = os.environ.get("CTDIR", "ct10"); field = sys.argv[1]; ring = int(sys.argv[2]) if len(sys.argv) > 2 else 0
stem = os.path.join(ROOT, "out", sub, f"hist_CT{field}_1e10")
meta = json.load(open(stem + ".json")); M = meta["m"]; rings = meta["rings"]; zs = meta["z"]; sets = 1 + len(zs)
cands = [f"params_gen_{field}.json", f"params_{field}.json"]
pj = next((json.load(open(os.path.join(ROOT, "out", c))) for c in cands if os.path.exists(os.path.join(ROOT, "out", c))), None)
if pj is None:  # fields 7 and 9 are hard coded in the Rust code: build lattice from their units
    t = 2 * np.cos(2 * np.pi * np.array([1, 2, 3 if field == "7" else 4]) / (7 if field == "7" else 9))
    u1, u2 = ([0, 1, 0], [1, 1, 0]) if field == "7" else ([0, 1, 0], [-2, 0, 1])
    lg = lambda u: 2 * np.log(np.abs(u[0] + u[1] * t + u[2] * t * t))
    pj = {"l1": lg(u1), "l2": lg(u2), "disc": meta["disc"]}
l1 = np.array(pj["l1"], float); l2 = np.array(pj["l2"], float); D = float(meta["disc"])
raw = np.memmap(stem + ".bin", dtype="<u4", mode="r").reshape(rings + 1, sets, M, M)
freq = np.fft.fftfreq(M, 1.0 / M)
m1, m2 = np.meshgrid(freq, freq, indexing="ij")
A = np.array([l1, l2, [1.0, 1.0, 1.0]])
kap = np.linalg.solve(A, np.stack([m1.ravel(), m2.ravel(), np.zeros(M * M)]))  # 3 x M^2
t = 2 * np.pi * kap
lnC = math.log(D) + (digamma(0.25 + 0.5j * t).real - math.log(math.pi)).sum(axis=0)
lnC = lnC.reshape(M, M)
lnXr = math.log(1e10) - (ring + 0.5) * math.log(2)
pred = np.minimum(1.0, lnC / lnXr)
S = []
for s in range(sets):
    H = np.asarray(raw[ring, s], dtype=np.float64); N = H.sum()
    S.append(np.abs(np.fft.fft2(H)) ** 2 / N)
mm = np.hypot(m1, m2)
edges = np.unique(np.round(np.geomspace(1, M / 2, 24)).astype(int))
print(f"field {field} D={D:.0f} ring {ring} ln X_r={lnXr:.2f}; columns: S_primes, S_z{zs[-1]}, ratio, predicted min(1,lnC/lnX), mean lnC")
rows = []
for lo, hi in zip(edges[:-1], edges[1:]):
    sel = (mm >= lo) & (mm < hi) & (mm > 0)
    sp, sz, pr = S[0][sel].mean(), S[-1][sel].mean(), pred[sel].mean()
    rows.append((lo, hi, sp, sz, sp / sz, pr, lnC[sel].mean()))
    print(f"  [{lo:4d},{hi:4d})  {sp:7.3f} {sz:7.3f}  {sp / sz:6.3f}  {pr:6.3f}  {lnC[sel].mean():6.2f}")
sel = (mm > 0) & (mm < M / 2)
r = np.corrcoef(np.log(S[0][sel] / S[-1][sel].mean() + 1e-12), np.log(pred[sel]))[0, 1]
print("mode-level: corr(ln S_primes, ln pred) =", round(float(r), 3))
