"""Predict y_primes(K) = (Var/mean) ln X_r in K x K boxes from the conductor model: y = (1/K^2) sum_{m != 0} sinc^2(pi m1/K) sinc^2(pi m2/K) min(ln X_r, ln C(m)).
Usage: python ct_hecke_yK.py 621 ctgx  K1 K2 ..."""
import json, math, os, sys
import numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ct_hecke_summary.py")).read().split('print("dir field')[0])
field, sub = sys.argv[1], sys.argv[2]; Ks = [float(k) for k in sys.argv[3:]]
meta = json.load(open(os.path.join(ROOT, "out", sub, f"hist_CT{field}_1e10.json")))
pj = lattice(field, meta); l1 = np.array(pj["l1"], float); l2 = np.array(pj["l2"], float); D = float(meta["disc"])
A = np.array([l1, l2, [1.0, 1, 1]]); Ainv = np.linalg.inv(A)
lnXr = math.log(1e10) - 0.5 * math.log(2)
L = int(os.environ.get("LMAX", 3000)); m = np.arange(-L, L + 1)
acc = {K: 0.0 for K in Ks}; wsum = {K: 0.0 for K in Ks}; edge = {K: [] for K in Ks}
sk = {K: np.sinc(m / K) ** 2 for K in Ks}   # np.sinc(x) = sin(pi x)/(pi x)
for i0 in range(0, len(m), 200):
    mi = m[i0:i0 + 200]
    m1, m2 = np.meshgrid(mi, m, indexing="ij")
    kap = np.einsum("ab,bn->an", Ainv[:, :2], np.stack([m1.ravel(), m2.ravel()]))
    g = (digamma(0.25 + 1j * np.pi * kap).real - math.log(math.pi)).sum(axis=0) + math.log(D)
    f = np.minimum(g, lnXr).reshape(m1.shape); zero = (m1 == 0) & (m2 == 0); f[zero] = 0
    rim = (np.maximum(abs(m1), abs(m2)) > 0.9 * L)
    for K in Ks:
        w = np.outer(sk[K][i0:i0 + 200], sk[K]); w[zero] = 0
        acc[K] += float((w * f).sum()); wsum[K] += float(w.sum())
        if rim.any(): edge[K].append((float(f[rim].mean()), 0))
frm = float(np.mean([e[0] for e in edge[Ks[0]]]))
print(f"field {field} D={D:.0f} R={meta['regulator']:.2f}  ln X_r={lnXr:.2f}   (tail beyond |m|>{L} filled with rim value {frm:.1f})")
print("      K   y_pred   (captured weight)")
for K in Ks:
    miss = K * K - wsum[K] - 1.0 * 0  # weight of all m != 0 is K^2 - 1 (m = 0 has weight 1)
    y = (acc[K] + (K * K - 1 - wsum[K]) * frm) / K / K
    print(f"{K:7.1f} {y:8.2f}   ({wsum[K] / (K * K - 1):.3f})")
