"""Parameters for the real cyclic quartic field of prime conductor p (p = 1 mod 8) using the integral basis (1, eta0, eta1, eta2) of Gauss periods.
Z[theta] is never maximal for these fields (only Q(zeta16)+ is monogenic), so quartictorus --params takes the 4x4 basis-embedding matrix W[i][k] = w_k^(i) instead.
Units: brute-force box search; lattice of (doubled) log vectors reduced by integer HNF.  Usage: python quartic_params_period.py p [M] > out/params_q_<p>.json"""
import json, sys, math
import numpy as np
p = int(sys.argv[1]); M = int(sys.argv[2]) if len(sys.argv) > 2 else 12
def primroot(p):
    for g in range(2, p):
        if all(pow(g, (p - 1) // q, p) != 1 for q in range(2, p) if (p - 1) % q == 0 and all(q % r for r in range(2, q))): return g
g = primroot(p); n = (p - 1) // 4
H = sorted(pow(g, 4 * j, p) for j in range(n))
eta = np.array([sum(np.cos(2 * np.pi * (pow(g, k, p) * h) / p) for h in H) for k in range(4)])
W = np.array([[1.0, eta[i], eta[(i + 1) % 4], eta[(i + 2) % 4]] for i in range(4)])  # basis w=(1, eta0, eta1, eta2); conj i shifts the index
# basis element k at embedding i: w_k^(i) ; eta_j^(i) = eta[(j+i) % 4]
W = np.array([[1.0, eta[(0 + i) % 4], eta[(1 + i) % 4], eta[(2 + i) % 4]] for i in range(4)])
disc = abs(np.linalg.det(W)) ** 2
assert abs(disc - p ** 3) < 1e-3 * p ** 3, (disc, p ** 3)
rng = np.arange(-M, M + 1)
A, B, C = np.meshgrid(rng, rng, rng, indexing="ij")
vecs = []
for d in rng:
    x = [A * W[i, 0] + B * W[i, 1] + C * W[i, 2] + d * W[i, 3] for i in range(4)]
    N = x[0] * x[1] * x[2] * x[3]
    ok = np.abs(np.abs(N) - 1) < 1e-6
    for idx in zip(*np.nonzero(ok)):
        lv = np.log([abs(x[i][idx]) for i in range(4)])
        if np.linalg.norm(lv) > 1e-9: vecs.append(lv[:3])
assert vecs, "no units"
vecs = np.array(vecs); vecs = vecs[np.argsort(np.linalg.norm(vecs, axis=1))]
sel = []
for v in vecs:
    t = sel + [v]
    if len(sel) < 3 and np.linalg.matrix_rank(np.array(t), tol=1e-6) == len(t): sel = t
    if len(sel) == 3: break
B0 = np.array(sel).T; Bi = np.linalg.inv(B0)
coords = [Bi @ v for v in vecs[:3000]]
Dn = next(k for k in range(1, 2000) if all(abs(cc * k - round(cc * k)) < 1e-5 for co in coords for cc in co))
gens = [[int(round(cc * Dn)) for cc in co] for co in coords] + [[Dn, 0, 0], [0, Dn, 0], [0, 0, Dn]]
def hnf(vs, n):
    vs = [list(v) for v in vs]; basis = []
    for col in range(n):
        while True:
            nz = [v for v in vs if v[col] != 0]
            if len(nz) <= 1: break
            pv = min(nz, key=lambda v: abs(v[col]))
            for v in vs:
                if v is not pv and v[col] != 0:
                    t = v[col] // pv[col]
                    for k in range(n): v[k] -= t * pv[k]
        nz = [v for v in vs if v[col] != 0]
        basis.append(nz[0]); vs = [v for v in vs if v is not nz[0]]
    return basis
HB = hnf(gens, 3)
nb = [B0 @ (np.array(r) / Dn) for r in HB]
L = [[2 * v[0], 2 * v[1], 2 * v[2], -2 * (v[0] + v[1] + v[2])] for v in nb]
reg = abs(np.linalg.det(np.array(nb)))
# the ramified prime generator is Galois-symmetric and lands exactly on a cell boundary (see ideas.md Q2), so it is excluded: ram_roots = 0
print(json.dumps({"label": str(p), "conductor": p, "disc": p ** 3, "W": W.flatten().tolist(), "l1": L[0], "l2": L[1], "l3": L[2], "regulator": reg,
                  "split_residues": H, "ram_roots": 0, "units_found": len(vecs), "denominator": Dn}))
