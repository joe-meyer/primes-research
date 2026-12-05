"""Parameters for a totally real quartic Q(theta), f = x^4 + a3 x^3 + a2 x^2 + a1 x + a0 with Z[theta] the maximal order, class number one,
narrow class number one (validated by quartictorus --check).  Units are found by brute force in a coefficient box; the lattice of log vectors (first three
embeddings) is reduced with an integer Hermite normal form.  Also finds the residues mod `conductor` for which p splits completely (and the number of distinct
roots mod ramified primes) so that quartictorus --check can verify the prime-norm count exactly.
Usage: python quartic_params.py a3 a2 a1 a0 conductor [label] [M] > out/params_q_<label>.json"""
import json, math, sys
from math import gcd
import numpy as np
a3, a2, a1, a0, f = [int(v) for v in sys.argv[1:6]]
label = sys.argv[6] if len(sys.argv) > 6 else str(f)
M = int(sys.argv[7]) if len(sys.argv) > 7 else 24
coef = [1, a3, a2, a1, a0]
roots = np.sort(np.roots(coef))
assert np.all(np.abs(roots.imag) < 1e-9), "not totally real"
th = roots.real
# discriminant via resultant-free formula: product of squared root differences (integer)
disc = int(round(np.prod([(th[i] - th[j]) ** 2 for i in range(4) for j in range(i + 1, 4)])))
rng = np.arange(-M, M + 1)
A, B, C = np.meshgrid(rng, rng, rng, indexing="ij")
vecs = []
for d in rng:
    x = [A + B * t + C * t * t + d * t ** 3 for t in th]
    N = x[0] * x[1] * x[2] * x[3]
    ok = np.abs(np.abs(N) - 1) < 1e-6
    for idx in zip(*np.nonzero(ok)):
        e = [abs(x[i][idx]) for i in range(4)]
        lv = np.log(e)
        if np.linalg.norm(lv) > 1e-9:
            vecs.append(lv[:3])
assert vecs, "no units found"
vecs = np.array(vecs); vecs = vecs[np.argsort(np.linalg.norm(vecs, axis=1))]
sel = []
for v in vecs:
    t = sel + [v]
    if len(sel) < 3 and np.linalg.matrix_rank(np.array(t), tol=1e-6) == len(t):
        sel = t
    if len(sel) == 3: break
B0 = np.array(sel).T; Bi = np.linalg.inv(B0)
coords = [Bi @ v for v in vecs[:3000]]
Dn = None
for k in range(1, 2000):
    if all(abs(cc * k - round(cc * k)) < 1e-5 for co in coords for cc in co):
        Dn = k; break
assert Dn, "no common denominator"
gens = [[int(round(cc * Dn)) for cc in co] for co in coords] + [[Dn, 0, 0], [0, Dn, 0], [0, 0, Dn]]
def hnf(vs, n):
    vs = [list(v) for v in vs]; basis = []
    for col in range(n):
        while True:
            nz = [v for v in vs if v[col] != 0]
            if len(nz) <= 1: break
            p = min(nz, key=lambda v: abs(v[col]))
            for v in vs:
                if v is not p and v[col] != 0:
                    t = v[col] // p[col]
                    for k in range(n): v[k] -= t * p[k]
        nz = [v for v in vs if v[col] != 0]
        basis.append(nz[0]); vs = [v for v in vs if v is not nz[0]]
    return basis
HB = hnf(gens, 3)
nb = [B0 @ (np.array(r) / Dn) for r in HB]
fourth = lambda v: -(v[0] + v[1] + v[2])
L = [[2 * v[0], 2 * v[1], 2 * v[2], 2 * fourth(v)] for v in nb]
reg = abs(np.linalg.det(np.array(nb)))
# splitting data
def nroots(p):
    return sum(1 for x in range(p) if (x ** 4 + a3 * x ** 3 + a2 * x ** 2 + a1 * x + a0) % p == 0)
def isprime(n):
    return n > 1 and all(n % q for q in range(2, int(n ** 0.5) + 1))
dprimes = [q for q in range(3, abs(disc) + 1) if abs(disc) % q == 0 and isprime(q)]
split = []
for r in range(1, f):
    if gcd(r, f) != 1: continue
    p = next(q for q in range(r + f * (3 + max(dprimes + [1]) // f + 1), 10 ** 6, f) if isprime(q) and abs(disc) % q != 0)
    if nroots(p) == 4: split.append(r)
ram_roots = sum(len({x for x in range(p) if (x ** 4 + a3 * x ** 3 + a2 * x ** 2 + a1 * x + a0) % p == 0}) for p in dprimes)
print(json.dumps({"label": label, "conductor": f, "disc": abs(disc), "th": list(th), "l1": L[0], "l2": L[1], "l3": L[2], "regulator": reg,
                  "poly": coef, "split_residues": split, "ram_roots": ram_roots, "units_found": len(vecs), "denominator": Dn}))
