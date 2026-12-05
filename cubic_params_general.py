"""Parameters for a general totally real cubic field Q(theta), f = x^3 + a x^2 + b x + c (Z[theta] must be the maximal order).
Units are found by brute-force search in Z[theta] (box |coef| <= M); the unit lattice is the lattice spanned by their log vectors.
Usage: python cubic_params_general.py a b c [M]  > out/params_gen_<D>.json   (the exact count check in cubictorus --check validates lattice and class number)"""
import json, math, sys
from math import gcd
import numpy as np

a, b, c = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
M = int(sys.argv[4]) if len(sys.argv) > 4 else 80
disc = int(18 * a * b * c - 4 * a**3 * c + a**2 * b**2 - 4 * b**3 - 27 * c**2)
roots = np.sort(np.roots([1, a, b, c]).real)
assert disc > 0 and np.all(np.abs(np.roots([1, a, b, c]).imag) < 1e-9), "not totally real"
th = roots
rng = np.arange(-M, M + 1)
vecs = []
for i in rng:
    for j in rng:
        k = rng
        x = [i + j * t + k * t * t for t in th]
        N = x[0] * x[1] * x[2]
        ok = np.abs(np.abs(N) - 1) < 1e-6
        for kk in k[ok]:
            e = [abs(i + j * t + kk * t * t) for t in th]
            lv = np.log(e)
            if np.linalg.norm(lv) > 1e-9:
                vecs.append(lv[:2])
assert vecs, "no units found"
vecs = np.array(vecs)
order = np.argsort(np.linalg.norm(vecs, axis=1))
vecs = vecs[order]
b1 = vecs[0]
b2 = next(v for v in vecs if abs(b1[0] * v[1] - b1[1] * v[0]) > 1e-6)
B = np.array([b1, b2]).T
Bi = np.linalg.inv(B)
coords = [Bi @ v for v in vecs[:2000]]
D = None
for k in range(1, 400):
    if all(abs(cc * k - round(cc * k)) < 1e-6 for co in coords for cc in co):
        D = k; break
assert D, "no common denominator"
ints = [[int(round(cc * D)) for cc in co] for co in coords] + [[D, 0], [0, D]]
def hnf2(vs):
    vs = [list(v) for v in vs]
    while sum(1 for v in vs if v[0] != 0) > 1:
        nz = [v for v in vs if v[0] != 0]
        p = min(nz, key=lambda v: abs(v[0]))
        for v in vs:
            if v is not p and v[0] != 0:
                t = v[0] // p[0]
                v[0] -= t * p[0]; v[1] -= t * p[1]
    p = next(v for v in vs if v[0] != 0)
    g2 = 0
    for v in vs:
        if v[0] == 0:
            g2 = gcd(g2, abs(v[1]))
    return p, [0, g2]
r1, r2 = hnf2(ints)
nb1 = B @ (np.array(r1) / D); nb2 = B @ (np.array(r2) / D)
third = lambda v: -(v[0] + v[1])
L1 = [2 * nb1[0], 2 * nb1[1], 2 * third(nb1)]
L2 = [2 * nb2[0], 2 * nb2[1], 2 * third(nb2)]
reg = abs(nb1[0] * nb2[1] - nb1[1] * nb2[0])
print(json.dumps({"q": 0, "disc": disc, "th": list(th), "l1": L1, "l2": L2, "regulator": reg, "poly": [1, a, b, c], "general": True}))
