"""Which feature of the class group sets the constant c = kappa + ln Q?

Per field: c_f from the 2 ln K + ln Q fit (slope fixed at 2). Class number h from reduced binary quadratic forms; number of
real class characters r = 2^(t-1) (genus theory; t = number of distinct primes dividing D); complex characters = h - r.
Hypotheses for c_f, with the class-number-1 fields (h = r = 1) as the anchor:
  M0: c = c1                                   (no class-group effect)
  M1: c = c1 - d * ln h
  M2: c = c1 - delta * (h - r) / h             (only complex characters shift the constant)
  M3: c = c1 - d * (h - 1) / h                 (all non-trivial characters)
Weighted least squares with each field's SE inflated by 0.1 in quadrature (the field-to-field scatter seen at h = 1).
Uses slope2_{E}.json (class number 1) and slope2_{E}_all.json (everything) if present.
"""

import json
import math
import os
import sys
from math import gcd

import numpy as np

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "gpu")
E = sys.argv[1] if len(sys.argv) > 1 else "1e11"
W = {-4: 4, -3: 6}


def class_number(D):
    h = 0
    a = 1
    while 3 * a * a <= -D:
        for b in range(-a + 1, a + 1):
            if (b * b - D) % (4 * a):
                continue
            c = (b * b - D) // (4 * a)
            if c < a or gcd(gcd(a, abs(b)), c) != 1:
                continue
            if c == a and b < 0:
                continue
            h += 1
        a += 1
    return h


def nprimes(n):
    out, p = 0, 2
    while p * p <= n:
        if n % p == 0:
            out += 1
            while n % p == 0:
                n //= p
        p += 1
    return out + (1 if n > 1 else 0)


rows = json.load(open(os.path.join(OUT, f"slope2_{E}_all.json")))
fields = sorted({r["D"] for r in rows}, key=lambda d: -d)
recs = []
for d in fields:
    ks = np.array([r["kappa2"] for r in rows if r["D"] == d and r["set"] == "primes"])
    w = W.get(d, 2)
    h = 1 if d in (-3, -4) else class_number(d)
    t = nprimes(abs(d)) if d % 4 != 0 else nprimes(abs(d))  # distinct primes dividing D
    r = 2 ** (t - 1) if d not in (-3, -4) else 1
    lnq = math.log(abs(d) * (w / 2) ** 2)
    c = float(ks.mean()) + lnq
    se = float(ks.std(ddof=1) / math.sqrt(len(ks)))
    recs.append({"D": d, "h": h, "r": r, "c": c, "se": se})
print("   D    h  real  complex      c     +-SE")
for x in recs:
    print(f"{x['D']:5d} {x['h']:4d} {x['r']:4d} {x['h'] - x['r']:6d}   {x['c']:7.3f}  {x['se']:.3f}")

h = np.array([x["h"] for x in recs], float)
r = np.array([x["r"] for x in recs], float)
y = np.array([x["c"] for x in recs])
e = np.hypot([x["se"] for x in recs], 0.1)
w8 = 1 / e**2
is1 = h == 1
c1 = float(np.average(y[is1], weights=w8[is1]))


def fit(feature, name):
    if np.allclose(feature, 0):
        chi = float((((y - c1) / e) ** 2).sum())
        print(f"{name:34s}: no free parameter, chi2 = {chi:6.1f} / {len(y)}")
        return
    # c = c0 - d * feature, c0 free (anchored by the h = 1 fields)
    A = np.vstack([np.ones_like(y), -feature]).T
    cov = np.linalg.inv(A.T @ (w8[:, None] * A))
    coef = cov @ A.T @ (w8 * y)
    chi = float((((y - A @ coef) / e) ** 2).sum())
    print(f"{name:34s}: c0 = {coef[0]:.3f}, d = {coef[1]:+.3f} +- {math.sqrt(cov[1, 1]):.3f}, chi2 = {chi:6.1f} / {len(y) - 2}")


print(f"\nAnchor c1 (h = 1 fields) = {c1:.3f}")
fit(np.zeros_like(h), "M0 no class-group effect")
fit(np.log(h), "M1 d ln h")
fit((h - r) / h, "M2 d (h - r)/h  [complex only]")
fit((h - 1) / h, "M3 d (h - 1)/h  [all non-trivial]")
fit(np.log(h / r), "M4 d ln(h / r)")
json.dump(recs, open(os.path.join(OUT, f"cnh_model_{E}.json"), "w"), indent=1)
