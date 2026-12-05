"""Layout tester: prime indicator on different lattice layouts of 1..N; structure-factor peaks vs sieve-matched null.
Usage: python layout_test.py [N=400000] [seed]"""
import math, sys, time
import numpy as np

N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 400000
rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1)

def sieve(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return s
isp = sieve(N)

def square_spiral(N):
    X = np.empty(N, dtype=np.int64); Y = np.empty(N, dtype=np.int64)
    x = y = 0; dx, dy = 1, 0; steps, run, turns = 0, 1, 0
    for i in range(N):
        X[i] = x; Y[i] = y
        x += dx; y += dy; steps += 1
        if steps == run:
            dx, dy = -dy, dx; steps = 0; turns += 1
            if turns % 2 == 0: run += 1
    return [X, Y]

def hex_spiral(N):
    dirs = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
    X = [0]; Y = [0]; k = 1
    while len(X) < N:
        x, y = 0, -k; cells = [(x, y)]
        for d in dirs:
            for _ in range(k):
                x += d[0]; y += d[1]; cells.append((x, y))
        for c in cells[:-1]:
            X.append(c[0]); Y.append(c[1])
        k += 1
    return [np.array(X[:N], dtype=np.int64), np.array(Y[:N], dtype=np.int64)]

def triangle(N):
    n = np.arange(N); i = np.floor((np.sqrt(8 * n + 1) - 1) / 2).astype(np.int64)
    j = n - i * (i + 1) // 2
    return [j, i]

def rowmajor(N):
    W = int(math.isqrt(N)) + 1
    n = np.arange(N); return [n % W, n // W]

def shells3d(N):
    X = []; Y = []; Z = []
    X.append(0); Y.append(0); Z.append(0); s = 1
    while len(X) < N:
        for z in range(-s, s + 1):
            if abs(z) == s:
                for y in range(-s, s + 1):
                    xs = range(-s, s + 1) if (y + s) % 2 == 0 else range(s, -s - 1, -1)
                    for x in xs: X.append(x); Y.append(y); Z.append(z)
            else:  # ring around the border of the layer, clockwise
                ring = [(x, -s) for x in range(-s, s + 1)] + [(s, y) for y in range(-s + 1, s + 1)] + \
                       [(x, s) for x in range(s - 1, -s - 1, -1)] + [(-s, y) for y in range(s - 1, -s, -1)]
                for x, y in ring: X.append(x); Y.append(y); Z.append(z)
        s += 1
    return [np.array(X[:N], dtype=np.int64), np.array(Y[:N], dtype=np.int64), np.array(Z[:N], dtype=np.int64)]

layouts = {"square spiral": square_spiral(N), "hex spiral": hex_spiral(N), "triangle": triangle(N), "row-major": rowmajor(N), "3D shells": shells3d(N)}
perm = rng.permutation(N)
layouts["RANDOM permutation (control)"] = [c[perm] for c in layouts["square spiral"]]

n_arr = np.arange(1, N + 1, dtype=np.float64)
inv_ln = 1.0 / np.log(np.maximum(n_arr, 2.0))
primes_small = np.nonzero(sieve(1000))[0]
P = isp[1:N + 1].astype(np.float64)

def residual(Z):
    cop = np.ones(N + 1, dtype=bool)
    for q in primes_small[primes_small <= Z]:
        cop[q::q] = False
    S = cop[1:N + 1].astype(np.float64)
    S[0] = 1.0
    S = np.where(P > 0, 1.0, S)         # primes <= Z stay in the set (they are primes); null treats them as members
    c = P.sum() / float((S * inv_ln).sum())
    E = np.minimum(c * inv_ln, 1.0) * S
    r = P - E
    var = float((E * (1 - E)).sum())
    return r, var

def spectrum(coords, r):
    pts = [c - c.min() for c in coords]
    shape = tuple(int(c.max()) + 1 for c in pts)
    grid = np.zeros(shape)
    np.add.at(grid, tuple(pts), r)
    F = np.fft.fftn(grid)
    return (np.abs(F) ** 2), int(np.prod(shape))

print(f"N={N}, primes={int(P.sum())}.  T(k)=|F(k)|^2/var ~ Exp(1) under the null; columns: max T | #k with T>20 | #k with T>12 | (grid cells) | expected counts at null: >20: M e^-20, >12: M e^-12")
for Z in (7, 31, 101, 400):
    r, var = residual(Z)
    print(f"\n--- null sieved by all primes <= {Z}  (residual power sum r^2 / var = {float((r**2).sum()) / var:.3f}; ~1 if null is exact)")
    for name, coords in layouts.items():
        T, M = spectrum(coords, r)
        T = T / var
        T.flat[0] = 0
        print(f"  {name:30s} max T {T.max():10.1f}   >20: {int((T > 20).sum()):6d}   >12: {int((T > 12).sum()):7d}   M={M:8d}   null: >20 {M*math.exp(-20):.4f}, >12 {M*math.exp(-12):.1f}")
