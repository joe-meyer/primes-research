import math
from fractions import Fraction
import numpy as np
def sieve(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return s
S = sieve(20000); primes = np.nonzero(S)[0]; pi = np.cumsum(S)
isp = lambda m: 0 <= m < len(S) and bool(S[m])
nn = np.arange(1, 1001); P = primes[:1000].astype(float)
train = nn <= 20; test = nn > 20
def nearest_prime(x):
    m = int(round(x))
    if m < 2: return 2
    if m >= len(S) - 1: return None
    d = 0
    while True:
        if isp(m - d): return m - d
        if isp(m + d): return m + d
        d += 1
# models: function n -> real prediction
models = {}
# exact interpolation (degree 19)
xs = list(range(1, 21)); c = [Fraction(int(y)) for y in primes[:20]]
for j in range(1, 20):
    for i in range(19, j - 1, -1):
        c[i] = (c[i] - c[i - 1]) / (xs[i] - xs[i - j])
def interp(x):
    r = c[19]
    for k in range(18, -1, -1): r = r * (x - xs[k]) + c[k]
    return r
models["interpolation deg 19 (exact on 1..20)"] = lambda n: float(interp(int(n)))
for d in (2, 3, 5):
    co = np.polyfit(nn[train], P[train], d)
    models[f"least-squares poly deg {d} (fit on 1..20)"] = (lambda co: lambda n: float(np.polyval(co, n)))(co)
a = float(np.sum(P[train] * nn[train] * np.log(nn[train] + 1e-9)) / np.sum((nn[train] * np.log(nn[train] + 1e-9)) ** 2))
models[f"n ln n x {a:.3f} (1 fitted scale)"] = lambda n: a * n * math.log(max(n, 2))
models["Cipolla n(ln n + ln ln n - 1)"] = lambda n: n * (math.log(n) + math.log(math.log(n)) - 1) if n > 2 else 3.0
def Ei(t):
    g = 0.5772156649015329; s = 0.0; term = 1.0
    for k in range(1, 200):
        term *= t / k; s += term / k
    return g + math.log(t) + s
def li(x): return Ei(math.log(x))
def li_inv(nv):
    x = max(nv * math.log(max(nv, 2)), 3.0)
    for _ in range(60):
        x -= (li(x) - nv) * math.log(x)
    return x
models["inverse logarithmic integral li^-1(n)"] = lambda n: li_inv(n) if n > 2 else 2.0
# AR(3) one-step from the TRUE previous 3 primes, fit on first 20
k = 3
Xtr = np.array([[primes[i - j - 1] for j in range(k)] for i in range(k, 20)], float); ytr = primes[k:20].astype(float)
w = np.linalg.lstsq(Xtr, ytr, rcond=None)[0]
models["AR(3) one-step (true previous primes)"] = lambda n: float(sum(w[j] * primes[n - 2 - j] for j in range(k)))
print(f"{'model':46s} {'exact':>6s} {'prime-out':>9s} {'med |rel err|':>13s} {'med |idx err|':>13s}   | snapped to nearest prime: {'exact':>6s} {'med |idx err|':>13s}")
for name, f in models.items():
    ex = pr = 0; rel = []; idx = []; sex = 0; sidx = []
    for n in range(21, 1001):
        try: v = f(n)
        except OverflowError: v = float('inf')
        if not math.isfinite(v) or v > 1e12:
            rel.append(float('inf')); idx.append(float('inf')); sidx.append(float('inf')); continue
        m = int(round(v)); ex += (m == primes[n - 1]); pr += (isp(m) if m < len(S) else 0)
        rel.append(abs(v - primes[n - 1]) / primes[n - 1]); idx.append(abs((pi[min(max(m, 0), len(S) - 1)] - n)))
        q = nearest_prime(v)
        if q is None: sidx.append(float('inf'))
        else: sex += (q == primes[n - 1]); sidx.append(abs(int(pi[q]) - n))
    print(f"{name:46s} {ex:6d} {pr:9d} {np.median(rel):13.3g} {np.median(idx):13.3g}   |                       {sex:6d} {np.median(sidx):13.3g}")
print("\n(scored on n=21..1000, 980 primes.  exact = rounded output equals p_n;  prime-out = rounded output is prime;  idx err = |pi(output) - n|)")
