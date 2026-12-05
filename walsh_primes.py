"""Walsh-Hadamard spectrum of the prime indicator: correlation of primality with EVERY XOR bitmask of the binary digits.
F(m) = sum_n f(n) (-1)^popcount(n & m), n in [LO, 2^K).  Raw spectrum for primes, and a RESIDUAL against the sieve null:
S = integers in the window coprime to all primes <= Z; p_hat = (#primes)/(#S); R(m) = F_P(m) - p_hat * F_S(m); under 'primes are a random
p_hat-thinning of S' Var R(m) = |S| p_hat (1 - p_hat) for every m != 0, so z(m) = R(m)/sd should look standard normal over the 2^K masks."""
import math, sys, time
import numpy as np

K = int(sys.argv[1]) if len(sys.argv) > 1 else 26
Z = int(sys.argv[2]) if len(sys.argv) > 2 else 31
LO = 1 << (K - 1)          # window [2^(K-1), 2^K): top bit set
N = 1 << K

def sieve(n):
    s = np.ones(n, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return s

def fwht(a):
    h = 1
    n = a.size
    while h < n:
        v = a.reshape(-1, 2, h)
        x = v[:, 0, :].copy(); y = v[:, 1, :]
        v[:, 0, :] = x + y
        v[:, 1, :] = x - y   # x - y  uses y before overwrite: compute carefully
        h *= 2
    return a

def fwht(a):  # correct in-place version
    h = 1
    n = a.size
    while h < n:
        v = a.reshape(-1, 2, h)
        x = v[:, 0, :].copy()
        y = v[:, 1, :].copy()
        v[:, 0, :] = x + y
        v[:, 1, :] = x - y
        h *= 2
    return a

t0 = time.time()
isp = sieve(N)
idx = np.arange(N, dtype=np.int64)
P = np.zeros(N, dtype=np.int32); P[LO:] = isp[LO:]
cop = np.ones(N, dtype=bool)
for q in np.nonzero(sieve(Z + 1))[0]:
    cop[::q] = False
S = np.zeros(N, dtype=np.int32); S[LO:] = cop[LO:]
nP, nS = int(P.sum()), int(S.sum())
p_hat = nP / nS
print(f"K={K} window [2^{K-1}, 2^{K}): {nP} primes, {nS} integers coprime to primes <= {Z}, p_hat = {p_hat:.4f}  ({time.time()-t0:.0f}s)")
del idx, isp, cop
# density-corrected null: each integer of S is prime with probability c / ln n (c fixed so the expected total equals the observed prime count)
nn = np.arange(N, dtype=np.float64); nn[:LO] = 2.0
inv_ln = 1.0 / np.log(nn)
c = nP / float((S * inv_ln).sum())
pn = np.minimum(c * inv_ln, 1.0)
Wexp = np.zeros(N, dtype=np.float64); Wexp[LO:] = (S[LO:] * pn[LO:])
var_tot = float((S[LO:] * pn[LO:] * (1 - pn[LO:])).sum())
FP = fwht(P).astype(np.float64)
FS = None
FW = fwht(Wexp)
print(f"transforms done ({time.time()-t0:.0f}s)")

# raw: primes vs a Poisson-like null with the plain density rho = nP / 2^(K-1)
rho = nP / LO
sd_raw = math.sqrt(LO * rho * (1 - rho))
zraw = FP / sd_raw; zraw[0] = 0
# residual vs sieve null
R = FP - FW
sd_res = math.sqrt(var_tot)
zres = R / sd_res; zres[0] = 0

def describe(name, z, topn=12):
    az = np.abs(z)
    print(f"\n== {name}: masks = {z.size}; max|z| = {az.max():.1f}; rms z = {math.sqrt((z**2).mean()):.3f}")
    for thr in (4, 5, 6, 8, 12, 25, 50):
        exp = z.size * math.erfc(thr / math.sqrt(2))
        print(f"   |z| > {thr:>2}: {int((az > thr).sum()):9d}   (Gaussian expectation {exp:.1f})")
    order = np.argsort(-az)[:topn]
    for m in order:
        print(f"   mask {int(m):0{K}b} ({int(m):>9d}) popcount {bin(int(m)).count('1'):2d}   z = {z[m]:+8.1f}")
describe("RAW prime indicator vs plain density", zraw)
describe(f"RESIDUAL vs sieve null (primes <= {Z} removed)", zres)
np.save(f"out/walsh_zres_K{K}_Z{Z}.npy", zres.astype(np.float32))
print(f"\ndone in {time.time()-t0:.0f}s")
