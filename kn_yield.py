"""I23: yield of N = k 2^n + 1 (k odd, n in [N0, N0+W)) per candidate and per test, versus sieve depth z and the weight of k.
Usage: python kn_yield.py [nk=300] [n0=1000] [W=2000] [zmax=100000] [procs=4]"""
import json, math, sys, time
import numpy as np
from multiprocessing import Pool
nk = int(sys.argv[1]) if len(sys.argv) > 1 else 300; N0 = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
W = int(sys.argv[3]) if len(sys.argv) > 3 else 2000; ZMAX = int(sys.argv[4]) if len(sys.argv) > 4 else 100000; PROCS = int(sys.argv[5]) if len(sys.argv) > 5 else 4
GAMMA = 0.5772156649015329
def primes_to(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]
def order2(p, fac):
    o = p - 1
    for q in fac:
        while o % q == 0 and pow(2, o // q, p) == 1: o //= q
    return o
def factors(n):
    f = []; d = 2
    while d * d <= n:
        if n % d == 0:
            f.append(d)
            while n % d == 0: n //= d
        d += 1
    if n > 1: f.append(n)
    return f
def test(args):
    k, n = args; N = k * (1 << n) + 1
    return 1 if pow(3, N - 1, N) == 1 else 0
if __name__ == "__main__":
    t0 = time.time(); rng = np.random.default_rng(20261206)
    ks = np.unique(rng.integers(1, 500000, nk * 2) * 2 + 1)[:nk].astype(np.int64); K = len(ks)
    P = primes_to(ZMAX); P = P[P >= 3]
    depth = [100, 1000, 10000, ZMAX]; alive = {z: np.ones((K, W), bool) for z in depth}
    delta_prod = np.ones(K)   # predicted per-n survival: prod (1 - delta_p(k)) over p <= ZMAX
    ns = np.arange(W)
    for idx, p in enumerate(P):
        p = int(p); rr = np.empty(W, np.int64); r = pow(2, N0, p)
        for j in range(W): rr[j] = r; r = (r * 2) % p
        hit = ((ks[:, None] % p) * rr[None, :] + 1) % p == 0
        for z in depth:
            if p <= z: alive[z] &= ~hit
        # predicted delta_p(k): 1/ord if -1/k in <2> mod p, else 0
        o = order2(p, factors(p - 1))
        for a in range(K):
            kk = int(ks[a]) % p
            if kk == 0: continue
            x = (-pow(kk, -1, p)) % p
            if pow(x, o, p) == 1: delta_prod[a] *= 1 - 1.0 / o
        if idx % 2000 == 0: print(f"  sieve prime {p} ({time.time() - t0:.0f}s)", flush=True)
    surv = alive[ZMAX]; cand = [(int(ks[a]), N0 + int(j)) for a, j in zip(*np.nonzero(surv))]
    print(f"K={K} survivors at z=1e5: {len(cand)} of {K * W} ({time.time() - t0:.0f}s); testing...", flush=True)
    with Pool(PROCS) as pool: res = pool.map(test, cand, chunksize=200)
    res = np.array(res, bool); prime = np.zeros((K, W), bool)
    for (k, n), r in zip(cand, res):
        if r: prime[int(np.searchsorted(ks, k)), n - N0] = True
    lnN = (N0 + ns) * math.log(2) + np.log(ks)[:, None]
    out = dict(K=K, W=W, N0=N0, primes=int(prime.sum()), tests=len(cand), seconds=time.time() - t0)
    print(f"primes found {prime.sum()} in {len(cand)} tests ({time.time() - t0:.0f}s)")
    print("P1: z | survivors | primes | expected primes (sum e^g ln z / ln N over survivors) | ratio")
    for z in depth:
        s = alive[z]; exp = float((math.exp(GAMMA) * math.log(z) / lnN)[s].sum()); obs = int(prime.sum())
        print(f"  {z:6d} | {int(s.sum()):7d} | {obs:4d} | {exp:7.1f} | {obs / exp:.3f}  (+-{1 / math.sqrt(max(obs, 1)):.3f})"); out[f"P1_{z}"] = obs / exp
    frac = alive[ZMAX].mean(axis=1); order = np.argsort(delta_prod); terc = np.array_split(order, 3)
    print("P2: tercile of predicted survival (low, mid, high): survivors/candidate | primes/survivor | predicted survival (mean prod)")
    rows = []
    for t in terc:
        sv = alive[ZMAX][t].sum(); pr = prime[t].sum(); rows.append((alive[ZMAX][t].mean(), pr / max(sv, 1), delta_prod[t].mean(), int(pr)))
        print(f"  survivors/cand {rows[-1][0]:.4f} | primes/survivor {rows[-1][1]:.5f} | predicted {rows[-1][2]:.4f} | primes {rows[-1][3]}")
    print(f"  top/bottom: per candidate {rows[2][0] / rows[0][0]:.2f} (predicted {rows[2][2] / rows[0][2]:.2f}); per test {rows[2][1] / rows[0][1]:.2f}")
    from itertools import count
    rk = lambda v: np.argsort(np.argsort(v)); rho = np.corrcoef(rk(delta_prod), rk(frac))[0, 1]
    print(f"P3: Spearman(predicted survival, observed survival fraction) = {rho:.3f}")
    out.update(P2_cand=rows[2][0] / rows[0][0], P2_pred=rows[2][2] / rows[0][2], P2_test=rows[2][1] / rows[0][1], P3=float(rho))
    json.dump(out, open("out/kn_yield.json", "w"))
