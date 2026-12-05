"""Neighbour-conditional primality test on the unit torus.

Input: out/<CTDIR>/hist_CT<field>_<X>.bin/.json written by cubictorus --raw-last (set 0 = prime-norm points P, last set = RAW z-rough
candidates R, unthinned; primes are a subset of R).  For every rough candidate we ask: does the primality of that candidate
depend on the primality of the OTHER rough candidates in a w x w window around it (leave-one-out)?
  g = (primes among others in window) - p * (candidates among others in window),  x = 1 if candidate is prime.
Under independent thinning of R (the sieve null) corr(x, g) = 0.  R2 = corr^2 is the share of variance of a candidate's primality
explained linearly by the neighbours.  The finite-sample null level is estimated by redrawing P ~ Binomial(R_c, p) cell by cell.
"""
import json, math, os, sys
import numpy as np

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, "out", os.environ.get("CTDIR", "ctraw"))
field = sys.argv[1]; E = sys.argv[2]
NNULL = int(sys.argv[3]) if len(sys.argv) > 3 else 4
stem = os.path.join(OUT, f"hist_CT{field}_{E}")
meta = json.load(open(stem + ".json")); M = meta["m"]; rings = meta["rings"]; sets = 1 + len(meta["z"])
raw = np.fromfile(stem + ".bin", dtype="<u4").reshape(rings + 1, sets, M, M)
rng = np.random.default_rng(12345)

def window_sum(A, w):
    if w == 1: return A.astype(np.float64)
    P = np.pad(A.astype(np.float64), ((0, w), (0, w)), mode="wrap")
    C = np.zeros((M + w + 1, M + w + 1)); C[1:, 1:] = P.cumsum(0).cumsum(1)
    # window anchored so the cell sits inside it (offsets average out over all cells)
    return (C[w:M + w, w:M + w] - C[0:M, w:M + w] - C[w:M + w, 0:M] + C[0:M, 0:M])

def stat(Pc, Rc, p, w):
    WP = window_sum(Pc, w); WR = window_sum(Rc, w)
    g1 = (WP - 1) - p * (WR - 1)      # for a prime candidate: others' excess
    g0 = WP - p * (WR - 1)            # for a composite candidate
    Pf = Pc.astype(np.float64); Cf = Rc.astype(np.float64) - Pf
    N = Rc.sum()
    Eg = (Pf * g1 + Cf * g0).sum() / N
    Eg2 = (Pf * g1**2 + Cf * g0**2).sum() / N
    Exg = (Pf * g1).sum() / N
    cov = Exg - p * Eg; vg = Eg2 - Eg**2
    return cov / math.sqrt(vg * p * (1 - p)), cov / vg, math.sqrt(vg)

print(f"field {field} X={E} M={M}  (R = raw z-rough candidates, set {sets-1}); corr(x, neighbour excess) by window w (cells); null = redrawn Binomial thinning")
print(" ring     p       w   cand/win   corr       null corr (mean+-sd)   excess/sd   beta")
res = []
for r in range(min(rings, 3)):
    Pc = raw[r, 0]; Rc = raw[r, sets - 1]
    assert (Pc <= Rc).all(), "primes not a subset of raw candidates"
    p = Pc.sum() / Rc.sum()
    for w in (1, 2, 4, 8, 16, 32, 64):
        c, beta, sg = stat(Pc, Rc, p, w)
        nulls = [stat(rng.binomial(Rc, p).astype(np.float64), Rc, p, w)[0] for _ in range(NNULL)]
        mu, sd = np.mean(nulls), np.std(nulls, ddof=1)
        print(f"  {r}   {p:.4f}  {w:3d}  {Rc.mean() * w * w:9.0f}  {c:+.5f}   {mu:+.5f}+-{sd:.5f}   {(c - mu) / sd:+7.1f}   {beta:+.2e}")
        res.append({"ring": r, "p": p, "w": w, "corr": c, "null_mu": mu, "null_sd": sd, "beta": beta})
json.dump(res, open(os.path.join(OUT, f"cond_{field}_{E}.json"), "w"))
