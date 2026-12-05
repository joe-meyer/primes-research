"""Gaussian-prime angles in independent dyadic norm rings, with a sieve level matched across scales.

For X and z = round(X^(1/3)) (so u = ln X / ln z = 3 at every scale):
  rings R_j = (X / 2^(j+1), X / 2^j], j = 0..NR-1, each an independent realization.
In every ring, for arcs of length 2*pi/K (K arcs around the circle):
  Var/mean of the arc count for the primes and for the Granville model (z-rough visible lattice
  points kept independently with probability primes/candidates per radius bin), plus the ring's
  independent-selection floor 1 - sum p^2 / sum p over its candidates.
Writes out/gaussian_rings_1e{e}.json.
"""

import json
import math
import os
import sys
import time

import numpy as np
from numba import njit

from experiments import odd_window_mask, simple_sieve
from gaussian_angles import NBINS, gcd, scan_counts, to_phi

X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**9
Z = int(round(X ** (1 / 3)))
NR = int(sys.argv[2]) if len(sys.argv) > 2 else 6
KS = np.unique(np.round(np.logspace(1, 6, 26)).astype(np.int64))
NPOS = 200_000
SEED = 9090
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", f"gaussian_rings_1e{round(math.log10(X))}.json")


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


@njit(cache=True)
def collect_with_norm(X, mask, prob, nbins, seed, th_out, n_out):
    """Visible lattice points a<b, odd norm n<=X, mask[n] true, kept w.p. prob[radius bin]."""
    np.random.seed(seed)
    R = math.sqrt(X)
    cnt = 0
    a = 1
    while 2 * a * a < X:
        b = a + 1
        while True:
            n = a * a + b * b
            if n > X:
                break
            if (n & 1) and gcd(a, b) == 1:
                idx = (n - 1) >> 1
                if mask[idx]:
                    bi = int(math.sqrt(n) / R * nbins)
                    if bi >= nbins:
                        bi = nbins - 1
                    p = prob[bi]
                    if p >= 1.0 or np.random.random() < p:
                        th_out[cnt] = math.atan2(b, a)
                        n_out[cnt] = n
                        cnt += 1
            b += 1
        a += 1
    return cnt


@njit(cache=True)
def ring_floor_sums(X, mask, prob, nbins, lo, hi):
    """Sum of p and p^2 over candidates (visible, odd, mask) with lo < n <= hi."""
    R = math.sqrt(X)
    s1 = 0.0
    s2 = 0.0
    a = 1
    while 2 * a * a < hi:
        b = a + 1
        while True:
            n = a * a + b * b
            if n > hi:
                break
            if n > lo and (n & 1) and gcd(a, b) == 1:
                idx = (n - 1) >> 1
                if mask[idx]:
                    bi = int(math.sqrt(n) / R * nbins)
                    if bi >= nbins:
                        bi = nbins - 1
                    p = min(prob[bi], 1.0)
                    s1 += p
                    s2 += p * p
            b += 1
        a += 1
    return s1, s2


def arc_var_over_mean(phi, rng):
    N = len(phi)
    two_pi = 2 * np.pi
    starts = rng.uniform(0, two_pi, NPOS)
    i0 = np.searchsorted(phi, starts)
    out = []
    for K in KS:
        L = two_pi / K
        e = starts + L
        wrap = e >= two_pi
        i1 = np.searchsorted(phi, np.where(wrap, e - two_pi, e))
        c = np.where(wrap, N - i0 + i1, i1 - i0)
        out.append(float(c.var() / c.mean()) if c.mean() > 0 else float("nan"))
    return out


def main():
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    nodd = (X + 1) // 2
    base = simple_sieve(int(math.isqrt(X)) + 2)
    odd_prime = odd_window_mask(1, nodd, base, full_sieve=True)
    small = simple_sieve(Z)
    rough = odd_window_mask(1, nodd, small, full_sieve=False)
    log(f"X={X:.0e}, z={Z} (u={math.log(X) / math.log(Z):.2f}); sieves ready ({time.time() - t0:.0f}s)")
    tot, pri, cand = scan_counts(X, odd_prime, rough[None, :], NBINS)
    p_gr = np.minimum(np.where(cand[0] > 0, pri / np.maximum(cand[0], 1), 0.0), 1.0)
    ones = np.ones(NBINS)
    log(f"counts done: {pri.sum():,} prime lattice points, {cand[0].sum():,} candidates ({time.time() - t0:.0f}s)")

    edges = [X / 2 ** (j + 1) for j in range(NR)][::-1] + [X]
    edges = [(X / 2 ** (j + 1), X / 2 ** j) for j in range(NR)]
    res = {"X": X, "z": Z, "Ks": KS.tolist(), "rings": []}
    rings = [{"lo": lo, "hi": hi} for lo, hi in edges]

    # floors per ring
    for rg in rings:
        s1, s2 = ring_floor_sums(X, rough, p_gr, NBINS, int(rg["lo"]), int(rg["hi"]))
        rg["floor"] = 1 - s2 / s1
    log("floors: " + ", ".join(f"{r['floor']:.3f}" for r in rings) + f" ({time.time() - t0:.0f}s)")

    size = int(pri.sum() * 1.2) + 10_000
    th = np.empty(size, np.float64)
    nn = np.empty(size, np.int64)
    for name, mask, prob, seed in [("primes", odd_prime, ones, SEED), (f"granville_z{Z}", rough, p_gr, SEED + 1)]:
        cnt = collect_with_norm(X, mask, prob, NBINS, seed, th, nn)
        for rg in rings:
            sel = (nn[:cnt] > rg["lo"]) & (nn[:cnt] <= rg["hi"])
            phi = to_phi(th[:cnt][sel])
            rg[name] = {"N": int(len(phi)), "var_over_mean": arc_var_over_mean(phi, rng)}
            del phi
        log(f"{name}: {cnt:,} lattice points; ring sizes " + ", ".join(f"{r[name]['N']:,}" for r in rings)
            + f" ({time.time() - t0:.0f}s)")
    res["rings"] = rings
    with open(OUT, "w") as f:
        json.dump(res, f)

    # summary at a few K
    g = f"granville_z{Z}"
    print("\n   K   | primes mean ± SE (rings) | model mean ± SE | model-primes ± SE | floor-primes ± SE (z-score)")
    for i, K in enumerate(KS):
        vp = np.array([r["primes"]["var_over_mean"][i] for r in rings])
        vg = np.array([r[g]["var_over_mean"][i] for r in rings])
        fl = np.array([r["floor"] for r in rings])
        se = lambda x: x.std(ddof=1) / math.sqrt(len(x))
        d, f = vg - vp, fl - vp
        print(f"{K:7d} | {vp.mean():.3f} ± {se(vp):.3f} | {vg.mean():.3f} ± {se(vg):.3f} | "
              f"{d.mean():+.3f} ± {se(d):.3f} | {f.mean():+.3f} ± {se(f):.3f} ({f.mean() / se(f):+.1f})")
    log(f"done ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
