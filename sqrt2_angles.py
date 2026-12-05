"""Angles of prime ideals in Z[sqrt(-2)] vs. null models: a third universality check.

Units are only +-1, so angles live mod pi; Hecke characters are e^{2 i k theta}, phi = 2 theta.
Element a + b sqrt(-2) has norm n = a^2 + 2 b^2 and angle theta = atan2(b sqrt2, a). We take
a >= 1, b >= 1 (theta in (0, pi/2)) and add the conjugate's angle pi - theta (a -> -a).
Visible: gcd(a, b) = 1. The ramified prime is 2 (n even iff a even); the Cramer model excludes it.
Split primes: p = 1, 3 mod 8. Same statistics, null models and floors as eisenstein_angles.py.
"""

import json
import math
import os
import sys
import time

import numpy as np
from numba import njit

from experiments import odd_window_mask, simple_sieve
from gaussian_angles import gcd, number_variance, spacing_stats, structure_factor

X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**9
Z_VALUES = [100, 1000]
NBINS = 4000
SEED = 2020
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", f"sqrt2_angles_1e{round(math.log10(X))}.json")


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


@njit(cache=True)
def q_scan(X, odd_prime, rough_list, nbins):
    R = math.sqrt(X)
    nz = rough_list.shape[0]
    tot = np.zeros(nbins, np.int64)
    pri = np.zeros(nbins, np.int64)
    cand = np.zeros((nz, nbins), np.int64)
    a = 1
    while a * a + 2 <= X:
        b = 1
        while True:
            n = a * a + 2 * b * b
            if n > X:
                break
            if (a & 1) and gcd(a, b) == 1:
                bi = int(math.sqrt(n) / R * nbins)
                if bi >= nbins:
                    bi = nbins - 1
                tot[bi] += 1
                idx = (n - 1) >> 1
                if odd_prime[idx]:
                    pri[bi] += 1
                for j in range(nz):
                    if rough_list[j, idx]:
                        cand[j, bi] += 1
            b += 1
        a += 2
    return tot, pri, cand


@njit(cache=True)
def q_collect(X, mask, use_mask, prob, nbins, seed, out):
    np.random.seed(seed)
    R = math.sqrt(X)
    cnt = 0
    a = 1
    while a * a + 2 <= X:
        b = 1
        while True:
            n = a * a + 2 * b * b
            if n > X:
                break
            if gcd(a, b) == 1:
                idx = (n - 1) >> 1
                if (not use_mask) or mask[idx]:
                    bi = int(math.sqrt(n) / R * nbins)
                    if bi >= nbins:
                        bi = nbins - 1
                    p = prob[bi]
                    if p >= 1.0 or np.random.random() < p:
                        out[cnt] = math.atan2(b * 1.4142135623730951, a)
                        cnt += 1
            b += 1
        a += 2  # odd a only: n odd (excludes the ramified prime 2)
    return cnt


def to_phi(theta_half):
    th = np.concatenate([theta_half, np.pi - theta_half])
    return np.sort(2.0 * th)


def floor_from_bins(cand, pri):
    p = np.minimum(np.where(cand > 0, pri / np.maximum(cand, 1), 0.0), 1.0)
    w = cand * p
    return 1 - float((w * p).sum() / w.sum()), p


def main():
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    nodd = (X + 1) // 2
    base = simple_sieve(int(math.isqrt(X)) + 2)
    odd_prime = odd_window_mask(1, nodd, base, full_sieve=True)
    small = simple_sieve(max(Z_VALUES))
    rough = np.stack([odd_window_mask(1, nodd, small[small <= z], full_sieve=False) for z in Z_VALUES])
    log(f"X={X:.0e}: sieves ready ({time.time() - t0:.0f}s)")
    tot, pri, cand = q_scan(X, odd_prime, rough, NBINS)
    log(f"visible odd-norm points: {tot.sum():,}; prime points: {pri.sum():,} ({time.time() - t0:.0f}s)")
    floors, probs = {}, {}
    for j, z in enumerate(Z_VALUES):
        floors[f"granville_z{z}"], probs[z] = floor_from_bins(cand[j], pri)
    floors["cramer2d"], p_cr = floor_from_bins(tot, pri)
    log("floors: " + ", ".join(f"{k}={v:.4f}" for k, v in floors.items()))
    buf = np.empty(int(pri.sum() * 1.2) + 10_000, np.float64)
    ones = np.ones(NBINS)

    def gen():
        n = q_collect(X, odd_prime, True, ones, NBINS, SEED, buf)
        n_primes = 2 * n
        yield "primes", to_phi(buf[:n].copy())
        n = q_collect(X, odd_prime, False, p_cr, NBINS, SEED + 1, buf)
        yield "cramer2d", to_phi(buf[:n].copy())
        for j, z in enumerate(Z_VALUES):
            n = q_collect(X, rough[j], True, probs[z], NBINS, SEED + 2 + j, buf)
            yield f"granville_z{z}", to_phi(buf[:n].copy())
        u = rng.uniform(np.pi, 2 * np.pi, n_primes // 2)
        yield "poisson", np.sort(np.concatenate([u, 2 * np.pi - u]))

    res = {"X": X, "lnX": math.log(X), "floors": floors, "sets": {}}
    for name, phi in gen():
        r = {"N": int(len(phi)), "S": structure_factor(phi), "Sigma2": number_variance(phi, rng),
             "spacing": spacing_stats(phi)}
        res["sets"][name] = r
        sp = r["spacing"]
        log(f"{name:>15}: N={len(phi):,} min gap={sp['min']:.4f} P(s<0.05)={sp['frac_below']['0.05']:.4f} "
            f"var(s)={sp['var']:.4f} acf1={sp['acf'][0]:+.5f}")
        with open(OUT, "w") as f:
            json.dump(res, f)
        del phi
    log(f"done ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
