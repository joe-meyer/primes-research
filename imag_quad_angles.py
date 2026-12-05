"""Prime-ideal angles in imaginary quadratic fields with units +-1 and class number 1.

Field given by its discriminant D in {-7, -8, -11, -19, -43, -67, -163}. Ring of integers has
Z-basis 1, tau with norm form n(a, b) = a^2 + B a b + C b^2:
    D = -8          : tau = sqrt(-2),        B = 0, C = 2
    D = 1 mod 4     : tau = (1 + sqrt(D))/2, B = 1, C = (1 - D)/4
Complex embedding: a + b tau -> (a + B b/2) + i b sqrt(|D|)/2.
Units are +-1, so angles live mod pi; Hecke characters are e^{2 i k theta}, phi = 2 theta.
We enumerate every visible lattice point (gcd(a, b) = 1) in the upper half plane (b >= 1) with odd
norm n <= X. The conjugate of a + b tau, times -1, is again in the upper half plane with angle
pi - theta, so both prime ideals over each split p appear without explicit mirroring.
Primes: n prime and n not dividing D (ramified prime excluded).
Null models as before; Cramer uses odd norms coprime to D.
Usage: python imag_quad_angles.py D X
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

D = int(sys.argv[1]) if len(sys.argv) > 1 else -8
X = int(float(sys.argv[2])) if len(sys.argv) > 2 else 10**9
Z_VALUES = [100, 1000]
NBINS = 4000
SEED = 1000 + abs(D)
if D == -8:
    B, C = 0, 2
else:
    assert D % 4 == 1
    B, C = 1, (1 - D) // 4
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out",
                   f"iq_D{abs(D)}_angles_1e{round(math.log10(X))}.json")


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


@njit(cache=True)
def iq_scan(X, B, C, absD, odd_prime, rough_list, nbins):
    R = math.sqrt(X)
    nz = rough_list.shape[0]
    tot = np.zeros(nbins, np.int64)
    pri = np.zeros(nbins, np.int64)
    cand = np.zeros((nz, nbins), np.int64)
    b = 1
    while absD * b * b <= 4 * X:
        # a + B b/2 in [-r, r] with r^2 = X - |D| b^2 / 4
        r = math.sqrt(max(X - absD * b * b / 4.0, 0.0))
        a_lo = int(math.ceil(-B * b / 2.0 - r)) - 1
        a_hi = int(math.floor(-B * b / 2.0 + r)) + 1
        for a in range(a_lo, a_hi + 1):
            n = a * a + B * a * b + C * b * b
            if n > X or n <= 1 or (n & 1) == 0:
                continue
            if gcd(abs(a), b) != 1 or absD % n == 0 or math.gcd(n, absD) != 1:
                continue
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
    return tot, pri, cand


@njit(cache=True)
def iq_collect(X, B, C, absD, mask, use_mask, prob, nbins, seed, out):
    np.random.seed(seed)
    R = math.sqrt(X)
    sq = math.sqrt(absD) / 2.0
    cnt = 0
    b = 1
    while absD * b * b <= 4 * X:
        r = math.sqrt(max(X - absD * b * b / 4.0, 0.0))
        a_lo = int(math.ceil(-B * b / 2.0 - r)) - 1
        a_hi = int(math.floor(-B * b / 2.0 + r)) + 1
        for a in range(a_lo, a_hi + 1):
            n = a * a + B * a * b + C * b * b
            if n > X or n <= 1 or (n & 1) == 0:
                continue
            if gcd(abs(a), b) != 1 or math.gcd(n, absD) != 1:
                continue
            idx = (n - 1) >> 1
            if (not use_mask) or mask[idx]:
                bi = int(math.sqrt(n) / R * nbins)
                if bi >= nbins:
                    bi = nbins - 1
                p = prob[bi]
                if p >= 1.0 or np.random.random() < p:
                    out[cnt] = math.atan2(b * sq, a + B * b / 2.0)
                    cnt += 1
        b += 1
    return cnt


def floor_from_bins(cand, pri):
    p = np.minimum(np.where(cand > 0, pri / np.maximum(cand, 1), 0.0), 1.0)
    w = cand * p
    return 1 - float((w * p).sum() / w.sum()), p


def main():
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    absD = abs(D)
    nodd = (X + 1) // 2
    base = simple_sieve(int(math.isqrt(X)) + 2)
    odd_prime = odd_window_mask(1, nodd, base, full_sieve=True)
    small = simple_sieve(max(Z_VALUES))
    rough = np.stack([odd_window_mask(1, nodd, small[small <= z], full_sieve=False) for z in Z_VALUES])
    log(f"D={D} (n = a^2 + {B}ab + {C}b^2), X={X:.0e}: sieves ready ({time.time() - t0:.0f}s)")
    tot, pri, cand = iq_scan(X, B, C, absD, odd_prime, rough, NBINS)
    log(f"visible points: {tot.sum():,}; prime-ideal points: {pri.sum():,} ({time.time() - t0:.0f}s)")
    floors, probs = {}, {}
    for j, z in enumerate(Z_VALUES):
        floors[f"granville_z{z}"], probs[z] = floor_from_bins(cand[j], pri)
    floors["cramer2d"], p_cr = floor_from_bins(tot, pri)
    log("floors: " + ", ".join(f"{k}={v:.4f}" for k, v in floors.items()))
    buf = np.empty(int(pri.sum() * 1.2) + 10_000, np.float64)
    ones = np.ones(NBINS)

    def gen():
        n = iq_collect(X, B, C, absD, odd_prime, True, ones, NBINS, SEED, buf)
        n_primes = n
        yield "primes", np.sort(2.0 * buf[:n])
        n = iq_collect(X, B, C, absD, odd_prime, False, p_cr, NBINS, SEED + 1, buf)
        yield "cramer2d", np.sort(2.0 * buf[:n])
        for j, z in enumerate(Z_VALUES):
            n = iq_collect(X, B, C, absD, rough[j], True, probs[z], NBINS, SEED + 2 + j, buf)
            yield f"granville_z{z}", np.sort(2.0 * buf[:n])
        u = rng.uniform(np.pi, 2 * np.pi, n_primes // 2)
        yield "poisson", np.sort(np.concatenate([u, 2 * np.pi - u]))

    res = {"D": D, "B": B, "C": C, "X": X, "lnX": math.log(X), "floors": floors, "sets": {}}
    for name, phi in gen():
        r = {"N": int(len(phi)), "S": structure_factor(phi), "Sigma2": number_variance(phi, rng),
             "spacing": spacing_stats(phi)}
        res["sets"][name] = r
        sp = r["spacing"]
        log(f"{name:>15}: N={len(phi):,} min gap={sp['min']:.4f} var(s)={sp['var']:.4f} acf1={sp['acf'][0]:+.5f}")
        with open(OUT, "w") as f:
            json.dump(res, f)
        del phi
    log(f"done ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
