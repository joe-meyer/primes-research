"""Angles of Eisenstein primes (Z[omega], omega = e^{2 pi i/3}) vs. null models: a universality check.

Basis 1, w = e^{i pi/3} = 1 + omega spans the unit sector [0, pi/3] (6 units => angles mod pi/3).
Lattice point s + t*w (s, t >= 1, gcd 1) has norm n = s^2 + s t + t^2 (always odd when gcd = 1) and
angle theta = atan2(t sqrt3/2, s + t/2) in (0, pi/3). Conjugation swaps s and t (theta <-> pi/3 - theta).
Split primes p = 1 mod 3 give two prime ideals; we take s < t and add the mirror. Hecke characters are
e^{6 i k theta}, so we study phi = 6 theta on the circle (analogue of 4 theta for Z[i]).
The ramified prime is 3 (n = 0 mod 3 iff s = t mod 3); the Cramer model excludes it, as the Gaussian
Cramer model excluded (1+i).

Same statistics and null models as gaussian_angles.py; floors as in gaussian_report.py.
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
SEED = 6060
SQ3H = math.sqrt(3) / 2
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", f"eisenstein_angles_1e{round(math.log10(X))}.json")


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


@njit(cache=True)
def e_scan(X, odd_prime, rough_list, nbins):
    """Per radius bin over visible points s<t, n<=X, n % 3 != 0: totals, primes, z-rough candidates."""
    R = math.sqrt(X)
    nz = rough_list.shape[0]
    tot = np.zeros(nbins, np.int64)
    pri = np.zeros(nbins, np.int64)
    cand = np.zeros((nz, nbins), np.int64)
    s = 1
    while 3 * s * s < X:
        t = s + 1
        while True:
            n = s * s + s * t + t * t
            if n > X:
                break
            if n % 3 != 0 and gcd(s, t) == 1:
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
            t += 1
        s += 1
    return tot, pri, cand


@njit(cache=True)
def e_collect(X, mask, use_mask, prob, nbins, seed, out):
    np.random.seed(seed)
    R = math.sqrt(X)
    cnt = 0
    s = 1
    while 3 * s * s < X:
        t = s + 1
        while True:
            n = s * s + s * t + t * t
            if n > X:
                break
            if n % 3 != 0 and gcd(s, t) == 1:
                idx = (n - 1) >> 1
                if (not use_mask) or mask[idx]:
                    bi = int(math.sqrt(n) / R * nbins)
                    if bi >= nbins:
                        bi = nbins - 1
                    p = prob[bi]
                    if p >= 1.0 or np.random.random() < p:
                        out[cnt] = math.atan2(t * 0.8660254037844386, s + 0.5 * t)
                        cnt += 1
            t += 1
        s += 1
    return cnt


def to_phi(theta_half):
    """theta in (pi/6, pi/3) for s<t; add mirror pi/3 - theta; phi = 6 theta, sorted."""
    th = np.concatenate([theta_half, np.pi / 3 - theta_half])
    return np.sort(6.0 * th)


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
    tot, pri, cand = e_scan(X, odd_prime, rough, NBINS)
    log(f"visible points s<t (n%3!=0): {tot.sum():,}; Eisenstein prime points: {pri.sum():,} ({time.time() - t0:.0f}s)")

    floors = {}
    probs = {}
    for j, z in enumerate(Z_VALUES):
        floors[f"granville_z{z}"], probs[z] = floor_from_bins(cand[j], pri)
    floors["cramer2d"], p_cr = floor_from_bins(tot, pri)
    log("floors: " + ", ".join(f"{k}={v:.4f}" for k, v in floors.items()))

    buf = np.empty(int(pri.sum() * 1.2) + 10_000, np.float64)
    ones = np.ones(NBINS)

    def gen():
        n = e_collect(X, odd_prime, True, ones, NBINS, SEED, buf)
        n_primes = 2 * n
        yield "primes", to_phi(buf[:n].copy())
        n = e_collect(X, odd_prime, False, p_cr, NBINS, SEED + 1, buf)
        yield "cramer2d", to_phi(buf[:n].copy())
        for j, z in enumerate(Z_VALUES):
            n = e_collect(X, rough[j], True, probs[z], NBINS, SEED + 2 + j, buf)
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
    N = res["sets"]["primes"]["N"]
    print("\n m        K     primes   gr1000   gr100   cramer  (±rel)")
    for i, x in enumerate(res["sets"]["primes"]["Sigma2"]):
        if i % 3 or N / x["m"] < 20:
            continue
        vals = [res["sets"][k]["Sigma2"][i]["var"] / res["sets"][k]["Sigma2"][i]["mean"]
                for k in ["primes", "granville_z1000", "granville_z100", "cramer2d"]]
        print(f"{x['m']:9.0f} {N / x['m']:8.0f}  " + "  ".join(f"{v:.3f}" for v in vals) + f"  {math.sqrt(2 * x['m'] / N):.3f}")
    log(f"done ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
