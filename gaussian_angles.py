"""Angles of Gaussian primes vs. null models.

Primes: lattice points (a, b), 1 <= a < b, a^2 + b^2 = p <= X prime (so p = 1 mod 4).
Each contributes theta = atan2(b, a) and its conjugate pi/2 - theta, i.e. both prime ideals
above p, with angles in (0, pi/2) (Rudnick-Waxman convention, inert primes excluded).
We study phi = 4*theta on the circle [0, 2*pi).

Null models (same mirror symmetry; density matched to the primes per radius bin):
  poisson    : uniform theta in (0, pi/4), mirrored
  cramer2d   : each lattice point a<b kept independently with the local prime probability
  granville_z: only lattice points with gcd(a^2+b^2, P(z)) = 1, kept with matched probability

Statistics (all on phi):
  S(k)    structure factor |sum e^{i k phi}|^2 / N           (Rudnick-Waxman: ~min(1, 2 ln k / ln X))
  Sigma2  number variance of counts in arcs holding m points on average
  nn      nearest-neighbour spacing distribution (units of the mean spacing)
  acf     autocorrelation of consecutive spacings
"""

import json
import math
import os
import sys
import time

import numpy as np
from numba import njit

from experiments import odd_window_mask, simple_sieve

def _arg_x():
    """X from argv[1] when run as a script; tolerate other scripts' argv when imported."""
    try:
        v = int(float(sys.argv[1]))
        return v if v > 1 else 10**9
    except (IndexError, ValueError):
        return 10**9


X = _arg_x()
Z_VALUES = [100, 1000]
NBINS = 4000  # radius bins for density matching
SEED = 4242
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out", f"gaussian_angles_1e{round(math.log10(X))}.json")


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


@njit(cache=True)
def gcd(a, b):
    while b:
        a, b = b, a % b
    return a


@njit(cache=True)
def scan_counts(X, odd_prime, rough_list, nbins):
    """Per radius bin, over visible lattice points (a<b, gcd 1) with odd norm:
    totals, primes, and z-rough candidates for each z."""
    R = math.sqrt(X)
    nz = rough_list.shape[0]
    tot = np.zeros(nbins, np.int64)
    pri = np.zeros(nbins, np.int64)
    cand = np.zeros((nz, nbins), np.int64)
    a = 1
    while 2 * a * a < X:
        b = a + 1
        while True:
            n = a * a + b * b
            if n > X:
                break
            bi = int(math.sqrt(n) / R * nbins)
            if bi >= nbins:
                bi = nbins - 1
            if (n & 1) and gcd(a, b) == 1:
                tot[bi] += 1
                idx = (n - 1) >> 1
                if odd_prime[idx]:
                    pri[bi] += 1
                for j in range(nz):
                    if rough_list[j, idx]:
                        cand[j, bi] += 1
            b += 1
        a += 1
    return tot, pri, cand


@njit(cache=True)
def collect(X, mask, use_mask, exclude, use_exclude, prob, nbins, seed, out):
    """Collect theta for visible lattice points a<b with odd n<=X, passing `mask` (if used),
    not in `exclude` (if used), kept with probability prob[radius bin]."""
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
                if ((not use_mask) or mask[idx]) and ((not use_exclude) or (not exclude[idx])):
                    bi = int(math.sqrt(n) / R * nbins)
                    if bi >= nbins:
                        bi = nbins - 1
                    p = prob[bi]
                    if p >= 1.0 or np.random.random() < p:
                        out[cnt] = math.atan2(b, a)
                        cnt += 1
            b += 1
        a += 1
    return cnt


def to_phi(theta_half):
    """theta in (pi/4, pi/2) for a<b; add the mirror pi/2 - theta; return sorted phi = 4 theta."""
    th = np.concatenate([theta_half, np.pi / 2 - theta_half])
    phi = np.sort(4.0 * th)
    return phi


def structure_factor(phi, M=1 << 25, kmax=2_000_000):
    h = np.bincount((phi / (2 * np.pi) * M).astype(np.int64) % M, minlength=M).astype(np.float32)
    F = np.fft.rfft(h)[: kmax + 1]
    k = np.arange(kmax + 1)
    # undo the binning (nearest-bin assignment ~ convolution with a box of width 1/M)
    sinc = np.sinc(k / M)
    S = (np.abs(F) ** 2) / len(phi) / np.maximum(sinc, 1e-9) ** 2
    # log-spaced band averages
    edges = np.unique(np.round(np.logspace(0, math.log10(kmax), 120)).astype(np.int64))
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        out.append({"k_lo": int(lo), "k_hi": int(hi - 1), "k_mid": float(math.sqrt(lo * (hi - 1))),
                    "S": float(S[lo:hi].mean()), "n_modes": int(hi - lo)})
    return out


def number_variance(phi, rng, npos=200_000):
    """Counts in arcs [s, s+L) at random s, with wrap-around (no array duplication)."""
    N = len(phi)
    two_pi = 2 * np.pi
    ms = np.unique(np.round(np.logspace(-0.5, math.log10(N / 4), 60), 3))
    starts = rng.uniform(0, two_pi, npos)
    i0 = np.searchsorted(phi, starts)
    res = []
    for m in ms:
        L = two_pi * m / N
        e = starts + L
        wrap = e >= two_pi
        i1 = np.searchsorted(phi, np.where(wrap, e - two_pi, e))
        c = np.where(wrap, N - i0 + i1, i1 - i0)
        res.append({"m": float(m), "var": float(c.var()), "mean": float(c.mean())})
    return res


def spacing_stats(phi, maxlag=30):
    N = len(phi)
    g = np.diff(np.concatenate([phi, [phi[0] + 2 * np.pi]])) * N / (2 * np.pi)  # units of mean spacing
    hist_edges = np.concatenate([np.linspace(0, 0.2, 81), np.linspace(0.2, 6, 117)[1:]])
    hist, _ = np.histogram(g, bins=hist_edges)
    x = g - g.mean()
    acf = [float((x[:-k] * x[k:]).mean() / x.var()) for k in range(1, maxlag + 1)]
    return {"edges": hist_edges.tolist(), "hist": hist.tolist(), "N": int(N),
            "min": float(g.min()), "frac_below": {str(t): float((g < t).mean()) for t in (0.01, 0.02, 0.05, 0.1, 0.2)},
            "var": float(g.var()), "acf": acf}


def main():
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    nodd = (X + 1) // 2  # odd n = 2i+1 <= X
    base = simple_sieve(int(math.isqrt(X)) + 2)
    odd_prime = odd_window_mask(1, nodd, base, full_sieve=True)  # index i -> 2i+1
    small = simple_sieve(max(Z_VALUES))
    rough = np.stack([odd_window_mask(1, nodd, small[small <= z], full_sieve=False) for z in Z_VALUES])
    log(f"X={X:.0e}: sieves ready ({time.time() - t0:.0f}s)")
    tot, pri, cand = scan_counts(X, odd_prime, rough, NBINS)
    log(f"lattice points a<b: {tot.sum():,}; prime lattice points: {pri.sum():,} ({time.time() - t0:.0f}s)")

    lean = "--lean" in sys.argv
    buf = np.empty(int(pri.sum() * 1.2) + 10_000, np.float64)
    ones = np.ones(NBINS)
    dummy = np.zeros(1, np.bool_)

    def gen_sets():
        """Yield (name, phi) one at a time so only one set is in memory."""
        n = collect(X, odd_prime, True, dummy, False, ones, NBINS, SEED, buf)
        theta_p = buf[:n].copy()
        n_primes = 2 * len(theta_p)
        yield "primes", to_phi(theta_p)
        if not lean:
            # diagnostic: primes randomly thinned to 60% (mirror pairs kept together)
            yield "primes_thinned60", to_phi(theta_p[rng.random(len(theta_p)) < 0.6])
        del theta_p
        with np.errstate(divide="ignore", invalid="ignore"):
            p_cr = np.where(tot > 0, pri / tot, 0.0)
        n = collect(X, odd_prime, False, dummy, False, p_cr, NBINS, SEED + 1, buf)
        yield "cramer2d", to_phi(buf[:n].copy())
        for j, z in enumerate(Z_VALUES):
            with np.errstate(divide="ignore", invalid="ignore"):
                p_gr = np.where(cand[j] > 0, pri / cand[j], 0.0)
            # Bins near the origin hold primes <= z, which are not z-rough; cap at 1 there
            # (a few hundred points out of millions).
            over = p_gr > 1.0
            if over.any():
                log(f"  z={z}: {int(over.sum())} inner bins capped at p=1")
            p_gr = np.minimum(p_gr, 1.0)
            n = collect(X, rough[j], True, dummy, False, p_gr, NBINS, SEED + 2 + j, buf)
            yield f"granville_z{z}", to_phi(buf[:n].copy())
            if z == max(Z_VALUES) and not lean:
                # diagnostic: z-rough composites only (all kept)
                n = collect(X, rough[j], True, odd_prime, True, ones, NBINS, SEED + 9, buf)
                yield f"rough_composites_z{z}", to_phi(buf[:n].copy())
        half = n_primes // 2
        u = rng.uniform(np.pi, 2 * np.pi, half)
        yield "poisson", np.sort(np.concatenate([u, 2 * np.pi - u]))

    res = {"X": X, "lnX": math.log(X), "sets": {}}
    for name, phi in gen_sets():
        r = {"N": int(len(phi))}
        r["S"] = structure_factor(phi)
        r["Sigma2"] = number_variance(phi, rng)
        r["spacing"] = spacing_stats(phi)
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
