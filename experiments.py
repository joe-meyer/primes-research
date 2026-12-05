"""Prime-gap pattern experiments.

Three tests, each run on real primes and on null models:
  1. Gap histogram, plus a Hardy-Littlewood check of prime pairs (p, p+d).
  2. Lag structure: joint distribution of consecutive gaps (g_n, g_{n+1}),
     plus a recurrence-plot / RQA comparison.
  3. Autocorrelation of normalized gaps g_n / ln p_n.

Null models:
  cramer     - every integer n is "prime" with probability 1/ln n, independently.
  granville  - only n coprime to every prime <= z can be chosen, with
               probability c_z / ln n (c_z = prod p/(p-1)), so the density is
               still 1/ln n. Reproduces small-prime sieve structure.
  shuffled   - the real gap sequence in random order (keeps the distribution,
               destroys ordering).

Each scale X uses the window [X, X+W) so ln p is nearly constant.
"""

import json
import math
import os
import sys
import time

import numpy as np
from numba import njit

C2 = 0.6601618158468696  # twin prime constant
SCALES = [10**9, 10**11, 10**13]
W = 10**9
Z_VALUES = [100, 10_000]
MAX_GAP_LAG = 60  # gaps 2..60 in the lag analysis
ACF_LAGS = 100
RQA_SEGMENTS = 150
RQA_LEN = 2000
SEED = 20261204

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ---------------------------------------------------------------- sieving


def simple_sieve(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    s[4::2] = False
    for i in range(3, int(n**0.5) + 1, 2):
        if s[i]:
            s[i * i :: 2 * i] = False
    return np.nonzero(s)[0]


def odd_window_mask(start, n, primes, full_sieve):
    """Bool mask over the odd numbers start + 2i, i < n.

    full_sieve=True: True means prime (sieve by primes up to sqrt(end)).
    full_sieve=False: True means coprime to every odd prime in `primes`.
    """
    assert start % 2 == 1
    end = start + 2 * n
    seg = np.ones(n, dtype=bool)
    for p in primes:
        p = int(p)
        if p == 2:
            continue
        if full_sieve and p * p >= end:
            break
        first = -(-start // p) * p
        if full_sieve:
            first = max(first, p * p)
        if first % 2 == 0:
            first += p
        if first >= end:
            continue
        seg[(first - start) // 2 :: p] = False
    return seg


def granville_points(start, n, small_primes, rng):
    mask = odd_window_mask(start, n, small_primes, full_sieve=False)
    cand = np.nonzero(mask)[0]
    del mask
    # Use the measured candidate density, not Mertens' product c_z = prod p/(p-1).
    # When z is a sizable power of n (u = ln n / ln z ~ 2-3), the share of z-rough
    # numbers follows Buchstab's function and differs from Mertens by a few percent;
    # normalizing empirically keeps the model's density exactly 1/ln n.
    cz = (2 * n) / len(cand)
    vals = start + 2 * cand.astype(np.int64)
    prob = cz / np.log(vals.astype(np.float64))
    assert prob.max() <= 1.0, f"c_z/ln n exceeds 1 (z too large): {prob.max()}"
    keep = rng.random(len(vals)) < prob
    return vals[keep], cz


def cramer_points(start, end, rng):
    # Constant-probability approximation inside the window (ln varies < 1%).
    mid = (start + end) / 2
    q = 1.0 / math.log(mid)
    expected = int((end - start) * q * 1.05) + 1000
    steps = rng.geometric(q, size=expected).astype(np.int64)
    pts = start + np.cumsum(steps)
    return pts[pts < end]


# ---------------------------------------------------------------- analyses


def singular_series(d):
    if d % 2:
        return 0.0
    s = 2 * C2
    m = d
    while m % 2 == 0:
        m //= 2
    f = 3
    while f * f <= m:
        if m % f == 0:
            s *= (f - 1) / (f - 2)
            while m % f == 0:
                m //= f
        f += 2
    if m > 1:
        s *= (m - 1) / (m - 2)
    return s


def hl_pairs(prime_mask, start, max_d=240):
    """Observed vs Hardy-Littlewood predicted counts of (p, p+d) both prime."""
    n = len(prime_mask)
    rows = []
    for d in range(2, max_d + 1, 2):
        h = d // 2
        obs = int(np.count_nonzero(prime_mask[: n - h] & prime_mask[h:]))
        a, b = start, start + 2 * (n - h)
        t = np.linspace(a, b, 2001)
        integrand = 1.0 / (np.log(t) * np.log(t + d))
        # HL: #{p <= x : p, p+d prime} ~ S(d) * integral dt / (ln t ln(t+d)) over all
        # real t. The singular series already carries the parity factor.
        integral = float(np.trapezoid(integrand, t))
        pred = singular_series(d) * integral
        rows.append({"d": d, "observed": obs, "predicted": pred, "ratio": obs / pred})
    return rows


def gap_hist(gaps, maxg=400):
    h = np.bincount(np.minimum(gaps, maxg + 1), minlength=maxg + 2)
    return h


def lag_matrix(gaps, maxg=MAX_GAP_LAG):
    """Ratio of observed joint counts of (g_n, g_{n+1}) to independence."""
    a, b = gaps[:-1], gaps[1:]
    keep = (a <= maxg) & (b <= maxg)
    k = maxg + 1
    joint = np.bincount(a[keep] * k + b[keep], minlength=k * k).reshape(k, k).astype(float)
    N = len(a)
    ma = np.bincount(np.minimum(a, k), minlength=k + 1)[:k].astype(float)
    mb = np.bincount(np.minimum(b, k), minlength=k + 1)[:k].astype(float)
    expected = np.outer(ma, mb) / N
    return joint, expected


def equal_gap_stats(gaps):
    a, b = gaps[:-1], gaps[1:]
    obs = float(np.mean(a == b))
    p = np.bincount(gaps).astype(float) / len(gaps)
    exp = float(np.sum(p * p))
    return {"observed": obs, "expected_if_independent": exp, "ratio": obs / exp}


def acf(x, maxlag):
    x = x - x.mean()
    n = len(x)
    nfft = 1 << (2 * n - 1).bit_length()
    f = np.fft.rfft(x, nfft)
    r = np.fft.irfft(f * np.conj(f), nfft)[: maxlag + 1]
    return r / r[0]


@njit(cache=True)
def rqa(seg, m, eps, lmin):
    """Recurrence rate, determinism and laminarity for a delay embedding (delay 1)."""
    n = len(seg) - m + 1
    R = np.zeros((n, n), dtype=np.bool_)
    total = 0
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            ok = True
            for k in range(m):
                if abs(seg[i + k] - seg[j + k]) > eps:
                    ok = False
                    break
            if ok:
                R[i, j] = True
                total += 1
    # diagonal lines (excluding main diagonal)
    diag_pts = 0
    for off in range(1, n):
        for sign in (1, -1):
            run = 0
            for t in range(n - off):
                i = t if sign == 1 else t + off
                j = t + off if sign == 1 else t
                if R[i, j]:
                    run += 1
                else:
                    if run >= lmin:
                        diag_pts += run
                    run = 0
            if run >= lmin:
                diag_pts += run
    vert_pts = 0
    for j in range(n):
        run = 0
        for i in range(n):
            if R[i, j]:
                run += 1
            else:
                if run >= lmin:
                    vert_pts += run
                run = 0
        if run >= lmin:
            vert_pts += run
    rr = total / (n * (n - 1))
    det = diag_pts / total if total else 0.0
    lam = vert_pts / total if total else 0.0
    return rr, det, lam


@njit(cache=True)
def recurrence_matrix(seg, m, eps):
    n = len(seg) - m + 1
    R = np.zeros((n, n), dtype=np.uint8)
    for i in range(n):
        for j in range(n):
            ok = True
            for k in range(m):
                if abs(seg[i + k] - seg[j + k]) > eps:
                    ok = False
                    break
            if ok:
                R[i, j] = 1
    return R


# ---------------------------------------------------------------- main


def run_scale(X, base_primes, rng):
    start = X + 1
    n = W // 2
    end = start + 2 * n
    res = {"X": X, "W": W}

    t0 = time.time()
    mask = odd_window_mask(start, n, base_primes, full_sieve=True)
    primes = start + 2 * np.nonzero(mask)[0].astype(np.int64)
    log(f"X=1e{int(math.log10(X))}: {len(primes):,} primes sieved in {time.time()-t0:.1f}s")

    res["hl_pairs"] = hl_pairs(mask, start)
    del mask

    series = {"primes": primes}
    small = base_primes[base_primes <= max(Z_VALUES)]
    for z in Z_VALUES:
        t0 = time.time()
        pts, cz = granville_points(start, n, small[small <= z], rng)
        series[f"granville_z{z}"] = pts
        log(f"  granville z={z}: {len(pts):,} points (c_z={cz:.3f}) in {time.time()-t0:.1f}s")
    series["cramer"] = cramer_points(start, end, rng)

    gaps = {k: np.diff(v) for k, v in series.items()}
    gshuf = gaps["primes"].copy()
    rng.shuffle(gshuf)
    gaps["shuffled"] = gshuf
    lnmid = math.log((start + end) / 2)
    res["ln_mid"] = lnmid
    res["counts"] = {k: int(len(v)) for k, v in series.items()}

    res["gap_hist"] = {k: gap_hist(g).tolist() for k, g in gaps.items()}
    res["equal_gaps"] = {k: equal_gap_stats(g) for k, g in gaps.items()}

    lag = {}
    for k in ["primes", f"granville_z{Z_VALUES[-1]}", f"granville_z{Z_VALUES[0]}", "cramer"]:
        joint, expected = lag_matrix(gaps[k])
        lag[k] = {"joint": joint.tolist(), "expected": expected.tolist()}
    res["lag"] = lag

    acfs = {}
    for k, g in gaps.items():
        p = series[k][:-1] if k != "shuffled" else series["primes"][:-1]
        x = g / np.log(p.astype(np.float64))
        a = acf(x, ACF_LAGS)
        acfs[k] = {"acf": a.tolist(), "n": int(len(x))}
    res["acf"] = acfs

    # RQA on raw gaps, embedding m=3, eps = 0.3 * mean gap (max-norm per coordinate)
    rqa_res = {}
    eps = round(0.3 * lnmid)
    res["rqa_eps"] = eps
    for k in ["primes", "shuffled", f"granville_z{Z_VALUES[-1]}", f"granville_z{Z_VALUES[0]}", "cramer"]:
        g = gaps[k].astype(np.float64)
        offs = np.linspace(0, len(g) - RQA_LEN - 1, RQA_SEGMENTS).astype(np.int64)
        vals = np.array([rqa(g[o : o + RQA_LEN], 3, eps, 2) for o in offs])
        rqa_res[k] = {"rr": vals[:, 0].tolist(), "det": vals[:, 1].tolist(), "lam": vals[:, 2].tolist()}
    res["rqa"] = rqa_res

    if X == SCALES[1]:
        seglen = 500
        o = len(gaps["primes"]) // 2
        np.save(os.path.join(OUT, "rp_primes.npy"),
                recurrence_matrix(gaps["primes"][o : o + seglen].astype(np.float64), 3, eps))
        np.save(os.path.join(OUT, "rp_shuffled.npy"),
                recurrence_matrix(gaps["shuffled"][o : o + seglen].astype(np.float64), 3, eps))
    return res


def main():
    global SCALES, W, OUT, RQA_SEGMENTS, Z_VALUES
    if "--quick" in sys.argv:
        SCALES, W, RQA_SEGMENTS = [10**7, 10**8, 10**9], 10**7, 10
        Z_VALUES = [100, 1000]
        OUT = OUT + "_quick"
    os.makedirs(OUT, exist_ok=True)
    rng = np.random.default_rng(SEED)
    limit = int(math.isqrt(SCALES[-1] + W)) + 2
    base = simple_sieve(limit)
    log(f"{len(base):,} base primes up to {limit:,}")
    results = []
    for X in SCALES:
        r = run_scale(X, base, rng)
        results.append(r)
        with open(os.path.join(OUT, f"results_1e{int(math.log10(X))}.json"), "w") as f:
            json.dump(r, f)
        log(f"  saved results for X=1e{int(math.log10(X))}")
    log("done")


if __name__ == "__main__":
    main()
