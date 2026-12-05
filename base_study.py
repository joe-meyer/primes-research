"""Are primes only prime in base 10?  What does the base-b representation of n tell you about primality?

Primality is a property of the number, not of its representation. What a representation can offer is cheap
tests. In base b: the last digit gives n mod b, the digit sum gives n mod (b-1), the alternating digit sum
gives n mod (b+1). So the cheap information in base b is exactly n mod lcm(b, b-1, b+1), i.e. divisibility by
the primes dividing b(b^2-1). Dirichlet's theorem says nothing else about n mod m helps (primes are equally
likely in every class coprime to m).

Tests, all on the integers in [N0, N0 + W):
  1. Information I(prime; n mod m) in bits per number, observed vs the exact theory (primes equally dense in every
     coprime class, none in the others), with a binomial simulation giving the plug-in bias and spread.
  2. The cheap-test information of base b, for b = 2..64, from m_b = lcm(b, b-1, b+1), and the survivor fraction
     s_b = prod over q | b(b^2-1) of (1 - 1/q).
  3. Digit features that are NOT residues: base-b digit sum mod m for m coprime to b-1, popcount mod m, leading digit.
     Null: primes independent of the feature; Mauduit-Rivat (digit sums of primes) says they are equidistributed.
"""

import json
import math
import os
import sys
import time
from math import gcd

import numpy as np

from experiments import odd_window_mask, simple_sieve

N0 = 10**9
W = int(float(sys.argv[1])) if len(sys.argv) > 1 else 4 * 10**8
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
rng = np.random.default_rng(20261205)


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def H2(p):
    p = np.clip(p, 1e-300, 1 - 1e-16)
    return -(p * np.log2(p) + (1 - p) * np.log2(1 - p))


def info_bits(P_r, T_r):
    """I(prime; class) = H(f) - sum_r w_r H(f_r), plug-in, bits per number."""
    T, P = T_r.sum(), P_r.sum()
    w = T_r / T
    fr = np.where(T_r > 0, P_r / np.maximum(T_r, 1), 0.0)
    return float(H2(np.array(P / T)) - (w * H2(fr)).sum())


def lcm(a, b):
    return a * b // gcd(a, b)


def prime_factors(n):
    out, p = [], 2
    while p * p <= n:
        if n % p == 0:
            out.append(p)
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        out.append(n)
    return out


def residue_test(primes, m):
    """Observed vs exact-theory information for the classes n mod m."""
    r = np.arange(m, dtype=np.int64)
    T_r = ((N0 + W - 1 - r) // m) - ((N0 - 1 - r) // m)
    P_r = np.bincount((primes % m), minlength=m).astype(np.int64)
    cop = np.gcd(r, m) == 1
    c = P_r.sum() / T_r[cop].sum()
    p_th = np.where(cop, c, 0.0)
    obs = info_bits(P_r, T_r)
    th = info_bits(p_th * T_r, T_r)
    sims = []
    for _ in range(6):
        Ps = rng.binomial(T_r, np.clip(p_th, 0, 1)).astype(np.int64)
        sims.append(info_bits(Ps, T_r))
    return {"m": m, "obs": obs, "theory": th, "sim_mean": float(np.mean(sims)), "sim_sd": float(np.std(sims, ddof=1)),
            "n_classes": int(m), "coprime_classes": int(cop.sum()), "leak": float(P_r[~cop].sum())}


def main():
    t0 = time.time()
    base_pr = simple_sieve(int(math.isqrt(N0 + W)) + 2)
    isprime = np.zeros(W, dtype=bool)
    assert N0 % 2 == 0
    isprime[1::2] = odd_window_mask(N0 + 1, W // 2, base_pr, full_sieve=True)
    idx = np.nonzero(isprime)[0]
    primes = (N0 + idx).astype(np.int64)
    log(f"window [{N0:.1e}, {N0 + W:.1e}): {len(primes):,} primes; sieve {time.time() - t0:.0f}s")
    f = len(primes) / W
    res = {"N0": N0, "W": W, "n_primes": int(len(primes)), "base_rate": f, "H_bits": float(H2(np.array(f)))}

    # ---- 1/2: cheap-test information per base
    rows = []
    features_only = len(sys.argv) > 3 and sys.argv[3] == "features"
    for b in ([] if features_only else range(2, 65)):
        m_cheap = lcm(lcm(b, b - 1), b + 1)
        S = prime_factors(b * (b * b - 1))
        s_b = float(np.prod([1 - 1 / q for q in S]))
        row = {"b": b, "primes_dividing": S, "survivors": s_b, "m_cheap": m_cheap}
        for tag, m in (("last_digit", b), ("digit_sum", b - 1), ("alt_sum", b + 1), ("last2", b * b), ("cheap", m_cheap)):
            if m == 1:
                row[tag] = None
                continue
            if m > 3_000_000:
                row[tag] = None
                continue
            row[tag] = residue_test(primes, m)
        rows.append(row)
        if b % 8 == 0 or b < 4:
            c = row["cheap"]
            log(f"base {b:2d}: cheap-test modulus {m_cheap:>8}, survivors {s_b:.4f}"
                + (f", I obs {c['obs']:.5f} theory {c['theory']:.5f} bits" if c else ""))
    res["bases"] = rows
    if len(sys.argv) > 3 and sys.argv[3] == "features":
        rows = []
        res["bases"] = []
    # primorial bases, theory only for the huge ones
    prim = []
    for b in (6, 30, 210, 2310, 30030, 510510):
        S = prime_factors(b * (b * b - 1))
        prim.append({"b": b, "n_primes_dividing": len(S), "survivors": float(np.prod([1 - 1 / q for q in S]))})
    res["primorial_bases"] = prim

    # ---- 3: digit features that are not residues
    # The population for these tests is the numbers with no prime factor <= 97 ("rough"): that removes every
    # divisibility effect a feature could leak (a digit sum mod 7 still correlates with n mod 3 in a narrow window).
    # What is left is a test of a genuine digit pattern.
    WF = min(W, 120_000_000)
    zr = int(sys.argv[2]) if len(sys.argv) > 2 else 97
    small_odd = simple_sieve(zr)[1:]
    rough = np.zeros(WF, dtype=bool)
    rough[1::2] = odd_window_mask(N0 + 1, WF // 2, small_odd, full_sieve=False)
    log(f"digit-feature population: {int(rough.sum()):,} rough numbers, {int((isprime[:WF] & rough).sum()):,} primes")
    CH = 20_000_000

    def digit_feature_counts(b, m, kind):
        cnt_all = np.zeros(m, np.int64)
        cnt_pr = np.zeros(m, np.int64)
        for s in range(0, WF, CH):
            e = min(s + CH, WF)
            n = np.arange(N0 + s, N0 + e, dtype=np.int64)
            if kind == "digsum":
                x = n.copy()
                d = np.zeros(len(n), np.int64)
                while x.any():
                    d += x % b
                    x //= b
                cls = d % m
            elif kind == "popcount":
                x = n.copy()
                d = np.zeros(len(n), np.int64)
                for _ in range(40):
                    d += x & 1
                    x >>= 1
                cls = d % m
            else:
                raise ValueError(kind)
            rr = rough[s:e]
            cnt_all += np.bincount(cls[rr], minlength=m)
            cnt_pr += np.bincount(cls[isprime[s:e]], minlength=m)
        return cnt_pr, cnt_all

    tests = [("digsum", 10, 2), ("digsum", 10, 7), ("digsum", 10, 11), ("digsum", 7, 5), ("digsum", 16, 7),
             ("digsum", 3, 5), ("popcount", 2, 2), ("popcount", 2, 3), ("popcount", 2, 5), ("popcount", 2, 7)]
    out_feats = []
    for kind, b, m in tests:
        mm = m
        pr, al = digit_feature_counts(b, mm, kind)
        obs = info_bits(pr, al)
        # null: classes independent of primality, so P_r ~ Binomial(T_r, f)
        sims = [info_bits(rng.binomial(al, pr.sum() / al.sum()).astype(np.int64), al) for _ in range(40)]
        z = (obs - np.mean(sims)) / np.std(sims, ddof=1)
        # chi-square of independence
        exp = al * (pr.sum() / al.sum())
        chi2 = float(((pr - exp) ** 2 / np.maximum(exp * (1 - pr.sum() / al.sum()), 1e-9)).sum())
        out_feats.append({"kind": kind, "b": b, "m": mm, "I_obs": obs, "I_null_mean": float(np.mean(sims)), "I_null_sd": float(np.std(sims, ddof=1)),
                          "z": float(z), "chi2": chi2, "dof": mm - 1,
                          "rel_density_by_class": (pr / np.maximum(al, 1) / (pr.sum() / al.sum())).round(5).tolist()})
        log(f"{kind} base {b} mod {mm}: I={obs:.3e} null {np.mean(sims):.3e}+-{np.std(sims, ddof=1):.1e}, z={z:+.1f}, chi2 {chi2:.1f}/{mm - 1}")
    res["digit_features"] = out_feats
    res["rough_bound"] = zr
    json.dump(res, open(os.path.join(OUT, "base_study.json" if zr == 97 else f"base_study_features_z{zr}.json"), "w"))
    log(f"done ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
