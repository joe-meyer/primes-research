"""Information about the next prime gap versus sieve depth z.

Sieve the window by every prime <= z. For each prime p, the "survivor pattern" is the distances (in odd steps) to the
next three numbers that survive (are coprime to all primes <= z): (d1, d2, d3), clipped at 16 each. Bits of information
that pattern gives about the next gap class c = min((q - p)/2, 40), for
   * the real primes, and
   * the Granville model at z0 = 10^4 (survivors of the 10^4 sieve, kept with the measured density),
at sieve depths z <= z0 (where the model contains exactly the same sieve information) and, for the real primes only,
beyond z0 up to sqrt(X). Bias is removed with a permutation estimate, spread comes from 8 consecutive chunks.
The deterministic limit is z >= sqrt(p + gap): then every survivor is a prime and the gap is d1.
"""

import json
import math
import os
import sys
import time

import numpy as np

from experiments import granville_points, odd_window_mask, simple_sieve

X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**11
W = int(float(sys.argv[2])) if len(sys.argv) > 2 else 4 * 10**8
Z0 = 10_000
ZS = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 43, 53, 71, 100, 200, 400, 1000, 3000, 10000, 30000, 100000]
CMAX = 40
CLIP = 16
NCHUNK = 8
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
rng = np.random.default_rng(31337)


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def entropy_bits(counts):
    c = counts[counts > 0].astype(np.float64)
    p = c / c.sum()
    return float(-(p * np.log2(p)).sum())


def info(label, ctx, nctx):
    n = len(label)
    stride = CMAX + 1
    joint = np.bincount(ctx * stride + label, minlength=nctx * stride).reshape(nctx, stride)
    h_l, h_c, h_j = entropy_bits(joint.sum(0)), entropy_bits(joint.sum(1)), entropy_bits(joint.ravel())
    obs = h_l + h_c - h_j
    perm = []
    for _ in range(2):
        jp = np.bincount(ctx[rng.permutation(n)] * stride + label, minlength=nctx * stride)
        perm.append(h_l + h_c - entropy_bits(jp))
    return obs - float(np.mean(perm)), h_l


def features(S, pos):
    """Survivor-pattern context for primes at odd indices `pos` (all in S)."""
    k = np.searchsorted(S, pos)
    ok = k + 3 < len(S)
    k = np.where(ok, k, 0)
    d1 = np.minimum(S[k + 1] - S[k], CLIP - 1)
    d2 = np.minimum(S[k + 2] - S[k + 1], CLIP - 1)
    d3 = np.minimum(S[k + 3] - S[k + 2], CLIP - 1)
    return ((d1 * CLIP + d2) * CLIP + d3).astype(np.int64), ok


def main():
    t0 = time.time()
    n_odd = W // 2
    start = X + 1
    assert start % 2 == 1
    base_pr = simple_sieve(int(math.isqrt(X + W)) + 2)
    pm = odd_window_mask(start, n_odd, base_pr, full_sieve=True)
    real_pos = np.nonzero(pm)[0].astype(np.int64)
    del pm
    small = base_pr[base_pr <= Z0]
    gv, _ = granville_points(start, n_odd, small, rng)
    model_pos = np.sort((gv - start) // 2).astype(np.int64)
    del gv
    log(f"X={X:.0e}: {len(real_pos):,} real primes, {len(model_pos):,} model points ({time.time() - t0:.0f}s)")
    out = {"X": X, "W": W, "Zs": [], "real": [], "model": [], "H": {}, "sqrtX": math.sqrt(X + W)}
    for z in ZS:
        if z > math.isqrt(X + W):
            continue
        sp = base_pr[(base_pr <= z) & (base_pr > 2)]
        R = odd_window_mask(start, n_odd, sp, full_sieve=False)
        S = np.nonzero(R)[0].astype(np.int64)
        del R
        rec = {}
        for name, pos in (("real", real_pos), ("model", model_pos)):
            if name == "model" and z > Z0:
                continue
            ctx, ok = features(S, pos[:-1])
            c = np.minimum(np.diff(pos), CMAX)  # odd steps = g/2
            idx = np.nonzero(ok)[0]
            ctx, c = ctx[idx], c[idx]
            vals = []
            for ch in np.array_split(np.arange(len(c)), NCHUNK):
                v, h = info(c[ch], ctx[ch], CLIP**3)
                vals.append(v)
            rec[name] = [float(np.mean(vals)), float(np.std(vals, ddof=1) / math.sqrt(NCHUNK)), float(h)]
        out["Zs"].append(z)
        out["real"].append(rec["real"])
        out["model"].append(rec.get("model"))
        log(f"z={z:>6}: real {rec['real'][0]:.3f}+-{rec['real'][1]:.3f} bits"
            + (f"  model {rec['model'][0]:.3f}+-{rec['model'][1]:.3f}" if "model" in rec else "")
            + f"   (H(gap class) = {rec['real'][2]:.3f}; survivors {len(S):,}) [{time.time() - t0:.0f}s]")
        json.dump(out, open(os.path.join(OUT, f"gap_info2_1e{round(math.log10(X))}.json"), "w"))
    log(f"done ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
