"""How much can be known about the next prime gap from the wheel (p mod M) and the previous gaps?

For a window of primes near X: gap classes c = min(g/2, CMAX) (g even); bits of information about the next gap
class from  r = p mod M  and from the previous gap classes, plug-in with a bias correction from a permutation
control, for the real primes and for the Granville model at z = 10^4 (same density; its correlations are exactly the
Hardy-Littlewood singular series cut at z), and for the Cramer model (independent, no wheel).
Also writes the mean next gap / ln p by residue class mod 210 and mod 2310 for the chart.
"""

import json
import math
import os
import sys
import time

import numpy as np

from experiments import cramer_points, granville_points, odd_window_mask, simple_sieve

X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**11
W = int(float(sys.argv[2])) if len(sys.argv) > 2 else 4 * 10**8
MODS = [6, 30, 210, 2310, 30030]
CMAX = 40
NCHUNK = 8
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
rng = np.random.default_rng(777)


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def entropy_bits(counts):
    c = counts[counts > 0].astype(np.float64)
    p = c / c.sum()
    return float(-(p * np.log2(p)).sum())


def info(label, ctx, nctx):
    """I(label; ctx) in bits, plug-in, plus a permutation estimate of the bias (mean over 3 shuffles)."""
    n = len(label)
    joint = np.bincount(ctx.astype(np.int64) * (CMAX + 1) + label, minlength=nctx * (CMAX + 1)).reshape(nctx, CMAX + 1)
    h_l = entropy_bits(joint.sum(0))
    h_c = entropy_bits(joint.sum(1))
    h_j = entropy_bits(joint.ravel())
    obs = h_l + h_c - h_j
    perm = []
    for _ in range(3):
        jp = np.bincount(ctx[rng.permutation(n)].astype(np.int64) * (CMAX + 1) + label, minlength=nctx * (CMAX + 1))
        perm.append(h_l + h_c - entropy_bits(jp))
    return float(obs), float(np.mean(perm)), h_l


def points_real(base_pr):
    start = X + 1
    mask = odd_window_mask(start, W // 2, base_pr, full_sieve=True)
    return start + 2 * np.nonzero(mask)[0].astype(np.int64)


def analyze(p, name):
    """p: sorted primes (int64). Returns dict of information measures with chunk-to-chunk spread."""
    g = np.diff(p)
    pp = p[:-1]
    c = np.minimum(g // 2, CMAX).astype(np.int64)
    out = {"name": name, "n": int(len(g)), "H_gap_class_bits": None, "by_mod": {}, "heat": {}}
    prev = np.concatenate([[0], c[:-1]])
    ctx_prev = np.minimum(prev, 15)
    for M in MODS:
        res_ = (pp % M).astype(np.int64)
        row = {}
        chunks = np.array_split(np.arange(len(c)), NCHUNK)
        vals_r, vals_rp = [], []
        for ch in chunks:
            ir, br, hl = info(c[ch], res_[ch], M)
            vals_r.append(ir - br)
            irp, brp, _ = info(c[ch], res_[ch] * 16 + ctx_prev[ch], M * 16)
            vals_rp.append(irp - brp)
        row["I_residue"] = [float(np.mean(vals_r)), float(np.std(vals_r, ddof=1) / math.sqrt(NCHUNK))]
        row["I_residue_prevgap"] = [float(np.mean(vals_rp)), float(np.std(vals_rp, ddof=1) / math.sqrt(NCHUNK))]
        out["by_mod"][str(M)] = row
    ip, bp, hl = info(c, ctx_prev, 16)
    out["I_prevgap"] = float(ip - bp)
    out["H_gap_class_bits"] = hl
    lnp = np.log(pp.astype(np.float64))
    for M in (210, 2310):
        res_ = (pp % M).astype(np.int64)
        s = np.bincount(res_, weights=g / lnp, minlength=M)
        n = np.bincount(res_, minlength=M)
        out["heat"][str(M)] = {"mean_gap_over_ln": (s / np.maximum(n, 1)).tolist(), "count": n.tolist()}
    return out


def main():
    t0 = time.time()
    base_pr = simple_sieve(int(math.isqrt(X + W)) + 2)
    real = points_real(base_pr)
    log(f"X={X:.0e}: {len(real):,} real primes ({time.time() - t0:.0f}s)")
    results = {"X": X, "W": W, "cmax": CMAX, "mods": MODS, "sets": {}}
    small = base_pr[base_pr <= 10000]
    gr, cz = granville_points(X + 1, W // 2, small, rng)
    gr = np.sort(gr)
    cr = np.sort(cramer_points(X + 1, X + 1 + W, rng))
    for name, pts in (("primes", real), ("granville_z1e4", gr), ("cramer", cr)):
        r = analyze(pts, name)
        results["sets"][name] = r
        log(f"{name:>15}: n={r['n']:,}  H(gap class) = {r['H_gap_class_bits']:.3f} bits; I(prev gap) = {r['I_prevgap']:.4f}; "
            + "; ".join(f"M={M}: {r['by_mod'][str(M)]['I_residue'][0]:.4f}+-{r['by_mod'][str(M)]['I_residue'][1]:.4f}"
                        for M in MODS))
        json.dump(results, open(os.path.join(OUT, f"gap_info_1e{round(math.log10(X))}.json"), "w"))
    log(f"done ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
