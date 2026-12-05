"""Compare against Rubino (Zenodo 20558075, June 2026), Theorem 5.1.

Rubino: -C(k,L) k L -> gamma - gamma^2/pi ~= 0.471 for every k (C = autocorrelation).
Ours  : Cov(g_n, g_{n+k}) ~ -L/(2k) for large k (from Montgomery-Soundararajan), so
        -C(k,L) k L = -k Cov L / V -> 1/2.

Part 1: pool k*Cov/L by lag bin over our five 1e9-wide windows (1e9..1e13).
Part 2: recompute at L = 21 two ways:
        (a) Rubino's method: one unit-width log window [e^(L-1/2), e^(L+1/2)], centred by
            the window's global mean, normalized by its global variance;
        (b) narrow sub-windows (local mean), to measure the bias from mean drift.
"""

import json
import math
import os

import numpy as np

from experiments import acf, odd_window_mask, simple_sieve

GAMMA = 0.5772156649015329
RUBINO = GAMMA - GAMMA**2 / math.pi
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")

BINS = [(1, 1), (2, 2), (3, 3), (4, 5), (6, 10), (11, 30), (31, 100), (101, 300), (301, 1000)]


def part1():
    d = json.load(open(os.path.join(OUT, "hl_acf.json")))
    rows = [r for r in d["rows"] if r["X"] >= 10**9]
    print("Part 1: k*Cov/L pooled over windows at 1e9..1e13 (inverse-variance weighted)")
    print(f"  ours predicts -0.5 for large k; Rubino's k-independent constant corresponds to "
          f"-{RUBINO:.4f} * V/L^2 (about -{RUBINO * 0.8:.3f} at these L)")
    res = []
    for lo, hi in BINS:
        ms, ws, rub = [], [], []
        for r in rows:
            a = np.array(r["acf"])
            L, v, se = r["L"], r["var_g"], 1 / math.sqrt(r["n"])
            k = np.arange(lo, hi + 1)
            m = float((k * a[k] * v / L).mean())
            e = math.sqrt(float((k**2).sum())) / len(k) * se * v / L
            ms.append(m)
            ws.append(1 / e**2)
            rub.append(-RUBINO * v / L**2)
        ms, ws = np.array(ms), np.array(ws)
        m = float((ms * ws).sum() / ws.sum())
        e = float(1 / math.sqrt(ws.sum()))
        r_pred = float(np.mean(rub))
        chi2 = float((((ms - m) ** 2) * ws).sum())
        res.append({"lo": lo, "hi": hi, "mean": m, "se": e, "rubino_equiv": r_pred})
        print(f"  k={lo:>4}-{hi:<4}: {m:+.4f} ± {e:.4f}  "
              f"(vs -0.5: {(m + 0.5) / e:+5.1f}σ; vs Rubino-equivalent {r_pred:+.3f}: "
              f"{(m - r_pred) / e:+5.1f}σ; scale-consistency chi2={chi2:.1f}/4)")
    # combined large-k estimate, k >= 4
    big = [x for x in res if x["lo"] >= 4]
    w = np.array([1 / x["se"] ** 2 for x in big])
    m = float((np.array([x["mean"] for x in big]) * w).sum() / w.sum())
    e = float(1 / math.sqrt(w.sum()))
    rp = float(np.mean([x["rubino_equiv"] for x in big]))
    print(f"  k >= 4 combined: {m:+.4f} ± {e:.4f}  (vs -0.5: {(m + 0.5) / e:+.1f}σ; "
          f"vs Rubino-equivalent {rp:+.3f}: {(m - rp) / e:+.1f}σ)")
    return res, (m, e, rp)


def part2(Lc=21.0, maxlag=60, sub=64):
    lo_x, hi_x = int(math.exp(Lc - 0.5)), int(math.exp(Lc + 0.5))
    start = lo_x | 1
    n = (hi_x - start) // 2
    base = simple_sieve(int(math.isqrt(hi_x)) + 2)
    mask = odd_window_mask(start, n, base, full_sieve=True)
    p = start + 2 * np.nonzero(mask)[0].astype(np.int64)
    del mask
    g = np.diff(p).astype(np.float64)
    N = len(g)
    # (a) Rubino-style: global mean and variance over the unit-width log window
    V = float(g.var())
    a_glob = acf(g, maxlag)  # acf() centres by the global mean; normalized by lag-0
    # (b) local: split into `sub` consecutive blocks, centre each by its own mean,
    #     then average the block covariances
    cov_loc = np.zeros(maxlag + 1)
    var_loc = 0.0
    for blk in np.array_split(g, sub):
        x = blk - blk.mean()
        m = len(x)
        f = np.fft.rfft(x, 1 << (2 * m - 1).bit_length())
        r = np.fft.irfft(f * np.conj(f))[: maxlag + 1] / m
        cov_loc += r * m
        var_loc += r[0] * m
    cov_loc /= N
    var_loc /= N
    lnp = np.log(p[:-1].astype(np.float64))
    drift_var = float(lnp.var())
    print(f"\nPart 2: unit-width log window at L={Lc}: [{lo_x:.3e}, {hi_x:.3e}], {N:,} gaps")
    print(f"  global variance V = {V:.3f} (Rubino's table, L=21: 338.2376); "
          f"mean of local variances = {var_loc:.3f}; Var(ln p) over window = {drift_var:.4f}")
    print("   k | Rubino-style -C*kL | local -C*kL | diff | predicted drift bias k*L*Var(ln p)/V")
    out = []
    for k in [1, 2, 3, 4, 5, 8, 10, 15, 20, 30, 40, 60]:
        rg = -a_glob[k] * k * Lc
        rl = -(cov_loc[k] / var_loc) * k * Lc
        bias = k * Lc * drift_var / V
        out.append({"k": k, "global": rg, "local": rl, "bias_pred": bias})
        print(f"  {k:>3} | {rg:18.4f} | {rl:11.4f} | {rl - rg:+.4f} | {bias:+.4f}")
    return {"L": Lc, "N": N, "V_global": V, "drift_var": drift_var, "rows": out,
            "acf_global": a_glob.tolist(), "cov_local": cov_loc.tolist(), "var_local": var_loc}


if __name__ == "__main__":
    r1, comb = part1()
    r2 = part2()
    with open(os.path.join(OUT, "rubino_compare.json"), "w") as f:
        json.dump({"pooled": r1, "combined_k_ge_4": comb, "window_test": r2}, f)
