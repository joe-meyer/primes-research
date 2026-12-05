"""Test a Hardy-Littlewood prediction for the autocorrelation of prime gaps.

Derivation (heuristic; uses Montgomery-Soundararajan's variance under HL):

  Var(#primes in (x, x+H]) ~ (H/L) * (1 - (ln H - B)/L),  L = ln x,  B = 1 - gamma - ln(2 pi)

  For S_k = g_n + ... + g_{n+k-1}, point-process duality gives
  Var(S_k) ~ L^2 * Var(count in an interval of length kL)
           = k L (L - ln k - ln L + B).

  Var(S_k) = k s^2 + 2 sum_{j<k} (k-j) c_j, so c_k is half the second difference
  in k. Only -L k ln k has curvature, so with d^2/dk^2 (k ln k) = 1/k:

      c_k = Cov(g_n, g_{n+k}) ~ -L / (2k)
      s^2 = Var(g)            ~ L (L - ln L + B)
      rho_k                   ~ -1 / (2k (L - ln L + B))

Effective exponent of |rho_1| in L: c(L) = (L - 1) / (L - ln L + B), which tends to 1.
"""

import json
import math
import os

import numpy as np

from experiments import acf, odd_window_mask, simple_sieve

GAMMA = 0.5772156649015329
B = 1 - GAMMA - math.log(2 * math.pi)
MAXLAG = 1000
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")

# (start of window, width): small scales use [X, 2X), large ones a 1e9 window.
WINDOWS = [(10**6, 10**6), (10**7, 10**7), (10**8, 10**8), (10**9, 10**9), (10**10, 10**9),
           (10**11, 10**9), (10**12, 10**9), (10**13, 10**9)]


def predicted_rho(k, L):
    return -1.0 / (2 * k * (L - math.log(L) + B))


def main():
    base = simple_sieve(int(math.isqrt(WINDOWS[-1][0] + WINDOWS[-1][1])) + 2)
    rows = []
    for X, W in WINDOWS:
        start = X + 1
        mask = odd_window_mask(start, W // 2, base, full_sieve=True)
        p = start + 2 * np.nonzero(mask)[0].astype(np.int64)
        del mask
        g = np.diff(p)
        lnp = np.log(p[:-1].astype(np.float64))
        L = float(lnp.mean())
        x = g / lnp
        a = acf(x, MAXLAG)
        # raw-gap variance and lag-1 covariance; ln p barely varies in the 1e9 windows
        gc = g - g.mean()
        var_g = float(gc.var())
        cov1 = float(np.mean(gc[:-1] * gc[1:]))
        rows.append({"X": X, "W": W, "n": int(len(g)), "L": L, "mean_gap": float(g.mean()),
                     "var_g": var_g, "cov1": cov1, "acf": a.tolist()})
        print(f"X=1e{round(math.log10(X))}: n={len(g):,} L={L:.3f} rho1={a[1]:+.5f} "
              f"pred={predicted_rho(1, L):+.5f} ratio={a[1] / predicted_rho(1, L):.4f} "
              f"var={var_g:.1f} pred_var={L * (L - math.log(L) + B):.1f} "
              f"cov1/L={cov1 / L:+.4f} (pred -0.5)", flush=True)
    with open(os.path.join(OUT, "hl_acf.json"), "w") as f:
        json.dump({"B": B, "rows": rows}, f)


if __name__ == "__main__":
    main()
