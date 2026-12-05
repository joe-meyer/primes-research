"""Granville model at a 'virtual' scale L, decoupled from where the integers come from.

Take real integers near BASE, keep those coprime to every prime <= Z, and accept each with
probability q = 1 / (L * candidate density). The result has density 1/L and k-point
correlations exactly (1/L)^k * S_Z(H): Hardy-Littlewood with the singular series truncated at Z.
Measure k * Cov(g_n, g_{n+k}) / L for k = 1..KMAX at several L, reusing each sieved window.
"""

import json
import math
import os
import sys
import time

import numpy as np

from experiments import odd_window_mask, simple_sieve

BASE = 10**12
W = 10**9
Z = 10_000
KMAX = 8
LS = [25, 50, 100, 200]
NWIN = int(sys.argv[1]) if len(sys.argv) > 1 else 40
SEED = 777
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "granville_virtual.json")


def main():
    rng = np.random.default_rng(SEED)
    small = simple_sieve(Z)
    acc = {L: {"n": 0, "s1": 0.0, "s2": 0.0, "lag": np.zeros(KMAX + 1), "lagn": np.zeros(KMAX + 1),
               "lag_s1a": np.zeros(KMAX + 1), "lag_s1b": np.zeros(KMAX + 1)} for L in LS}
    t0 = time.time()
    for w_i in range(NWIN):
        start = BASE + w_i * W + 1
        n = W // 2
        mask = odd_window_mask(start, n, small, full_sieve=False)
        cand = np.nonzero(mask)[0]
        del mask
        dens = len(cand) / (2 * n)  # candidates per integer
        u = rng.random(len(cand))
        for L in LS:
            q = 1.0 / (L * dens)
            assert q <= 1
            pts = 2 * cand[u < q].astype(np.int64)
            u_redraw = None
            g = np.diff(pts).astype(np.float64)
            a = acc[L]
            a["n"] += len(g)
            a["s1"] += g.sum()
            a["s2"] += (g * g).sum()
            for k in range(1, KMAX + 1):
                a["lag"][k] += float((g[:-k] * g[k:]).sum())
                a["lagn"][k] += len(g) - k
                a["lag_s1a"][k] += float(g[:-k].sum())
                a["lag_s1b"][k] += float(g[k:].sum())
            # fresh uniforms per L would be cleaner; reusing u makes the L-samples nested
            # (thinnings of one another), which is fine for per-L estimates.
        if (w_i + 1) % 5 == 0 or w_i == NWIN - 1:
            print(f"[{time.time() - t0:6.0f}s] window {w_i + 1}/{NWIN}", flush=True)
            res = {}
            for L in LS:
                a = acc[L]
                mean = a["s1"] / a["n"]
                var = a["s2"] / a["n"] - mean**2
                kc = []
                for k in range(1, KMAX + 1):
                    cov = a["lag"][k] / a["lagn"][k] - (a["lag_s1a"][k] / a["lagn"][k]) * (a["lag_s1b"][k] / a["lagn"][k])
                    kc.append(k * cov / L)
                se1 = var / math.sqrt(a["n"]) / L  # approx SE of Cov/L at lag 1
                res[L] = {"n": a["n"], "mean": mean, "var": var, "var_over_L2": var / L**2,
                          "kcov_over_L": kc, "se_lag1": se1}
                print(f"   L={L:>3}: n={a['n']:>11,} mean={mean:7.3f} V/L^2={var / L**2:.4f} "
                      f"k*Cov/L: " + " ".join(f"{x:+.3f}" for x in kc[:5]) + f"  (lag-1 SE {se1:.4f})", flush=True)
            with open(OUT, "w") as f:
                json.dump({"base": BASE, "W": W, "Z": Z, "windows": w_i + 1, "results": res}, f)


if __name__ == "__main__":
    main()
