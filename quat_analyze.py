"""Analysis of quaternion-prime rigidity on S^3 (quat.rs output).

S(l) = E_c |sum_i U_l(<x_i, c>)|^2 / N   (= 1 for Poisson points; the set is invariant under the 384 signed permutations, so
only even l survive, and the Poisson value for a symmetric set is not 1: it is S_pois(l) computed with the same code).
We report
   R_set(l)  = S_set(l) / S_pois(l)          rigidity relative to uniform points (arbitrary lattice-shell structure included)
   r(l)      = S_primes(l) / S_granville(l)  what arithmetic adds beyond choosing random shells of rough odd numbers
and test the conductor heuristic for GL(2): r(l) * ln X ~ 2 ln l + c  (analytic conductor of weight l+2 forms ~ l^2).
"""

import json
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import plots

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "quat")
path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(OUT, "quat_x30000_q300.json")
d = json.load(open(path))
X = d["x"]
lnX = math.log(X)
sets = d["sets"]
l = np.array(sets["primes"]["l"], float)


def arr(name, key):
    return np.array(sets[name][key])


Sp, ep = arr("primes", "S"), arr("primes", "se")
Sq = arr("poisson", "S")
gnames = [k for k in sets if k.startswith("granville")]
print(f"X = {X}, Q = {d['q']} centers, l = 2..{int(l.max())}; N_full(primes) = {sets['primes']['n_full']:.3g}")
print("   l   S_primes   S_pois   R_primes   " + "   ".join(f"R_{g}" for g in gnames) + "   r(primes/" + gnames[-1] + ")")
rows = []
for i, li in enumerate(l):
    R = Sp[i] / Sq[i]
    Rg = [arr(g, "S")[i] / Sq[i] for g in gnames]
    r = Sp[i] / arr(gnames[-1], "S")[i]
    rows.append((li, Sp[i], Sq[i], R, Rg, r))
    if li % 8 == 0 or li < 12:
        print(f"{int(li):4d}  {Sp[i]:9.4f}  {Sq[i]:8.3f}  {R:8.4f}   " + "   ".join(f"{x:8.4f}" for x in Rg) + f"   {r:8.3f}")

# geometric-bin averages of the ratio r(l) to beat the few-mode noise at small l
edges = [2, 6, 12, 20, 30, 44, 64]
print("\nbinned ratio r(l) = S_primes / S_granville:   (l range: mean of r +- SE of the mean over l, ln X * r)")
xs, ys, es = [], [], []
for lo, hi in zip(edges[:-1], edges[1:]):
    sel = [(li, r) for li, _, _, _, _, r in rows if lo <= li < hi]
    if len(sel) < 2:
        continue
    rs = np.array([s[1] for s in sel])
    m, e = rs.mean(), rs.std(ddof=1) / math.sqrt(len(rs))
    xs.append(math.log(np.mean([s[0] for s in sel])))
    ys.append(lnX * m)
    es.append(lnX * e)
    print(f"  l in [{lo:2d},{hi:2d}): r = {m:.3f} +- {e:.3f}   ln X * r = {lnX * m:.2f} +- {lnX * e:.2f}")
xs, ys, es = map(np.array, (xs, ys, es))
if len(xs) >= 3:
    w = 1 / es**2
    A = np.vstack([xs, np.ones_like(xs)]).T
    cov = np.linalg.inv(A.T @ (w[:, None] * A))
    coef = cov @ A.T @ (w * ys)
    print(f"\nfit  ln X * r = a ln l + b:  a = {coef[0]:.2f} +- {math.sqrt(cov[0, 0]):.2f} (conductor heuristic: 2),  b = {coef[1]:.2f}")

fig, (a1, a2) = plt.subplots(1, 2, figsize=(13.5, 5), constrained_layout=True)
for g, col in zip(gnames, [plots.S2, plots.S3]):
    a1.plot(l, [arr(g, 'S')[i] / Sq[i] for i in range(len(l))], color=col, lw=1.2, ls="--", label=f"Random shells, {g}")
a1.plot(l, Sp / Sq, color=plots.S1, lw=1.6, marker="o", ms=3, label="Quaternion primes")
a1.axhline(1, color=plots.AXIS, lw=1)
a1.set_yscale("log")
a1.set_xlabel("Degree ℓ of the spherical harmonic")
a1.set_ylabel("S(ℓ) ÷ S_Poisson(ℓ)")
a1.set_title(f"Lattice shells are far more rigid than random points; primes slightly more so (X = {X})", fontsize=10)
a1.legend(fontsize=8)
a2.plot(l, np.array([r for *_, r in rows]), color=plots.S1, lw=1.0, marker="o", ms=3, label="S_primes / S_granville(z=%s)" % gnames[-1].split("z")[-1])
a2.axhline(1, color=plots.AXIS, lw=1)
a2.set_xscale("log")
a2.set_xlabel("Degree ℓ")
a2.set_ylabel("Primes ÷ random-shell model")
a2.set_title("What choosing the shells arithmetically adds", fontsize=10)
a2.legend(fontsize=8)
fig.savefig(os.path.join(OUT, "..", "19_quaternion_rigidity.png"), dpi=200, bbox_inches="tight")
