"""Significance tests on the full-run results."""

import json
import math

import numpy as np
from scipy import stats

rs = [json.load(open(f"out/results_1e{e}.json")) for e in (9, 11, 13)]


def tag(r):
    return f"1e{round(math.log10(r['X']))}"


print("DET Welch t-tests (primes minus model):")
for r in rs:
    p = np.array(r["rqa"]["primes"]["det"])
    out = []
    for k in ["shuffled", "granville_z10000", "granville_z100"]:
        q = np.array(r["rqa"][k]["det"])
        t = stats.ttest_ind(p, q, equal_var=False)
        out.append(f"{k}: d={p.mean() - q.mean():+.4f} t={t.statistic:+.1f} p={t.pvalue:.2g}")
    print(" ", tag(r), " | ".join(out))

print("Lag-1 decay exponent c in |rho1| ~ (ln p)^-c:")
L = np.log([r["ln_mid"] for r in rs])
for k in ["primes", "granville_z10000", "granville_z100"]:
    rho = [r["acf"][k]["acf"][1] for r in rs]
    c = -np.polyfit(L, np.log(-np.array(rho)), 1)[0]
    print(f"  {k}: c={c:.3f} rho1={[round(x, 4) for x in rho]}")

print("rho1(primes) - rho1(granville z=1e4), in noise units:")
for r in rs:
    se = math.sqrt(2 / r["acf"]["primes"]["n"])
    d = r["acf"]["primes"]["acf"][1] - r["acf"]["granville_z10000"]["acf"][1]
    print(f"  {tag(r)}: {d:+.5f} ({d / se:+.2f} sigma)")

print("Lag-matrix z-scores, primes vs granville z=1e4 (even gaps <= 60, cells with >= 400 counts):")
for r in rs:
    jp = np.array(r["lag"]["primes"]["joint"])
    jz = np.array(r["lag"]["granville_z10000"]["joint"])
    s = r["counts"]["primes"] / r["counts"]["granville_z10000"]
    ev = np.arange(2, 61, 2)
    a, b = jp[np.ix_(ev, ev)], jz[np.ix_(ev, ev)]
    m = (a + b) >= 400
    z = ((a - s * b) / np.sqrt(a + s * s * b))[m]
    chi2 = float((z**2).sum())
    print(f"  {tag(r)}: cells={m.sum()} max|z|={np.abs(z).max():.2f} |z|>3: {(np.abs(z) > 3).sum()} "
          f"std(z)={z.std():.3f} chi2={chi2:.0f} (df {m.sum()}, p={stats.chi2.sf(chi2, m.sum()):.2g})")
