"""Chi-square agreement of Gaussian vs Eisenstein curves (primes, and Granville z=1000) at X=1e9.

Uses arcs with K >= 20, every 3rd m point to limit overlap between neighbouring arc sizes.
Error per point: sqrt(2/K) * value for each system (single-realization variance estimate).
"""
import json, math, os
import numpy as np
from scipy import stats

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
g = json.load(open(os.path.join(OUT, "gaussian_angles_1e9.json")))
e = json.load(open(os.path.join(OUT, "eisenstein_angles_1e9.json")))
for key in ["primes", "granville_z1000", "granville_z100", "cramer2d"]:
    rows = []
    for i, (a, b) in enumerate(zip(g["sets"][key]["Sigma2"], e["sets"][key]["Sigma2"])):
        N = g["sets"][key]["N"]
        K = N / a["m"]
        if K < 20 or a["m"] < 1000 or i % 3:
            continue
        va, vb = a["var"] / a["mean"], b["var"] / b["mean"]
        se = math.sqrt(2 / K) * math.hypot(va, vb)
        rows.append((a["m"], va, vb, (va - vb) / se))
    z = np.array([r[3] for r in rows])
    chi2 = float((z**2).sum())
    print(f"{key:>16}: {len(z)} arc sizes (m>=1000), chi2={chi2:.1f}, p={stats.chi2.sf(chi2, len(z)):.3g}, "
          f"max|z|={np.abs(z).max():.1f}, mean diff G-E = {np.mean([r[1]-r[2] for r in rows]):+.3f}")
