"""Var/mean at fixed arc sizes across nine fields: does it track ln(conductor) for primes but not for models?

For each m: regress Var/mean on lnQ = ln(|D| (w/2)^2) for primes, Granville z=1000, and the difference
primes - Granville (the part not explained by lattice + sieve). Errors per point ~ sqrt(2 m / N) * value.
"""
import json, math, os
import numpy as np
from scipy import stats

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
FIELDS = [(-4, 4, "gaussian_angles_1e9.json"), (-3, 6, "eisenstein_angles_1e9.json"),
          (-7, 2, "iq_D7_angles_1e9.json"), (-8, 2, "sqrt2_angles_1e9.json"), (-11, 2, "iq_D11_angles_1e9.json"),
          (-19, 2, "iq_D19_angles_1e9.json"), (-43, 2, "iq_D43_angles_1e9.json"),
          (-67, 2, "iq_D67_angles_1e9.json"), (-163, 2, "iq_D163_angles_1e9.json")]
R = {D: (w, json.load(open(os.path.join(OUT, f)))) for D, w, f in FIELDS}


def val(r, key, m):
    sv = r["sets"][key]["Sigma2"]
    ms = np.array([x["m"] for x in sv]); v = np.array([x["var"] / x["mean"] for x in sv])
    return float(np.interp(math.log(m), np.log(ms), v))


out = []
for m in (1000, 3000, 10000, 30000, 100000):
    lq, vp, vg, se = [], [], [], []
    for D, (w, r) in R.items():
        N = r["sets"]["primes"]["N"]
        lq.append(math.log(abs(D) * (w / 2) ** 2))
        p, g = val(r, "primes", m), val(r, "granville_z1000", m)
        vp.append(p); vg.append(g); se.append(math.sqrt(2 * m / N))
    lq, vp, vg, se = map(np.array, (lq, vp, vg, se))
    row = {"m": m}
    for lab, y, e in (("primes", vp, se * vp), ("granville", vg, se * vg), ("primes-granville", vp - vg, se * np.hypot(vp, vg))):
        wts = 1 / e**2
        A = np.vstack([lq, np.ones_like(lq)]).T
        W = np.diag(wts)
        cov = np.linalg.inv(A.T @ W @ A)
        coef = cov @ A.T @ W @ y
        chi2 = float(((y - A @ coef) ** 2 * wts).sum())
        rho = stats.spearmanr(lq, y).correlation
        row[lab] = {"slope": float(coef[0]), "se": float(math.sqrt(cov[0, 0])), "chi2_dof": chi2 / (len(y) - 2), "spearman": float(rho)}
    out.append(row)
    print(f"m={m:>6}: " + "  |  ".join(f"{k}: slope {row[k]['slope']:+.4f} ± {row[k]['se']:.4f} "
                                      f"({row[k]['slope'] / row[k]['se']:+.1f}σ, rho {row[k]['spearman']:+.2f}, chi2/dof {row[k]['chi2_dof']:.1f})"
                                      for k in ("primes", "granville", "primes-granville")))
print("\nLeading-order Hecke prediction for primes: d(Var/mean)/d lnQ ~ plateau/ln X ~ 0.885/20.7 = +0.043 (below the transition)")
json.dump(out, open(os.path.join(OUT, "conductor_fixed_m.json"), "w"), indent=1)
