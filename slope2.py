"""Test the 2 ln K law for prime-angle rigidity on the GPU histograms.

Prediction (Rudnick-Waxman; Chen et al. with the leading terms): for 1 << K << sqrt(X), in a norm window
where ln N is nearly constant,
    Var/mean (Lambda-weighted)  =  2 ln K - kappa ,   i.e.   y := (Var/mean) * ln X_r  =  2 ln K - kappa,
with kappa a constant that depends on the field and the window (lower-order terms).
Test: fit y vs ln K and check the slope = 2; compare with the independent-selection sieve models (which
flatten at their floor and should not show slope 2). Also: with slope fixed to 2, extract kappa per field and
ring, and look at how it depends on X_r and on the field.

Arcs of whole bins: K = bins / L_bins exactly. Ring r holds norms in (X/2^(r+1), X/2^r]; the effective
ln N over primes is ln(hi) - 0.307 (uniform n on (hi/2, hi]).
"""

import json
import math
import os
import sys

import numpy as np

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "gpu")
E = sys.argv[1] if len(sys.argv) > 1 else "1e11"
FIELDS_CN1 = [(-4, 4), (-3, 6), (-7, 2), (-8, 2), (-11, 2), (-19, 2), (-43, 2), (-67, 2), (-163, 2)]
FIELDS_CNH = [(-15, 2), (-20, 2), (-23, 2), (-24, 2), (-31, 2), (-35, 2), (-39, 2), (-40, 2), (-47, 2), (-84, 2), (-55, 2), (-120, 2), (-68, 2), (-132, 2), (-56, 2), (-195, 2), (-59, 2), (-83, 2), (-79, 2), (-103, 2), (-87, 2), (-71, 2), (-95, 2), (-119, 2), (-104, 2), (-187, 2), (-232, 2), (-267, 2), (-403, 2), (-427, 2)]  # class number 2..5
SET = sys.argv[2] if len(sys.argv) > 2 else "cn1"
FIELDS = {"cn1": FIELDS_CN1, "cnh": FIELDS_CNH, "all": FIELDS_CN1 + FIELDS_CNH}[SET]
SUF = "" if SET == "cn1" else f"_{SET}"
if os.environ.get("KHI_ABS"):
    SUF += f"_abs{os.environ['KHI_ABS']}"
KLO = 30.0
KHI_FRAC = 0.1  # fit K up to KHI_FRAC * sqrt(N_ring) * 3.3 (well below the bend at ~3.3 sqrt(N))


def load(d):
    meta = json.load(open(os.path.join(OUT, f"hist_D{abs(d)}_{E}.json")))
    av = json.load(open(os.path.join(OUT, f"hist_D{abs(d)}_{E}.arcvar.json")))
    return meta, av


def wls(x, y, e, fix_slope=None):
    w = 1.0 / e**2
    if fix_slope is not None:
        b = float((w * (y - fix_slope * x)).sum() / w.sum())
        return fix_slope, b, 0.0, float(1 / math.sqrt(w.sum()))
    A = np.vstack([x, np.ones_like(x)]).T
    cov = np.linalg.inv(A.T @ (w[:, None] * A))
    coef = cov @ A.T @ (w * y)
    return float(coef[0]), float(coef[1]), float(math.sqrt(cov[0, 0])), float(math.sqrt(cov[1, 1]))


rows = []
for d, w_units in FIELDS:
    try:
        meta, av = load(d)
    except FileNotFoundError:
        print(f"missing D={d}")
        continue
    X = meta["X"]
    bins = meta["bins"]
    z = meta["z"]
    slots = {(s["slot"], s["set"]): s for s in av["slots"]}
    for r in range(meta["rings"]):
        hi = X / 2**r
        lnX = math.log(hi) - 0.307
        for si, name in enumerate(["primes"] + [f"z{zz}" for zz in z]):
            s = slots[(r, si)]
            N = s["N"]
            Ls = np.array(s["L"], float)
            mean = np.array(s["mean"])
            var = np.array(s["var"])
            K = bins / Ls
            vm = var / mean
            y = vm * lnX
            err = np.sqrt(2.0 / K) * y
            khi = KHI_FRAC * 3.3 * math.sqrt(N)
            if os.environ.get("KHI_ABS"):
                khi = float(os.environ["KHI_ABS"])  # same absolute K window for every field and ring
            sel = (K >= KLO) & (K <= khi)
            if sel.sum() < 4:
                continue
            x = np.log(K[sel])
            sl, ic, sl_e, ic_e = wls(x, y[sel], err[sel])
            _, kap, _, kap_e = wls(x, y[sel], err[sel], fix_slope=2.0)
            rows.append({"D": d, "w": w_units, "ring": r, "set": name, "lnX": lnX, "N": N, "nK": int(sel.sum()),
                         "slope": sl, "slope_e": sl_e, "icpt": ic, "kappa2": -kap, "kappa2_e": kap_e,
                         "Kmin": float(K[sel].min()), "Kmax": float(K[sel].max())})

sets = sorted({r["set"] for r in rows}, key=lambda s: (s != "primes", s))
fields = sorted({r["D"] for r in rows}, key=lambda d: -d)
print(f"X = {E}: fit of y = (Var/mean) ln X_r against ln K for K in [{KLO:.0f}, {KHI_FRAC * 3.3:.2f} sqrt(N_ring)]\n")
print("Slope in ln K (prediction for primes: 2), mean over the 6 rings +- ring-to-ring SE")
print("   D  " + "".join(f"{s:>22}" for s in sets))
summary = {}
for d in fields:
    line = f"{d:5d} "
    for s in sets:
        v = np.array([r["slope"] for r in rows if r["D"] == d and r["set"] == s])
        m, e = (v.mean(), v.std(ddof=1) / math.sqrt(len(v))) if len(v) > 1 else (float("nan"),) * 2
        summary.setdefault(s, []).append((d, m, e))
        line += f"{m:14.3f} +-{e:5.3f}  "
    print(line)
print("\nAll-field mean slope:")
for s in sets:
    ms = np.array([t[1] for t in summary[s]])
    es = np.array([t[2] for t in summary[s]])
    wts = 1 / es**2
    print(f"  {s:>8}: {np.average(ms, weights=wts):.3f} +- {1 / math.sqrt(wts.sum()):.3f}   (fields' range {ms.min():.2f}..{ms.max():.2f})")

print("\nkappa (slope fixed at 2): y = 2 ln K - kappa; for primes, by ring (rows = fields, cols = rings 0..5; ln X_r in header)")
hdr = sorted({(r["ring"], r["lnX"]) for r in rows})
print("   D  " + "".join(f"{lx:9.2f}" for _, lx in hdr))
for d in fields:
    vals = [next((r["kappa2"] for r in rows if r["D"] == d and r["set"] == "primes" and r["ring"] == ri), float("nan")) for ri, _ in hdr]
    print(f"{d:5d} " + "".join(f"{v:9.3f}" for v in vals))
json.dump(rows, open(os.path.join(OUT, f"slope2_{E}{SUF}.json"), "w"), indent=1)
