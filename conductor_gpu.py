"""Conductor analysis on the GPU histograms (X = 1e11, nine fields, six dyadic rings each).

Inputs (copied from the laptop): out/gpu/hist_D<|D|>_1e11.json (counts, floors) and
out/gpu/hist_D<|D|>_1e11.arcvar.json (Var and mean of arc counts at every bin position).
Sets: 0 = primes, 1.. = Granville models in the run's z order.

For ring r (independent realization) and arc size m = c * sqrt(N_r), take Var/mean for each set by
log-interpolation. Across the nine fields, regress on lnQ = ln(|D| (w/2)^2):
  - primes, each model, and primes - model (paired in the same field and ring).
Each ring gives one slope; report the mean slope over rings with the ring-to-ring standard error.
Also: primes vs the matched model's independent-selection floor per ring (paired), in sigma.
"""

import json
import math
import os
import sys

import numpy as np

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "gpu")
E = sys.argv[1] if len(sys.argv) > 1 else "1e11"
FIELDS = [(-4, 4), (-3, 6), (-7, 2), (-8, 2), (-11, 2), (-19, 2), (-43, 2), (-67, 2), (-163, 2)]
CS = [0.3, 1, 3, 10, 30, 100]


def load(d):
    meta = json.load(open(os.path.join(OUT, f"hist_D{abs(d)}_{E}.json")))
    av = json.load(open(os.path.join(OUT, f"hist_D{abs(d)}_{E}.arcvar.json")))
    return meta, av


def vm_at(slot, m):
    mean = np.array(slot["mean"])
    var = np.array(slot["var"])
    ok = mean > 0
    return float(np.interp(math.log(m), np.log(mean[ok]), (var / np.where(mean > 0, mean, 1))[ok]))


data = {}
for d, w in FIELDS:
    try:
        data[d] = (w, *load(d))
    except FileNotFoundError:
        print(f"missing D={d}, skipped")
fields = list(data)
if len(fields) < 3:
    sys.exit("need at least three fields")
meta0 = data[fields[0]][1]
z = meta0["z"]
nz = len(z)
rings = meta0["rings"]
lnq = np.array([math.log(abs(d) * (data[d][0] / 2) ** 2) for d in fields])
print(f"X={E}, fields {fields}, z={z}, rings={rings}")

results = {"X": E, "fields": fields, "z": z, "by_c": []}
for c in CS:
    row = {"c": c}
    slopes = {k: [] for k in ["primes"] + [f"z{zz}" for zz in z] + [f"primes-z{zz}" for zz in z]}
    below = {zz: [] for zz in z}
    for r in range(rings):
        vals = {k: [] for k in slopes}
        for d in fields:
            w, meta, av = data[d]
            slots = {(s["slot"], s["set"]): s for s in av["slots"]}
            Nr = slots[(r, 0)]["N"]
            m = c * math.sqrt(Nr)
            vp = vm_at(slots[(r, 0)], m)
            vals["primes"].append(vp)
            for j, zz in enumerate(z):
                vg = vm_at(slots[(r, 1 + j)], m)
                vals[f"z{zz}"].append(vg)
                vals[f"primes-z{zz}"].append(vp - vg)
                fl = meta["floors_ring_major"][r * nz + j]
                below[zz].append(fl - vp)
        for k, v in vals.items():
            slopes[k].append(np.polyfit(lnq, np.array(v), 1)[0])
    for k, s in slopes.items():
        s = np.array(s)
        row[k] = {"slope": float(s.mean()), "se": float(s.std(ddof=1) / math.sqrt(len(s))), "per_ring": s.tolist()}
    for zz in z:
        b = np.array(below[zz])  # fields x rings, flattened
        row[f"floor_minus_primes_z{zz}"] = {"mean": float(b.mean()), "se": float(b.std(ddof=1) / math.sqrt(len(b))),
                                           "frac_fields_rings_below": float((b > 0).mean())}
    results["by_c"].append(row)
    line = f"m = {c:>5} sqrtN_r | primes slope {row['primes']['slope']:+.4f} +- {row['primes']['se']:.4f}"
    for zz in z:
        k = f"primes-z{zz}"
        line += f" | primes-z{zz}: {row[k]['slope']:+.4f} +- {row[k]['se']:.4f} ({row[k]['slope'] / row[k]['se']:+.1f} sig)"
    print(line)
print("\nLeading-order Hecke slope (below the transition): plateau / ln X_ring ~ 0.885 / ln(X)")
json.dump(results, open(os.path.join(OUT, f"conductor_gpu_{E}.json"), "w"), indent=1)
