"""Charts for the base study: cheap-test information per base, and the digit-feature null census."""

import json
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import plots

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
r = json.load(open(os.path.join(OUT, "base_study.json")))
f97 = r["digit_features"]
f1e4 = json.load(open(os.path.join(OUT, "base_study_features_z10007.json")))["digit_features"]
rows = r["bases"]

fig, (a, b) = plt.subplots(1, 2, figsize=(14, 5), constrained_layout=True, gridspec_kw={"width_ratios": [1.25, 1]})
bs = np.array([x["b"] for x in rows])
obs = np.array([x["cheap"]["obs"] for x in rows])
sv = np.array([x["survivors"] for x in rows])
f = r["base_rate"]
H = lambda p: -(p * np.log2(p) + (1 - p) * np.log2(1 - p))
ss = np.linspace(0.18, 0.36, 100)
a.plot(ss, H(f) - ss * H(f / ss), color=plots.INK2, lw=1.4, label="Theory: I = H(f) − s·H(f/s), f = prime density")
a.scatter(sv, obs, color=plots.S1, s=22, zorder=3, label="Observed, base b = 2 … 64 (n ≈ 10⁹)")
for bb in (2, 6, 10, 12, 16, 30, 34, 56, 64):
    i = list(bs).index(bb)
    a.annotate(f"b={bb}", (sv[i], obs[i]), textcoords="offset points", xytext=(5, 4), fontsize=8, color=plots.INK2)
a.set_xlabel("Survivor fraction s after the cheap tests (primes dividing b(b²−1) removed)")
a.set_ylabel("Bits about primality per number")
a.set_title("The base only matters through which small primes it makes cheap to test for", fontsize=10)
a.legend(fontsize=8, loc="upper right")
prim = r["primorial_bases"]
a.text(0.02, 0.05, "Primorial bases are not the best: b=30 → s=%.3f, b=210 → s=%.3f, b=2310 → s=%.3f\nbecause b±1 add few new primes. b=34 (2·3·5·7·11·17) is best up to 64." % (
    prim[1]["survivors"], prim[2]["survivors"], prim[3]["survivors"]), transform=a.transAxes, fontsize=8, color=plots.INK2)

labels = []
z97, z1e4 = [], []
for x97, x4 in zip(f97, f1e4):
    labels.append(f"{x97['kind']} b={x97['b']} mod {x97['m']}")
    z97.append(x97["z"])
    z1e4.append(x4["z"])
y = np.arange(len(labels))
b.barh(y - 0.2, z97, height=0.38, color=plots.S2, label="Population: no prime factor < 97")
b.barh(y + 0.2, z1e4, height=0.38, color=plots.S1, label="Population: no prime factor < 10⁴")
b.axvspan(-2, 2, color=plots.BAND, alpha=0.6, lw=0)
b.set_yticks(y)
b.set_yticklabels(labels, fontsize=8)
b.invert_yaxis()
b.set_xlabel("z-score of the feature's information about primality (null: 0)")
b.set_title("Digit features that are not residues: nothing beyond noise", fontsize=10)
b.legend(fontsize=8, loc="lower right")
fig.savefig(os.path.join(OUT, "17_base_study.png"), dpi=200, bbox_inches="tight")
print("ok", len(rows), "bases;", "max |z| strict:", max(abs(z) for z in z1e4), " max |z| z97:", max(abs(z) for z in z97))
print("base ranking by cheap-test info:", sorted(((round(o, 4), int(bb)) for o, bb in zip(obs, bs)), reverse=True)[:8])
