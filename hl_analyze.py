"""Analysis and charts for hl_acf.py output."""

import json
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import plots  # shared palette and rcParams

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
d = json.load(open(os.path.join(OUT, "hl_acf.json")))
B = d["B"]
rows = [r for r in d["rows"] if r["n"] > 10**6]


def D(L):
    return L - math.log(L) + B


BINS = [(1, 1), (2, 2), (3, 3), (4, 5), (6, 10), (11, 30), (31, 100), (101, 300), (301, 1000)]


def binned(r):
    """Mean of k * c_k / L per lag bin, with standard error. Prediction: -1/2."""
    a = np.array(r["acf"])
    L, v, se = r["L"], r["var_g"], 1 / math.sqrt(r["n"])
    out = []
    for lo, hi in BINS:
        k = np.arange(lo, hi + 1)
        vals = k * a[k] * v / L
        err = math.sqrt(float((k**2).sum())) / len(k) * se * v / L
        out.append((lo, hi, float(vals.mean()), err))
    return out


def table():
    lines = ["k * Cov(g_n, g_n+k) / L by lag bin (prediction: -0.5), mean ± SE", ""]
    lines.append("| window | " + " | ".join(f"k={lo}" if lo == hi else f"k={lo}–{hi}" for lo, hi in BINS) + " |")
    lines.append("|---" * (len(BINS) + 1) + "|")
    for r in rows:
        cells = [f"{m:+.3f} ± {e:.3f}" for _, _, m, e in binned(r)]
        lines.append(f"| 10^{round(math.log10(r['X']))} | " + " | ".join(cells) + " |")
    lines.append("")
    lines.append("| window | L | ρ₁ observed | ρ₁ predicted | ratio | Var(g) observed | Var(g) predicted |")
    lines.append("|---|---|---|---|---|---|---|")
    for r in rows:
        a1 = r["acf"][1]
        p1 = -1 / (2 * D(r["L"]))
        lines.append(f"| 10^{round(math.log10(r['X']))} | {r['L']:.3f} | {a1:+.5f} | {p1:+.5f} | {a1 / p1:.4f} | "
                     f"{r['var_g']:.1f} | {r['L'] * D(r['L']):.1f} |")
    text = "\n".join(lines)
    with open(os.path.join(OUT, "hl_acf_summary.md"), "w", encoding="utf-8") as f:
        f.write(text)
    print(text)


def chart_tail():
    fig, ax = plt.subplots(figsize=(8.5, 4.6))
    colors = {9: plots.S1, 11: plots.S2, 13: plots.S3}
    for r in rows:
        e = round(math.log10(r["X"]))
        if e not in colors:
            continue
        bs = binned(r)
        kc = [math.sqrt(lo * hi) for lo, hi, _, _ in bs]
        m = [x[2] for x in bs]
        err = [2 * x[3] for x in bs]
        ax.errorbar(kc, m, yerr=err, color=colors[e], marker="o", ms=5, lw=1.4, capsize=3,
                    label=f"Primes, window at $10^{{{e}}}$")
    ax.axhline(-0.5, color=plots.INK2, lw=1.2, ls="--", label="Hardy–Littlewood prediction: −1/2")
    ax.axhline(0, color=plots.AXIS, lw=1, zorder=0)
    ax.set_xscale("log")
    ax.set_xlabel("Lag k (bins, geometric centre)")
    ax.set_ylabel("k · Cov(gₙ, gₙ₊ₖ) / ln p")
    ax.set_ylim(-0.8, 0.1)
    ax.set_title("Gap covariance falls off as 1/k: k·Cov/L is flat at about −1/2 out to lag 1,000")
    ax.legend(loc="lower right", fontsize=9)
    fig.savefig(os.path.join(OUT, "6_hl_covariance_tail.png"), dpi=200, bbox_inches="tight")
    plt.close(fig)


def chart_rho1():
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.4), constrained_layout=True)
    Ls = np.linspace(9, 45, 300)
    pred = np.array([1 / (2 * D(L)) for L in Ls])
    obsL = [r["L"] for r in d["rows"]]
    obs = [-r["acf"][1] for r in d["rows"]]
    err = [2 / math.sqrt(r["n"]) for r in d["rows"]]
    a.plot(Ls, pred, color=plots.INK2, lw=1.4, ls="--", label="Prediction 1 / (2(L − ln L + B))")
    a.plot(Ls, 1 / (2 * Ls), color=plots.MUTED, lw=1, ls=":", label="Leading order 1/(2L)")
    a.errorbar(obsL, obs, yerr=err, color=plots.S1, marker="o", ms=5, lw=0, elinewidth=1.2, capsize=3,
               label="Primes (±2 SE)")
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlabel("L = ln p")
    a.set_ylabel("−ρ₁ (lag-1 autocorrelation)")
    a.set_title("Lag-1 autocorrelation vs. scale")
    a.legend(loc="upper right", fontsize=9)
    c = (Ls - 1) / np.array([D(L) for L in Ls])
    b.plot(Ls, c, color=plots.S1, lw=1.6, label="Predicted local exponent (L−1)/(L − ln L + B)")
    b.axhline(1, color=plots.AXIS, lw=1, zorder=0)
    b.axhspan(1.23, 1.33, color=plots.BAND, alpha=0.7, lw=0, label="reddoma742's fitted c = 1.28 ± 0.05")
    b.axvspan(math.log(1e4), math.log(1e9), color=plots.S2, alpha=0.08, lw=0,
              label="…over their data range, 10⁴–10⁹ (predicted average: 1.32)")
    b.set_xlabel("L = ln p")
    b.set_ylabel("d ln|ρ₁| / d ln L")
    b.set_title("The 'power law' exponent drifts toward 1")
    b.legend(loc="upper right", fontsize=9)
    b.set_ylim(0.95, 1.6)
    fig.savefig(os.path.join(OUT, "7_hl_rho1_scaling.png"), dpi=200, bbox_inches="tight")
    plt.close(fig)


def mean_exponent(lo, hi):
    """Average local exponent over [lo, hi] in L, i.e. the slope of ln|rho1| vs ln L."""
    return (math.log(1 / (2 * D(lo))) - math.log(1 / (2 * D(hi)))) / (math.log(hi) - math.log(lo))


if __name__ == "__main__":
    table()
    print(f"\nPredicted mean exponent over L in [ln 1e4, ln 1e9]: {mean_exponent(math.log(1e4), math.log(1e9)):.3f}")
    print(f"Predicted mean exponent over L in [ln 1e9, ln 1e13]: {mean_exponent(math.log(1e9), math.log(1e13)):.3f}")
    chart_tail()
    chart_rho1()
