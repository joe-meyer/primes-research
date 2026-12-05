"""Charts and a numeric summary from experiments.py output."""

import json
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out_quick" if "--quick" in sys.argv else "out")

# Reference palette (light mode)
SURFACE, INK, INK2, MUTED = "#fcfcfb", "#0b0b0b", "#52514e", "#898781"
GRID, AXIS = "#e1e0d9", "#c3c2b7"
S1, S2, S3, S4 = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
BAND = "#e1e0d9"
DIVERGING = LinearSegmentedColormap.from_list(
    "bgr", ["#184f95", "#6da7ec", "#f0efec", "#ec8a89", "#b3302f"]
)
MAXG_REPEAT = 60
MONO = LinearSegmentedColormap.from_list("mono", [SURFACE, "#0d366b"])

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "font.family": ["Segoe UI", "DejaVu Sans"], "font.size": 10,
    "text.color": INK, "axes.labelcolor": INK2, "axes.edgecolor": AXIS,
    "xtick.color": MUTED, "ytick.color": MUTED, "axes.titlecolor": INK,
    "axes.titlesize": 11, "axes.titleweight": "semibold", "axes.titlelocation": "left",
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "legend.labelcolor": INK2, "lines.linewidth": 1.6,
})


def load():
    rs = []
    for f in sorted(os.listdir(OUT)):
        if f.startswith("results_") and f.endswith(".json"):
            with open(os.path.join(OUT, f)) as fh:
                rs.append(json.load(fh))
    rs.sort(key=lambda r: r["X"])
    return rs


def tag(X):
    return rf"$10^{{{int(round(math.log10(X)))}}}$"


def zkeys(r):
    ks = sorted((k for k in r["counts"] if k.startswith("granville_z")), key=lambda k: int(k[11:]))
    return ks  # ascending z


def save(fig, name):
    fig.savefig(os.path.join(OUT, name), dpi=200, bbox_inches="tight")
    plt.close(fig)


def fig_gap_hist(r):
    zs = zkeys(r)
    gmax = 120
    g = np.arange(2, gmax + 1, 2)
    share = {k: np.array(r["gap_hist"][k], float) / r["counts"][k] for k in ["primes"] + zs}
    fig, (a, b) = plt.subplots(2, 1, figsize=(8, 6.4), sharex=True,
                               gridspec_kw={"height_ratios": [3, 2], "hspace": 0.12})
    a.plot(g, share[zs[-1]][g], color=S2, lw=1.2, label=f"Granville model, z={int(zs[-1][11:]):,}", zorder=2)
    a.plot(g, share[zs[0]][g], color=S3, lw=1.2, ls="--", label=f"Granville model, z={int(zs[0][11:]):,}", zorder=2)
    a.plot(g, share["primes"][g], color=S1, lw=0, marker="o", ms=5, mec=SURFACE, mew=1,
           label="Primes", zorder=3)
    a.set_yscale("log")
    a.set_ylabel("Share of consecutive gaps")
    a.set_title(f"Gap sizes near {tag(r['X'])}: the multiples-of-6 spikes are sieve structure")
    a.legend(loc="upper right")
    for k, c in [(zs[-1], S2), (zs[0], S3)]:
        ratio = share["primes"][g] / share[k][g]
        b.plot(g, ratio, color=c, marker="o", ms=3, label=f"Primes ÷ model, z={int(k[11:]):,}")
    b.axhline(1, color=AXIS, lw=1, zorder=0)
    for m in range(6, gmax + 1, 6):
        a.axvline(m, color=GRID, lw=0.6, zorder=0)
    b.set_ylabel("Ratio to model")
    b.set_xlabel("Gap size g = p(n+1) − p(n)")
    b.legend(loc="upper left")
    save(fig, "1_gap_histogram.png")


def fig_hl(rs):
    fig, ax = plt.subplots(figsize=(8, 4))
    for r, c in zip(rs, [S1, S2, S3]):
        d = [x["d"] for x in r["hl_pairs"]]
        ratio = [x["ratio"] for x in r["hl_pairs"]]
        ax.plot(d, ratio, color=c, marker="o", ms=2.5, lw=1.2, label=f"Window at {tag(r['X'])}")
    ax.axhline(1, color=AXIS, lw=1, zorder=0)
    ax.set_xlabel("Distance d")
    ax.set_ylabel("Observed ÷ Hardy–Littlewood")
    ax.set_title("Prime pairs (p, p+d): Hardy–Littlewood predicts each count to within ±0.15%")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=3)
    save(fig, "2_hardy_littlewood_pairs.png")


def lag_ratio(lag, mincount=200):
    joint = np.array(lag["joint"])
    exp = np.array(lag["expected"])
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = joint / exp
    ratio[exp < mincount] = np.nan
    return ratio


def fig_lag(r):
    zs = zkeys(r)
    rp = lag_ratio(r["lag"]["primes"])
    rz = lag_ratio(r["lag"][zs[-1]])
    even = np.arange(2, rp.shape[0], 2)
    rp_e, rz_e = rp[np.ix_(even, even)], rz[np.ix_(even, even)]
    # Significance of primes vs model, per cell: compare joint counts after scaling
    # the model to the primes' total, using Poisson variance of both.
    jp = np.array(r["lag"]["primes"]["joint"])[np.ix_(even, even)]
    jz = np.array(r["lag"][zs[-1]]["joint"])[np.ix_(even, even)]
    s = r["counts"]["primes"] / r["counts"][zs[-1]]
    with np.errstate(divide="ignore", invalid="ignore"):
        zscore = (jp - s * jz) / np.sqrt(jp + s * s * jz)
    zscore[(jp + jz) < 400] = np.nan
    panels = [
        (np.log2(rp_e), "Primes vs. independence", 1.5, "log₂(observed ÷ expected)"),
        (np.log2(rz_e), f"Granville z={int(zs[-1][11:]):,} vs. independence", 1.5, "log₂(observed ÷ expected)"),
        (zscore, "Primes vs. Granville: significance per cell", 6, "z-score (primes − model)"),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.8), constrained_layout=True)
    for i, (ax, (m, title, lim, cblabel)) in enumerate(zip(axes, panels)):
        cmap = DIVERGING.copy()
        cmap.set_bad("#ffffff")
        im = ax.imshow(m, origin="lower", cmap=cmap, norm=TwoSlopeNorm(0, -lim, lim),
                       extent=[1, even[-1] + 1, 1, even[-1] + 1])
        ax.set_title(title, fontsize=10)
        ax.set_xlabel("Next gap g(n+1)")
        if i == 0:
            ax.set_ylabel("Gap g(n)")
        ax.grid(False)
        cb = fig.colorbar(im, ax=ax, shrink=0.85)
        cb.set_label(cblabel, color=INK2)
        cb.outline.set_visible(False)
    fig.suptitle(f"Consecutive gap pairs near {tag(r['X'])}", x=0.01, ha="left",
                 fontsize=12, fontweight="semibold", color=INK)
    save(fig, "3_lag_dependence.png")


def fig_acf(rs):
    fig, axes = plt.subplots(1, len(rs), figsize=(13, 4), sharey=True, constrained_layout=True)
    lags = np.arange(1, 31)
    for ax, r in zip(axes, rs):
        zs = zkeys(r)
        n = r["acf"]["primes"]["n"]
        band = 2 / math.sqrt(n)
        ax.axhspan(-band, band, color=BAND, alpha=0.6, lw=0, label="±2/√N noise band")
        for k, c, lab in [("primes", S1, "Primes"), (zs[-1], S2, f"Granville z={int(zs[-1][11:]):,}"),
                          (zs[0], S3, f"Granville z={int(zs[0][11:]):,}"), ("cramer", S4, "Cramér")]:
            ax.plot(lags, np.array(r["acf"][k]["acf"])[lags], color=c, marker="o", ms=2.5, lw=1.2, label=lab)
        ax.axhline(0, color=AXIS, lw=1, zorder=0)
        ax.set_title(f"Window at {tag(r['X'])}", fontsize=10)
        ax.set_xlabel("Lag")
    axes[0].set_ylabel("Autocorrelation of g/ln p")
    axes[-1].legend(loc="lower right")
    fig.suptitle("Gap autocorrelation: the sieve models reproduce the negative lag-1 term",
                 x=0.01, ha="left", fontsize=12, fontweight="semibold", color=INK)
    save(fig, "4_autocorrelation.png")


def fig_recurrence(rs):
    p = os.path.join(OUT, "rp_primes.npy")
    if not os.path.exists(p):
        return
    rpp, rps = np.load(p), np.load(os.path.join(OUT, "rp_shuffled.npy"))
    fig = plt.figure(figsize=(14, 4.8), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.3])
    for i, (m, t) in enumerate([(rpp, "Primes"), (rps, "Same gaps, shuffled")]):
        ax = fig.add_subplot(gs[0, i])
        ax.imshow(m, cmap=MONO, origin="lower", interpolation="nearest")
        ax.set_title(f"{t}: 500 gaps near {tag(rs[1]['X'])}", fontsize=10)
        ax.set_xlabel("Gap index i")
        if i == 0:
            ax.set_ylabel("Gap index j")
        ax.grid(False)
    ax = fig.add_subplot(gs[0, 2])
    models = [("primes", "Primes", S1), ("shuffled", "Shuffled", MUTED)]
    zs = zkeys(rs[0])
    models += [(zs[-1], f"Granville z={int(zs[-1][11:]):,}", S2), (zs[0], f"Granville z={int(zs[0][11:]):,}", S3),
               ("cramer", "Cramér", S4)]
    rng = np.random.default_rng(0)
    for si, r in enumerate(rs):
        for mi, (k, lab, c) in enumerate(models):
            det = np.array(r["rqa"][k]["det"])
            x = si * (len(models) + 1) + mi + rng.uniform(-0.25, 0.25, len(det))
            ax.scatter(x, det, s=8, color=c, alpha=0.5, lw=0, label=lab if si == 0 else None)
            ax.plot([si * (len(models) + 1) + mi - 0.35, si * (len(models) + 1) + mi + 0.35],
                    [np.mean(det)] * 2, color=INK, lw=1.4)
    ax.set_xticks([si * (len(models) + 1) + (len(models) - 1) / 2 for si in range(len(rs))])
    ax.set_xticklabels([f"Window at {tag(r['X'])}" for r in rs])
    ax.set_ylabel("Determinism (DET)")
    ax.set_title("Recurrence determinism per 2,000-gap segment (bar = mean)", fontsize=10)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), fontsize=8, markerscale=2, ncol=5)
    ax.grid(axis="x", visible=False)
    save(fig, "5_recurrence.png")


def summary(rs):
    lines = ["# Numeric summary", ""]
    for r in rs:
        zs = zkeys(r)
        e = int(round(math.log10(r["X"])))
        lines.append(f"## Window [10^{e}, 10^{e} + {r['W']:.0e})  (ln ≈ {r['ln_mid']:.2f})")
        lines.append("")
        lines.append("| series | points | equal-gap ratio | ACF lag 1 | ACF lag 2 | ACF lag 3 | mean DET | mean RR |")
        lines.append("|---|---|---|---|---|---|---|---|")
        for k in ["primes", zs[-1], zs[0], "cramer", "shuffled"]:
            a = r["acf"][k]["acf"]
            cnt = r["counts"].get(k, r["counts"]["primes"])
            det = np.mean(r["rqa"][k]["det"]) if k in r["rqa"] else float("nan")
            rr = np.mean(r["rqa"][k]["rr"]) if k in r["rqa"] else float("nan")
            lines.append(f"| {k} | {cnt:,} | {r['equal_gaps'][k]['ratio']:.4f} | {a[1]:+.4f} | {a[2]:+.4f} | "
                         f"{a[3]:+.4f} | {det:.3f} | {rr:.4f} |")
        n = r["acf"]["primes"]["n"]
        lines.append(f"\nACF noise band ±{2/math.sqrt(n):.5f}. RQA eps = {r.get('rqa_eps')}.")
        hp = r["hl_pairs"]
        ratios = np.array([x["ratio"] for x in hp])
        lines.append(f"Hardy–Littlewood pairs d=2..{hp[-1]['d']}: ratio mean {ratios.mean():.4f}, "
                     f"min {ratios.min():.4f} (d={hp[int(ratios.argmin())]['d']}), "
                     f"max {ratios.max():.4f} (d={hp[int(ratios.argmax())]['d']})")
        h = np.array(r["gap_hist"]["primes"])
        top = np.argsort(h[:-1])[::-1][:5]
        lines.append(f"Most common gaps: {', '.join(f'{g} ({h[g]:,})' for g in top)}")
        lines.append("")
        lines.append("Repeated gaps (g, g): observed ÷ independence, and z-score of primes vs each Granville model")
        lines.append("")
        lines.append("| g | primes obs/exp | " + " | ".join(f"z vs {k}" for k in zs) + " | " +
                     " | ".join(f"{k} obs/exp" for k in zs) + " |")
        lines.append("|---" * (2 + 2 * len(zs)) + "|")
        jp = np.array(r["lag"]["primes"]["joint"])
        ep = np.array(r["lag"]["primes"]["expected"])
        for g in range(6, MAXG_REPEAT + 1, 6):
            cells = [f"{g}", f"{jp[g, g] / ep[g, g]:.4f}"]
            ratios = []
            for k in zs:
                jz = np.array(r["lag"][k]["joint"])
                ez = np.array(r["lag"][k]["expected"])
                s = r["counts"]["primes"] / r["counts"][k]
                z = (jp[g, g] - s * jz[g, g]) / math.sqrt(jp[g, g] + s * s * jz[g, g])
                cells.append(f"{z:+.1f}")
                ratios.append(f"{jz[g, g] / ez[g, g]:.4f}")
            lines.append("| " + " | ".join(cells + ratios) + " |")
        lines.append("")
    with open(os.path.join(OUT, "summary.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
    print("\n".join(lines))


if __name__ == "__main__":
    rs = load()
    mid = rs[len(rs) // 2]
    fig_gap_hist(mid)
    fig_hl(rs)
    fig_lag(mid)
    fig_acf(rs)
    fig_recurrence(rs)
    summary(rs)
