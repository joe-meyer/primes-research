"""Degree-generic conductor-law scorer for the totally real unit-log torus (rank r = n-1, any n).
Law (no free parameters): S_primes(m) = ln C(m)/ln X_r, ln C = ln D + sum_{i=1..n}[Re psi(1/4 + i*pi*kappa_i) - ln pi],
kappa in R^n, sum kappa = 0, kappa . l_j = m_j (j = 1..r), l_j = 2 log|embedding of the j-th unit|.
Model 'plain' scores the law as it stands.  Model 'ngp' (added 2026-12-06) accounts for the fact that the histogram has
M cells per axis (nearest-grid-point assignment): S_cell(m) = sum_{k in {-K..K}^r} prod_j sinc^2(m_j/M + k_j) * pred(m + M k)
+ (1 - sum of those weights) * 1, i.e. the structure factor is sampled through the cell window and aliased.
Reads a tgpu/qtgpu histogram stem and the params JSON (keys l1..l_r).
Usage: [MODEL=plain|ngp] python ct_hecke_torus.py STEM PARAMS.json [lo hi nbins]   (|m| window, default 8 .. M/2, 13 log bins)
       python ct_hecke_torus.py --model-only PARAMS.json M X D [lo hi nbins]   (artefact prediction: no histogram needed)"""
import itertools, json, math, os, sys
import numpy as np
def digamma(z):
    z = np.asarray(z, dtype=complex); acc = np.zeros_like(z)
    for _ in range(8):
        acc -= 1.0 / z; z = z + 1
    z2 = 1.0 / (z * z)
    return acc + np.log(z) - 0.5 / z - z2 * (1/12 - z2 * (1/120 - z2 * (1/252 - z2 / 240)))
def load_l(params):
    pj = json.load(open(params)); r = sum(1 for k in pj if k.startswith("l") and k[1:].isdigit())
    return np.array([pj[f"l{j}"] for j in range(1, r + 1)]), r
def pred_maps(lv, r, M, D, X, K=1):
    """Return (mm, P_plain[ring], P_ngp[ring]) for rings 0-2 on the M^r frequency grid."""
    n = r + 1; freq = np.fft.fftfreq(M, 1.0 / M); ms = np.meshgrid(*([freq] * r), indexing="ij")
    Ainv = np.linalg.inv(np.vstack([lv, np.ones(n)]))
    def lnC_at(shift):
        q = np.stack([(m + M * s_).ravel() for m, s_ in zip(ms, shift)] + [np.zeros(M ** r)])
        kap = Ainv @ q
        if os.environ.get("CONDUCTOR", "law") == "ring":   # I18 ring-factor conductor (derived 2026-12-06)
            it = 2j * np.pi * kap
            with np.errstate(all="ignore"):
                T = sum((2.0 ** (it - 2 * k) / ((it - 2 * k) * (1 - it + 2 * k))).real for k in range(60))
                v = (2 * digamma(0.5 + it / 2).real - digamma(1 + it / 2).real - math.log(math.pi) + 2 * T).sum(axis=0)
            return np.nan_to_num(v, nan=0.0, posinf=0.0, neginf=0.0).reshape((M,) * r)   # only the m = 0 mode is singular, outside every window
        return (digamma(0.25 + 1j * np.pi * kap).real - math.log(math.pi)).sum(axis=0).reshape((M,) * r)
    g0 = lnC_at((0,) * r); acc = np.zeros((M,) * r); wsum = np.zeros((M,) * r)
    for shift in itertools.product(range(-K, K + 1), repeat=r):
        w2 = np.ones((M,) * r)
        for m, s_ in zip(ms, shift): w2 = w2 * np.sinc(m / M + s_) ** 2
        acc += w2 * (math.log(D) + (g0 if not any(shift) else lnC_at(shift))); wsum += w2
    mm = np.sqrt(sum(m ** 2 for m in ms)); plain, ngp = [], []
    for ring in range(3):
        lnXr = math.log(X) - (ring + 0.5) * math.log(2)
        pl = (math.log(D) + g0) / lnXr; plain.append(pl)
        rem = os.environ.get("REM", "one")   # value given to the leftover weight 1 - sum(w2): 'one' (default), 'local' (plain pred at m), 'alias' (weighted mean of the included aliases)
        fill = 1.0 if rem == "one" else (pl if rem == "local" else (acc / lnXr) / np.maximum(wsum, 1e-12))
        ngp.append(acc / lnXr + (1 - wsum) * fill)
    return mm, plain, ngp
def bins(lo, hi, nb): return np.unique(np.round(np.geomspace(lo, hi, nb + 1)).astype(int))
def score(stem, params, lo=8, hi=None, nb=13, quiet=False, model="plain", K=1):
    meta = json.load(open(stem + ".json")); M = meta["m"]; rings = meta["rings"]; sets = 1 + len(meta.get("z", [])); D = float(meta["disc"]); X = float(meta["X"])
    lv, r = load_l(params)
    raw = np.memmap(stem + ".bin", dtype="<u4", mode="r").reshape((rings + 1, sets) + (M,) * r)
    mm, plain, ngp = pred_maps(lv, r, M, D, X, K); P_all = ngp if model == "ngp" else plain
    edges = bins(lo, hi or M / 2, nb); out = []
    for ring in range(3):
        lnXr = math.log(X) - (ring + 0.5) * math.log(2)
        H = np.asarray(raw[ring, 0], dtype=np.float64); S = np.abs(np.fft.fftn(H)) ** 2 / H.sum()
        xs, ys, rows = [], [], []
        for a, b in zip(edges[:-1], edges[1:]):
            sel = (mm >= a) & (mm < b)
            if not sel.any(): continue
            xs.append(P_all[ring][sel].mean()); ys.append(S[sel].mean()); rows.append((a, b, int(sel.sum()), xs[-1], ys[-1], (ys[-1] - xs[-1]) * lnXr))
        xs, ys = np.array(xs), np.array(ys); sl, ic = np.polyfit(xs, ys, 1)
        res = dict(ring=ring, slope=sl, icpt=ic, rms=float(np.sqrt(np.mean((ys - xs) ** 2))), ratio=float(np.mean(ys / xs)), delta=float(np.mean((ys - xs) * lnXr)), dlo=rows[0][5], dhi=rows[-1][5], rows=rows)
        out.append(res)
        if not quiet:
            print(f" ring {ring}: slope {sl:.3f} icpt {ic:+.3f} rms {res['rms']:.3f} mean S/pred {res['ratio']:.3f} delta {res['delta']:+.2f} (low bin {res['dlo']:+.2f}, top bin {res['dhi']:+.2f})")
            if ring == 0:
                for a, b, c, x, y, d in rows: print(f"     [{a:3d},{b:3d}) n={c:6d} pred {x:6.3f} S_p {y:6.3f} delta {d:+.2f}")
    return meta, out
if __name__ == "__main__":
    a = sys.argv
    if a[1] == "--model-only":
        lv, r = load_l(a[2]); M = int(a[3]); X = float(a[4]); D = float(a[5])
        lo = int(a[6]) if len(a) > 6 else 8; hi = int(a[7]) if len(a) > 7 else M // 2; nb = int(a[8]) if len(a) > 8 else 8
        mm, plain, ngp = pred_maps(lv, r, M, D, X); edges = bins(lo, hi, nb)
        for ring in range(3):
            lnXr = math.log(X) - (ring + 0.5) * math.log(2); sel = [(mm >= p) & (mm < q) for p, q in zip(edges[:-1], edges[1:])]
            pl = np.array([plain[ring][s].mean() for s in sel]); ng = np.array([ngp[ring][s].mean() for s in sel])
            sl = np.polyfit(pl, ng, 1)[0]
            print(f" ring {ring}: pred plain {pl.min():.3f}..{pl.max():.3f}  ngp {ng.min():.3f}..{ng.max():.3f}  artefact delta <(ngp-plain) lnXr> {np.mean((ng - pl) * lnXr):+.2f} (low bin {(ng[0]-pl[0])*lnXr:+.2f}, top bin {(ng[-1]-pl[-1])*lnXr:+.2f})  slope ngp vs plain {sl:.2f}")
    else:
        lo = int(a[3]) if len(a) > 3 else 8; hi = int(a[4]) if len(a) > 4 else None; nb = int(a[5]) if len(a) > 5 else 13
        meta, _ = score(a[1], a[2], lo, hi, nb, model=os.environ.get("MODEL", "plain"), K=int(os.environ.get("K", "1")))
        print(f"{meta['kind']} D={meta['disc']} X={meta['X']:.0e} M={meta['m']} model={os.environ.get('MODEL', 'plain')}")
