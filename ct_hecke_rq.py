"""I14: conductor law and offset on the circle (rank 1, real quadratic fields).  Usage: python ct_hecke_rq.py out/rq10 d1 d2 ...   (hist_RQ<d>_1e10.bin/json)
S(m) = |FFT|^2/N of the angle histogram (bins uniform in phi = pi u / ln eps); kappa = m / (2 ln eps); ln C = ln D + 2 [Re psi(1/4 + i pi kappa) - ln pi]; pred = ln C / ln X_r."""
import json, math, os, sys
import numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ct_hecke_summary.py")).read().split('print("dir field')[0])
sub = sys.argv[1]; allrows = []
for d in sys.argv[2:]:
    stem = os.path.join(ROOT, sub, f"hist_RQ{d}_1e10"); meta = json.load(open(stem + ".json")); B = meta["bins"]; rings = meta["rings"]; sets = 1 + len(meta["z"]); D = float(meta["disc"]); eps = meta["eps"]; X = float(meta["X"])
    raw = np.memmap(stem + ".bin", dtype="<u4", mode="r").reshape(rings + 1, sets, B)
    m = np.arange(1, B // 2); kap = m / (2 * math.log(eps))
    lnC = math.log(D) + 2 * (digamma(0.25 + 1j * np.pi * kap).real - math.log(math.pi))
    edges = np.unique(np.round(np.geomspace(4, B // 2 - 1, 40)).astype(int)); out = []
    for ring in range(3):
        lnXr = math.log(X) - (ring + 0.5) * math.log(2)
        H = np.asarray(raw[ring, 0], dtype=np.float64); S = (np.abs(np.fft.rfft(H)) ** 2 / H.sum())[1:B // 2]
        xs, ys, dd = [], [], []
        for lo, hi in zip(edges[:-1], edges[1:]):
            b = (m >= lo) & (m < hi)
            if b.sum() == 0: continue
            xs.append((lnC[b] / lnXr).mean()); ys.append(S[b].mean()); dd.append(S[b].mean() * lnXr - lnC[b].mean())
        xs, ys, dd = map(np.array, (xs, ys, dd))
        sel = (xs > 0.1) & (xs < 1.0)
        sl, ic = np.polyfit(xs[sel], ys[sel], 1); rms = float(np.sqrt(np.mean((ys[sel] - xs[sel]) ** 2)))
        lowp = xs < 0.75
        xs2 = (lnC[(m >= 4)] / lnXr)
        out.append((sl, ic, rms, float(dd[lowp & (xs > 0.1)].mean()), float(np.sqrt(np.mean((ys[sel] - (lnC[:1] * 0 + xs[sel] - math.log(D) / lnXr)) ** 2)))))
        if ring == 0 and len(sys.argv) == 3:
            for x, y, e in zip(xs, ys, dd): print(f"   pred {x:6.3f}  S {y:6.3f}  delta {e:+.2f}")
    o = np.array(out); allrows.append((d, o))
    print(f"d={d} D={D:.0f} eps={eps:.3f}: slope {o[:,0].round(3)}  icpt {o[:,1].round(3)}  rms {o[:,2].round(3)}  delta(pred<0.75) {o[:,3].round(2)}  noLnD rms {o[:,4].round(2)}")
if len(allrows) > 1:
    dl = np.array([r[1][:, 3].mean() for r in allrows]); print(f"delta rank-1 mean {dl.mean():+.2f} sd {dl.std(ddof=1):.2f} over {len(dl)} fields")
