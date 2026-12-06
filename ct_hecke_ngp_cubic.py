"""I21 registered re-score: the 16 cubic fields of C17 (ct10: 7 9 13 19 37 79 97, ctg: 148 316 321 404 469 473 564 785, ctgx: 621) at X = 1e10,
plain vs nearest-grid-point model, same binning as ct_hecke_delta.py (29 log bins on |m| in [8, M/2), rings 0-2).
Registered criteria: (i) mean ngp delta in [0.05, 0.30] and every field in [-0.1, 0.5]; (ii) ngp rms < plain rms in >= 14 of 16 fields;
(iii) |corr(delta_ngp, ln R)| >= 0.15.  Extra fields (not part of the registered 16): 733 568 756 (ctgx)."""
import json, math, os, sys
import numpy as np
ROOT = os.path.dirname(os.path.abspath(__file__))
exec(open(os.path.join(ROOT, "ct_hecke_summary.py")).read().split('print("dir field')[0])
sys.path.insert(0, ROOT)
from ct_hecke_torus import pred_maps, bins
REG = (("ct10", "7 9 13 19 37 79 97"), ("ctg", "148 316 321 404 469 473 564 785"), ("ctgx", "621"))
EXTRA = (("ctgx", "733 568 756"),)
def run(groups):
    rows = []
    for sub, fl in groups:
        for field in fl.split():
            stem = os.path.join(ROOT, "out", sub, f"hist_CT{field}_1e10"); meta = json.load(open(stem + ".json")); M = meta["m"]; rings = meta["rings"]; sets = 1 + len(meta["z"])
            pj = lattice(field, meta); lv = np.array([pj["l1"], pj["l2"]]); D = float(meta["disc"]); R = abs(lv[0][0] * lv[1][1] - lv[0][1] * lv[1][0]) / 4
            raw = np.memmap(stem + ".bin", dtype="<u4", mode="r").reshape(rings + 1, sets, M, M)
            mm, plain, ngp = pred_maps(lv, 2, M, D, 1e10); edges = bins(8, M / 2, 29); res = {}
            for name, P in (("plain", plain), ("ngp", ngp)):
                ds, rms = [], []
                for ring in (0, 1, 2):
                    lnXr = math.log(1e10) - (ring + 0.5) * math.log(2)
                    H = np.asarray(raw[ring, 0], float); S = np.abs(np.fft.fft2(H)) ** 2 / H.sum()
                    sel = [(mm >= a) & (mm < b) for a, b in zip(edges[:-1], edges[1:])]
                    ys = np.array([S[s].mean() for s in sel]); xs = np.array([P[ring][s].mean() for s in sel])
                    ds.append(float(np.mean((ys - xs) * lnXr))); rms.append(float(np.sqrt(np.mean((ys - xs) ** 2))))
                res[name] = (float(np.mean(ds)), float(np.mean(rms)))
            rows.append((field, D, R, res)); print(f"{field:>4} D={D:7.0f} R={R:5.2f}  plain delta {res['plain'][0]:+.2f} rms {res['plain'][1]:.3f} | ngp delta {res['ngp'][0]:+.2f} rms {res['ngp'][1]:.3f}", flush=True)
    return rows
def summ(rows, tag):
    dp = np.array([r[3]["plain"][0] for r in rows]); dn = np.array([r[3]["ngp"][0] for r in rows]); lnR = np.log([r[2] for r in rows])
    better = sum(r[3]["ngp"][1] < r[3]["plain"][1] for r in rows)
    print(f"[{tag}] n={len(rows)} plain delta mean {dp.mean():+.3f} sd {dp.std(ddof=1):.3f} | ngp delta mean {dn.mean():+.3f} sd {dn.std(ddof=1):.3f} min {dn.min():+.2f} max {dn.max():+.2f} | ngp rms < plain rms in {better}/{len(rows)} | corr(ngp delta, ln R) {np.corrcoef(lnR, dn)[0,1]:+.2f} (plain {np.corrcoef(lnR, dp)[0,1]:+.2f})")
if __name__ == "__main__":
    rows = run(REG); summ(rows, "registered 16")
    if "--extra" in sys.argv: summ(rows + run(EXTRA), "16 + 733 568 756")
