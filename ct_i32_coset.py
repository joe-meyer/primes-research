"""I32: sublattice-coset model of the congruence sets, on the I31 data.  R = S_set/S_all (lowest four |m| bins); model ln R = ln A + ln(1-d) + b ln q.
Fit on discovery fields at X = 1e8, score on hold-out (X = 1e8 and 1e7)."""
import json, math, os
import numpy as np
ROOT = os.path.dirname(os.path.abspath(__file__))
fields = json.load(open(os.path.join(ROOT, "out", "i31", "fields.json")))
CL = [(3, 1), (3, 2), (4, 1), (4, 3), (5, 1), (5, 2), (5, 3), (5, 4), (8, 1), (8, 3), (8, 5), (8, 7)]
rows = []   # (D, set, xtag, ring, q, a, d, R)
cov = {}
for f in fields:
    D = f["D"]; cov[D] = {"lnD": math.log(D), "R": json.load(open(os.path.join(ROOT, "out", "i31", f"params_{D}.json")))["regulator"]}
    for xtag, X, E in (("x7", 1e7, "1e7"), ("x8", 1e8, "1e8")):
        stem = os.path.join(ROOT, "out", "i31", f"f{D}_{xtag}", f"hist_CT{D}_{E}"); sj = json.load(open(stem + "_sw.json")); names = sj["sets"]; M = sj["m"]; Rn = sj["rings"]
        sw = np.fromfile(stem + "_sw.bin", dtype="<u4").reshape(Rn, len(names), M, M).astype(np.float64)
        freq = np.fft.fftfreq(M, 1.0 / M); m1, m2 = np.meshgrid(freq, freq, indexing="ij"); mm = np.hypot(m1, m2)
        edges = np.unique(np.round(np.geomspace(8, M / 2, 16)).astype(int)); sel = [(mm >= a) & (mm < b) for a, b in zip(edges[:-1], edges[1:])]
        for ring in (0, 1):
            Na = sw[ring, 0].sum(); Sa = np.abs(np.fft.fft2(sw[ring, 0])) ** 2 / Na
            if ring == 0: cov[D]["rho_" + xtag] = Na / (X / 2)
            sa = np.mean([Sa[s].mean() for s in sel[:4]])
            for q, a in CL:
                H = sw[ring, names.index(f"mod{q}_{a}")]; Ns = H.sum(); Ss = np.abs(np.fft.fft2(H)) ** 2 / Ns
                rows.append((D, f["set"], xtag, ring, q, a, Ns / Na, np.mean([Ss[s].mean() for s in sel[:4]]) / sa))
rows = np.array([(r[0], 0 if r[1] == "discovery" else 1, 0 if r[2] == "x7" else 1, r[3], r[4], r[5], r[6], r[7]) for r in rows])
Dcol, hold, xs, ring, q, a, d, R = rows.T
def fit(mask):
    y = np.log(R[mask]) - np.log(1 - d[mask]); X = np.stack([np.ones(mask.sum()), np.log(q[mask])], axis=1)
    coef, *_ = np.linalg.lstsq(X, y, rcond=None); return coef[0], coef[1]
def score(mask, lnA, b):
    pred = np.exp(lnA) * (1 - d[mask]) * q[mask] ** b; ratio = pred / R[mask]; return float(np.mean((ratio >= 0.67) & (ratio <= 1.5))), float(np.median(ratio))
m_disc8 = (hold == 0) & (xs == 1); lnA, b = fit(m_disc8)
print(f"fit on 18 discovery fields at X=1e8: A = {math.exp(lnA):.4f}, b = {b:.3f}   (coset-independence prediction: A = 1, b = 3 alpha about 1.4)")
for nm, mk in (("P1 hold-out X=1e8", (hold == 1) & (xs == 1)), ("P2 discovery X=1e7", (hold == 0) & (xs == 0)), ("P2 hold-out X=1e7", (hold == 1) & (xs == 0)), ("in-sample discovery X=1e8", m_disc8)):
    fr, med = score(mk, lnA, b); print(f"{nm}: {fr:.0%} of {mk.sum()} cases within [0.67, 1.5]; median fitted/measured {med:.2f}")
for x, lab in ((0, "1e7"), (1, "1e8")):
    la, bb = fit((xs == x)); print(f"refit all fields at X={lab}: A = {math.exp(la):.4f}, b = {bb:.3f}")
print(f"P3: b = {b:.3f} in [1.2, 1.6]? {'yes' if 1.2 <= b <= 1.6 else 'no'}")
print("per-q median R (X=1e8 all fields):", {int(qq): round(float(np.median(R[(q == qq) & (xs == 1)])), 2) for qq in (3, 4, 5, 8)})
# P4: per-field ln A residual vs covariates
res = []
for D in sorted(set(Dcol)):
    mk = (Dcol == D) & (xs == 1); y = np.log(R[mk]) - np.log(1 - d[mk]) - b * np.log(q[mk]); res.append((D, float(np.mean(y))))
def sp(u, v):
    ru = np.argsort(np.argsort(u)); rv = np.argsort(np.argsort(v)); return float(np.corrcoef(ru, rv)[0, 1])
Ds = [r[0] for r in res]; y = np.array([r[1] for r in res])
print("P4 Spearman of per-field ln A with:", {c: round(sp(y, np.array([cov[D][c] for D in Ds])), 2) for c in ("lnD", "R", "rho_x8")})
print("per-field ln A: min %.2f max %.2f sd %.2f" % (y.min(), y.max(), y.std()))
