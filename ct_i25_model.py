"""I25: diagonal model of the z-rough character sum from the all-ideals law, field 7, X = 1e9, ring 0 (registered in ideas.md before this was run).
S_R = (1/P_z) sum_d (1/Nd) min(1, 0.5 sqrt(C / N_all(x/Nd)))   [d: squarefree products of odd prime ideals with norm <= z]
Usage: python ct_i25_model.py"""
import json, math, os, sys
import numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ct_hecke_summary.py")).read().split('print("dir field')[0])
X = 1e9; lnX = math.log(X); ring = 0; lnXr = lnX - (ring + 0.5) * math.log(2); C0, ALPHA = 0.5, 0.5
lam = np.fromfile(os.path.join(ROOT, "out/lam7/hist_CT7_1e9_lam.bin"), dtype="<u4").reshape(4, 2, 1024, 1024)
rho = lam[ring, 0].astype(np.float64).sum() / (X / 4)      # odd-norm ideals per unit norm, window (X/2, X]  (count = rho * X/2 ... see below)
rho = lam[ring, 0].astype(np.float64).sum() / (X / 2)
def primes_to(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]
def ideal_norms(z):
    out = []
    for p in primes_to(z):
        p = int(p)
        if p == 2: continue
        if p == 7: out.append(7)
        elif p % 7 in (1, 6): out += [p, p, p]
        elif p ** 3 <= z: out.append(p ** 3)
    return out
def model_dist(z, h=0.02):
    n = int(lnX / h) + 2; v = np.zeros(n); v[0] = 1.0; Pz = 1.0
    for q in ideal_norms(z):
        k = int(round(math.log(q) / h)); Pz *= 1 - 1.0 / q
        if k < n:
            sh = np.zeros(n); sh[k:] = v[:n - k] / q; v = v + sh
    return v, Pz, h
meta0 = json.load(open(os.path.join(ROOT, "out/ctraw/hist_CT7_1e9.json"))); M = meta0["m"]; D = float(meta0["disc"]); pj = lattice("7", meta0)
l1 = np.array(pj["l1"], float); l2 = np.array(pj["l2"], float)
freq = np.fft.fftfreq(M, 1.0 / M); m1, m2 = np.meshgrid(freq, freq, indexing="ij"); mm = np.hypot(m1, m2)
kap = np.linalg.solve(np.array([l1, l2, [1.0, 1, 1]]), np.stack([m1.ravel(), m2.ravel(), np.zeros(M * M)]))
lnC = (math.log(D) + (digamma(0.25 + 1j * np.pi * kap).real - math.log(math.pi)).sum(axis=0)).reshape(M, M)
edges = np.unique(np.round(np.geomspace(8, M / 2, 16)).astype(int)); sel = [(mm >= a) & (mm < b) for a, b in zip(edges[:-1], edges[1:])]
lnCb = np.array([lnC[s].mean() for s in sel]); pred = lnCb / lnXr
meas_dirs = {100: "out/ctraw_z/z100", 1000: "out/ctraw", 5000: "out/ctraw_z/z5000", 15000: "out/ctraw_z/z15000", 28000: "out/ctraw_z/z28000"}
paper = {100: 4.34, 1000: 2.42, 5000: 1.56, 15000: 1.12, 28000: 0.96}
print(f"rho(odd-norm ideals per unit norm) = {rho:.4f};  z | u | b_meas (C18) b_meas (here) | b_model | bins within factor 2 | S_R model / meas at pred 0.30, 0.55, 0.85")
for z, dd in meas_dirs.items():
    stem = os.path.join(ROOT, dd, "hist_CT7_1e9"); meta = json.load(open(stem + ".json")); sets = 1 + len(meta["z"])
    raw = np.fromfile(stem + ".bin", dtype="<u4").reshape(meta["rings"] + 1, sets, M, M); R = raw[ring, sets - 1].astype(float)
    SR = np.abs(np.fft.fft2(R)) ** 2 / R.sum(); meas = np.array([SR[s].mean() for s in sel])
    v, Pz, h = model_dist(z); ts = np.arange(len(v)) * h; y = X * np.exp(-ts); Nall = rho * y / 2; ok = Nall >= 1
    mod = np.array([(v[ok] * np.minimum(1.0, C0 * np.sqrt(math.exp(lc) / Nall[ok]) ** (2 * ALPHA))).sum() / Pz for lc in lnCb])
    u = lnXr / math.log(z); bm = np.polyfit(np.log(pred), np.log(meas), 1)[0]; bq = np.polyfit(np.log(pred), np.log(mod), 1)[0]
    within = int(np.sum((mod / meas > 0.5) & (mod / meas < 2)))
    pick = [int(np.argmin(abs(pred - p))) for p in (0.30, 0.55, 0.85)]
    print(f"z={z:5d} u={u:.2f} | C18 {paper[z]:.2f} here {bm:.2f} | model {bq:.2f} | {within}/15 | " + "  ".join(f"{mod[i]:.3f}/{meas[i]:.3f}" for i in pick))
