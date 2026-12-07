"""I27: confirmation of the I26 formula (c = 0.5, alpha = 0.5, amplitude 5.4/ln^2 z, no refit) on unseen fields and rings at X = 1e9.
Usage: python ct_i27_confirm.py"""
import json, math, os, sys
import numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ct_hecke_summary.py")).read().split('print("dir field')[0])
AMP, C0, X = 5.4, 0.5, 1e9; lnX = math.log(X)
RHOP = float(os.environ.get("RHOP", "0")); CASES = os.environ.get("CASES", "i27")   # amplitude 5.4 (0.268 / rho)^RHOP / ln^2 z
POLY7 = [1, 1, -2, -1]
def primes_to(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]
def ideal_norms(f, disc, z):
    out = []
    for p in primes_to(z):
        p = int(p)
        if p == 2: continue
        xs = np.arange(p, dtype=np.int64); r = int(np.sum((((f[0] * xs + f[1]) * xs + f[2]) * xs + f[3]) % p == 0))
        if disc % p:
            if r == 3: out += [p, p, p]
            elif r == 1: out += [p] + ([p * p] if p * p <= z else [])
            elif p ** 3 <= z: out.append(p ** 3)
        else: out += [p] * max(r, 1)
    return out
def model_dist(f, disc, z, h=0.02):
    n = int(lnX / h) + 2; v = np.zeros(n); v[0] = 1.0; Pz = 1.0
    for q in ideal_norms(f, disc, z):
        k = int(round(math.log(q) / h)); Pz *= 1 - 1.0 / q
        if k < n:
            sh = np.zeros(n); sh[k:] = v[:n - k] / q; v = v + sh
    return v, Pz, h
# (field, z, directory of the raw histogram, ring list, lam file for rho)
cases = []
for z, dd in {100: "out/ctraw_z/z100", 1000: "out/ctraw", 5000: "out/ctraw_z/z5000", 15000: "out/ctraw_z/z15000", 28000: "out/ctraw_z/z28000"}.items(): cases.append(("7", z, dd, (1,), "out/lam7"))
for z, dd in {100: "out/ctraw_z148/z100", 1000: "out/ctraw", 5000: "out/ctraw_z148/z5000"}.items(): cases.append(("148", z, dd, (1,), "out/lam148"))
for f in ("321", "404"):
    for z in (100, 1000, 5000): cases.append((f, z, f"out/i27/f{f}_z{z}", (0, 1), f"out/i27/f{f}_z1000"))
cases.append(("473", 1000, "out/ctraw", (0, 1), "out/i27/f473_rho"))
if CASES == "i28":
    cases = [(f, z, f"out/i28/f{f}_z{z}", (0, 1), f"out/i28/f{f}_z1000") for f in ("316", "785", "568") for z in (100, 1000, 5000)]
if CASES == "i27ref": cases = [c for c in cases if c[0] in ("321", "404", "473")]
tot, ok12, bad8, bok, ratios, rows = 0, 0, 0, 0, [], []
cache = {}
for field, z, dd, rs, lamdir in cases:
    stem = os.path.join(ROOT, dd, f"hist_CT{field}_1e9")
    if not os.path.exists(stem + ".json"): print("missing", stem); continue
    meta = json.load(open(stem + ".json")); M = meta["m"]; D = float(meta["disc"]); sets = 1 + len(meta["z"])
    pj = lattice(field, meta); l1 = np.array(pj["l1"], float); l2 = np.array(pj["l2"], float)
    f = POLY7 if field == "7" else json.load(open(os.path.join(ROOT, "out", f"params_gen_{field}.json")))["poly"]
    if field not in cache:
        lam = np.fromfile(os.path.join(ROOT, lamdir, f"hist_CT{field}_1e9_lam.bin"), dtype="<u4").reshape(-1, 2, M, M)
        rho = lam[0, 0].astype(np.float64).sum() / (X / 2)
        freq = np.fft.fftfreq(M, 1.0 / M); m1, m2 = np.meshgrid(freq, freq, indexing="ij"); mm = np.hypot(m1, m2)
        kap = np.linalg.solve(np.array([l1, l2, [1.0, 1, 1]]), np.stack([m1.ravel(), m2.ravel(), np.zeros(M * M)]))
        lnC = (math.log(D) + (digamma(0.25 + 1j * np.pi * kap).real - math.log(math.pi)).sum(axis=0)).reshape(M, M)
        edges = np.unique(np.round(np.geomspace(8, M / 2, 16)).astype(int)); sel = [(mm >= a) & (mm < b) for a, b in zip(edges[:-1], edges[1:])]
        cache[field] = (rho, np.array([lnC[s].mean() for s in sel]), sel)
    rho, lnCb, sel = cache[field]
    raw = np.fromfile(stem + ".bin", dtype="<u4").reshape(meta["rings"] + 1, sets, M, M)
    v, Pz, h = model_dist(f, int(D), z); ts = np.arange(len(v)) * h
    for ring in rs:
        lnXr = lnX - (ring + 0.5) * math.log(2); pred = lnCb / lnXr; xr = X / 2 ** ring
        R = raw[ring, sets - 1].astype(float); SR = np.abs(np.fft.fft2(R)) ** 2 / R.sum(); meas = np.array([SR[s].mean() for s in sel])
        y = xr * np.exp(-ts); Nall = rho * y / 2; ok = Nall >= 1
        mod = np.array([(v[ok] * np.minimum(1.0, C0 * np.sqrt(math.exp(lc) / Nall[ok]))).sum() / Pz for lc in lnCb]) * AMP * (0.268 / rho) ** RHOP / math.log(z) ** 2
        bm = np.polyfit(np.log(pred), np.log(meas), 1)[0]; bq = np.polyfit(np.log(pred), np.log(mod), 1)[0]
        within = int(np.sum((mod / meas > 0.5) & (mod / meas < 2))); tot += 1; ok12 += within >= 12; bad8 += within < 8; bok += abs(bm - bq) <= 0.7
        ratios += list(mod / meas); u = lnXr / math.log(z)
        print(f"field {field:>3} z={z:5d} ring {ring} u={u:.2f} | b_meas {bm:.2f} b_model {bq:.2f} | {within:2d}/15 within x2 | median model/meas {np.median(mod / meas):.2f}")
ratios = np.array(ratios)
print(f"\ncases {tot}: >=12/15 bins in {ok12} ({100 * ok12 / tot:.0f}%), <8/15 in {bad8}, b within 0.7 in {bok} ({100 * bok / tot:.0f}%); median model/meas over all bins {np.median(ratios):.2f} (10-90%: {np.percentile(ratios, 10):.2f}-{np.percentile(ratios, 90):.2f})")
