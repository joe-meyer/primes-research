"""I26: independent-d diagonal model (I25) times 5.4 / ln^2 z, evaluated on field 7 (in-sample reference) and field 148 (out of sample); X = 1e9, ring 0.
Usage: python ct_i26_amp.py [amp=5.4]"""
import json, math, os, sys
import numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ct_hecke_summary.py")).read().split('print("dir field')[0])
AMP = float(sys.argv[1]) if len(sys.argv) > 1 else 5.4; X = 1e9; lnX = math.log(X); ring = 0; lnXr = lnX - (ring + 0.5) * math.log(2); C0, ALPHA = 0.5, 0.5
POLY = {"7": [1, 1, -2, -1], "148": [1, -6, 8, -2]}; DIRS = {"7": {100: "out/ctraw_z/z100", 1000: "out/ctraw", 5000: "out/ctraw_z/z5000", 15000: "out/ctraw_z/z15000", 28000: "out/ctraw_z/z28000"},
                                                          "148": {100: "out/ctraw_z148/z100", 1000: "out/ctraw", 5000: "out/ctraw_z148/z5000"}}
LAMDIR = {"7": "out/lam7", "148": "out/lam148"}
def primes_to(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]
def ideal_norms(field, disc, z):
    f = POLY[field]; out = []
    for p in primes_to(z):
        p = int(p)
        if p == 2: continue
        xs = np.arange(p, dtype=np.int64); r = int(np.sum((((f[0] * xs + f[1]) * xs + f[2]) * xs + f[3]) % p == 0))
        if disc % p:
            if r == 3: out += [p, p, p]
            elif r == 1:
                out += [p] + ([p * p] if p * p <= z else [])
            elif p ** 3 <= z: out.append(p ** 3)
        else:
            out += [p] * max(r, 1)
    return out
def model_dist(field, disc, z, h=0.02):
    n = int(lnX / h) + 2; v = np.zeros(n); v[0] = 1.0; Pz = 1.0
    for q in ideal_norms(field, disc, z):
        k = int(round(math.log(q) / h)); Pz *= 1 - 1.0 / q
        if k < n:
            sh = np.zeros(n); sh[k:] = v[:n - k] / q; v = v + sh
    return v, Pz, h
for field in ("7", "148"):
    lam = np.fromfile(os.path.join(ROOT, LAMDIR[field], f"hist_CT{field}_1e9_lam.bin"), dtype="<u4").reshape(4, 2, 1024, 1024)
    rho = lam[ring, 0].astype(np.float64).sum() / (X / 2)
    meta0 = json.load(open(os.path.join(ROOT, LAMDIR[field], f"hist_CT{field}_1e9.json"))); M = meta0["m"]; D = float(meta0["disc"]); pj = lattice(field, meta0)
    l1 = np.array(pj["l1"], float); l2 = np.array(pj["l2"], float)
    freq = np.fft.fftfreq(M, 1.0 / M); m1, m2 = np.meshgrid(freq, freq, indexing="ij"); mm = np.hypot(m1, m2)
    kap = np.linalg.solve(np.array([l1, l2, [1.0, 1, 1]]), np.stack([m1.ravel(), m2.ravel(), np.zeros(M * M)]))
    lnC = (math.log(D) + (digamma(0.25 + 1j * np.pi * kap).real - math.log(math.pi)).sum(axis=0)).reshape(M, M)
    edges = np.unique(np.round(np.geomspace(8, M / 2, 16)).astype(int)); sel = [(mm >= a) & (mm < b) for a, b in zip(edges[:-1], edges[1:])]
    lnCb = np.array([lnC[s].mean() for s in sel]); pred = lnCb / lnXr
    print(f"field {field} ({'in-sample reference' if field == '7' else 'OUT OF SAMPLE'}), amp {AMP}: z | u | b_meas | b_model | bins within factor 2 (of 15) | model/meas at pred 0.30, 0.55, 0.85")
    for z, dd in DIRS[field].items():
        stem = os.path.join(ROOT, dd, f"hist_CT{field}_1e9"); meta = json.load(open(stem + ".json")); sets = 1 + len(meta["z"])
        raw = np.fromfile(stem + ".bin", dtype="<u4").reshape(meta["rings"] + 1, sets, M, M); R = raw[ring, sets - 1].astype(float)
        SR = np.abs(np.fft.fft2(R)) ** 2 / R.sum(); meas = np.array([SR[s].mean() for s in sel])
        v, Pz, h = model_dist(field, int(D), z); ts = np.arange(len(v)) * h; y = X * np.exp(-ts); Nall = rho * y / 2; ok = Nall >= 1
        mod = np.array([(v[ok] * np.minimum(1.0, C0 * np.sqrt(math.exp(lc) / Nall[ok]))).sum() / Pz for lc in lnCb]) * AMP / math.log(z) ** 2
        u = lnXr / math.log(z); bm = np.polyfit(np.log(pred), np.log(meas), 1)[0]; bq = np.polyfit(np.log(pred), np.log(mod), 1)[0]
        within = int(np.sum((mod / meas > 0.5) & (mod / meas < 2))); pick = [int(np.argmin(abs(pred - p))) for p in (0.30, 0.55, 0.85)]
        print(f"  z={z:5d} u={u:.2f} | b_meas {bm:.2f} | b_model {bq:.2f} | {within}/15 | " + "  ".join(f"{mod[i] / meas[i]:.2f}" for i in pick))
