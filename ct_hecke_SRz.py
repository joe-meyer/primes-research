"""C20/I12b: z scan of the S_R law for one field. Usage: python ct_hecke_SRz.py 148 out/ctraw_z148/z100 out/ctraw out/ctraw_z148/z5000 ...  (directories holding hist_CT<field>_1e9)
Original I12: fit S_R = a * pred^b on the raw rough-candidate histograms (pre-registered: b ~ 2, a ~ 1 for the mean-square idea; b = 1 for the prime-like law)."""
import json, math, os, sys
import numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ct_hecke_summary.py")).read().split('print("dir field')[0])
E = "1e9"; lnX = math.log(1e9)
field = sys.argv[1]
for d in sys.argv[2:]:
    stem = os.path.join(ROOT, d, f"hist_CT{field}_{E}")
    meta = json.load(open(stem + ".json")); M = meta["m"]; rings = meta["rings"]; sets = 1 + len(meta["z"])
    pj = lattice(field, meta); l1 = np.array(pj["l1"], float); l2 = np.array(pj["l2"], float); D = float(meta["disc"])
    raw = np.fromfile(stem + ".bin", dtype="<u4").reshape(rings + 1, sets, M, M)
    freq = np.fft.fftfreq(M, 1.0 / M); m1, m2 = np.meshgrid(freq, freq, indexing="ij")
    kap = np.linalg.solve(np.array([l1, l2, [1.0, 1, 1]]), np.stack([m1.ravel(), m2.ravel(), np.zeros(M * M)]))
    lnC = (math.log(D) + (digamma(0.25 + 1j * np.pi * kap).real - math.log(math.pi)).sum(axis=0)).reshape(M, M)
    mm = np.hypot(m1, m2); edges = np.unique(np.round(np.geomspace(8, M / 2, 16)).astype(int))
    for ring in (0, 1):
        pred = lnC / (lnX - (ring + 0.5) * math.log(2))
        R = raw[ring, sets - 1].astype(float); SR = np.abs(np.fft.fft2(R)) ** 2 / R.sum()
        xs, ys = [], []
        for lo, hi in zip(edges[:-1], edges[1:]):
            b = (mm >= lo) & (mm < hi); xs.append(pred[b].mean()); ys.append(SR[b].mean())
        xs, ys = np.array(xs), np.array(ys)
        b_, la = np.polyfit(np.log(xs), np.log(ys), 1); rms = float(np.sqrt(np.mean((np.log(ys) - (la + b_ * np.log(xs))) ** 2)))
        u = (lnX - (ring + 0.5) * math.log(2)) / math.log(meta["z"][-1]); print(f"field {field} ring {ring} z={meta['z'][-1]} u={u:.2f} model b={1 + 1.37 * (u - 2):.2f}: S_R = {math.exp(la):.2f} * pred^{b_:.2f}   (log-rms {rms:.3f});  linear fit S_R = c0 + c1 pred: {np.polyfit(xs, ys, 1).round(2)}")
