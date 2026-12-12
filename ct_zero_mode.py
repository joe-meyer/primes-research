"""Step 0 of the I31 sweep plan: zero-mode (sum) of the Liouville weight on odd-norm points, all fields with a *_lam.bin at X = 1e9.
Per ring: N points, sum lambda, z = sum/sqrt(N) (naive +-1 null), and sum/sqrt(X_ring) to test a Polya-type sqrt(x) main term."""
import json, math, os, glob
import numpy as np
fields = {"7": "out/lam7", "148": "out/lam148", "316": "out/i28/f316_z1000", "321": "out/i27/f321_z1000", "404": "out/i27/f404_z1000", "473": "out/i27/f473_rho", "568": "out/i28/f568_z1000", "785": "out/i28/f785_z1000"}
X = 1e9
print("field  ring        N    sum_lam     z(naive)  sum/sqrt(X_hi)  ratio ring/ring-1 of sum   ratio expected if sqrt-main-term")
for f, d in fields.items():
    stem = os.path.join(d, f"hist_CT{f}_1e9"); meta = json.load(open(stem + ".json")); M = meta["m"]; R = meta["rings"]
    raw = np.fromfile(stem + "_lam.bin", dtype="<u4").reshape(R + 1, 2, M, M)
    N = raw[:, 0].astype(np.float64).sum(axis=(1, 2)); S = raw[:, 1].view(np.int32).astype(np.float64).sum(axis=(1, 2))
    prev = None
    for r in range(min(3, R + 1)):
        xhi = X / 2 ** r
        rat = f"{S[r] / prev:6.2f}" if prev else "   -  "
        print(f"{f:>5} {r:>4} {int(N[r]):>10} {int(S[r]):>9} {S[r] / math.sqrt(N[r]):>9.2f} {S[r] / math.sqrt(xhi):>12.3f}   {rat}   {'0.71' if prev else ''}")
        prev = S[r]
