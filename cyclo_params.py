"""Parameters (JSON for gpu-angles tgpu --params) of the real cyclotomic field Q(zeta_p)^+ for a prime p (degree n = (p-1)/2, h+ = 1 for
p <= 67 so the cyclotomic units xi_a = sin(pi a/p)/sin(pi/p), a = 2..n generate the unit group mod +-1).
Basis: powers of theta = 2 cos(2 pi / p) (Z[theta] is the maximal order); embeddings theta_j = 2 cos(2 pi j / p), j = 1..n.
Usage: python cyclo_params.py 11 > out/params_cyc_11.json"""
import sys, math, json
p = int(sys.argv[1]); n = (p - 1) // 2
th = [2 * math.cos(2 * math.pi * j / p) for j in range(1, n + 1)]
W = [t ** k for t in th for k in range(n)]
out = {"label": str(p), "conductor": p, "disc": p ** (n - 1), "th": th, "W": W}
for a in range(2, n + 1):
    out[f"l{a - 1}"] = [2 * math.log(abs(math.sin(math.pi * a * j / p) / math.sin(math.pi * j / p))) for j in range(1, n + 1)]
out["split_residues"] = [1, p - 1]
out["ram_roots"] = 1
print(json.dumps(out))
