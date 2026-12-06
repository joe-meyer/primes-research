"""I19 acceptance (2): compare the GPU prime histogram (out/ctgpu) with set 0 of the CPU histogram.
Usage: python cmp_gpu_cpu.py <gpu_stem> <cpu_stem>   (stems without .bin/.json)"""
import json, sys
import numpy as np
g, c = sys.argv[1], sys.argv[2]
mg, mc = json.load(open(g + ".json")), json.load(open(c + ".json"))
M, R = mg["m"], mg["rings"]; assert (M, R) == (mc["m"], mc["rings"]), "grid mismatch"
sets = 1 + len(mc["z"])
G = np.fromfile(g + ".bin", dtype="<u4").reshape(R + 1, M * M)
C = np.fromfile(c + ".bin", dtype="<u4").reshape(R + 1, sets, M * M)[:, 0, :]
gs, cs = G.sum(axis=1, dtype=np.uint64), C.sum(axis=1, dtype=np.uint64)
print("per-ring counts gpu", gs.tolist()); print("per-ring counts cpu", cs.tolist())
d = np.abs(G.astype(np.int64) - C.astype(np.int64))
tot = int(cs.sum()); l1 = int(d.sum()); nz = int((d > 0).sum())
print(f"points {tot}; cells differing {nz}; L1 diff {l1} = {l1 / tot:.2e} of points; max cell diff {int(d.max())}")
ok = (gs == cs).all() and l1 / tot < 1e-5
print("PASS (2)" if ok else "FAIL (2)", "- per-ring counts equal:", bool((gs == cs).all()))
