"""I31: choose ~60 totally real cubic fields with squarefree discriminant (Z[theta] maximal), write out/i31/params_<D>.json, validate each with
cubictorus --check at X = 1e6 (prime-norm points must equal the sum of distinct roots mod p; this also drops class number > 1 and any field whose unit search missed a generator).
Usage: python gen_i31_fields.py [N=60]   Output: out/i31/fields.json (sorted by D, with 'set': 'discovery' for odd positions and 'holdout' for even)."""
import json, math, os, subprocess, sys
import numpy as np
from multiprocessing import Pool
ROOT = os.path.dirname(os.path.abspath(__file__)); N = int(sys.argv[1]) if len(sys.argv) > 1 else 60
def squarefree(n):
    d = 2
    while d * d <= n:
        if n % (d * d) == 0: return False
        d += 1
    return True
def candidates():
    seen = {}
    for a in range(-6, 7):
        for b in range(-24, 25):
            for c in range(-24, 25):
                disc = 18*a*b*c - 4*a**3*c + a**2*b**2 - 4*b**3 - 27*c**2
                if disc < 100 or disc > 6000 or not squarefree(disc): continue
                r = np.roots([1, a, b, c])
                if np.any(np.abs(r.imag) > 1e-9): continue
                seen.setdefault(disc, (a, b, c))
    return sorted(seen.items())
def work(item):
    D, (a, b, c) = item
    pf = os.path.join(ROOT, "out", "i31", f"params_{D}.json")
    try:
        out = subprocess.run([sys.executable, os.path.join(ROOT, "cubic_params_general.py"), str(a), str(b), str(c)], capture_output=True, text=True, timeout=600)
        if out.returncode != 0: return (D, None, "params failed")
        open(pf, "w").write(out.stdout)
        chk = subprocess.run([os.path.join(ROOT, "gpu-angles", "target", "release", "cubictorus.exe"), "--params", pf, "--x", "1e6", "--m-log2", "6", "--rings", "2", "--z", "100", "--check", "--threads", "1", "--out", os.path.join(ROOT, "out", "i31", "chk")], capture_output=True, text=True, timeout=300)
        ok = "EXACT MATCH" in chk.stderr
        return (D, (a, b, c) if ok else None, "ok" if ok else "check failed")
    except Exception as e:
        return (D, None, str(e)[:60])
if __name__ == "__main__":
    cands = candidates(); print(len(cands), "candidate discriminants", flush=True)
    step = max(1, len(cands) // (N + N // 2)); pick = cands[::step][: N + N // 2]
    with Pool(4) as pool: res = pool.map(work, pick)
    good = [(D, abc) for D, abc, msg in res if abc]
    print(sum(1 for r in res if r[1]), "passed,", sum(1 for r in res if not r[1]), "dropped:", [(r[0], r[2]) for r in res if not r[1]][:20])
    good = good[:N]
    fields = [{"D": D, "poly": [1] + list(abc), "set": "discovery" if i % 2 == 0 else "holdout"} for i, (D, abc) in enumerate(good)]
    json.dump(fields, open(os.path.join(ROOT, "out", "i31", "fields.json"), "w"), indent=1)
    print(len(fields), "fields written; D range", fields[0]["D"], "-", fields[-1]["D"])
