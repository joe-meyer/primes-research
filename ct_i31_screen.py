"""I31 screen: applies the registered flag rule (research/ideas.md, I31) to out/i31/f<D>_x7 (X = 1e7) and _x8 (X = 1e8).
D_set = mean over the lowest (highest) four |m| bins of S_set - S_thin, S_thin = (1-d) + d S_all, d = N_set/N_all.
Usage: python ct_i31_screen.py [OUT=out/i31_screen.log]"""
import json, math, os, sys
import numpy as np
ROOT = os.path.dirname(os.path.abspath(__file__))
fields = json.load(open(os.path.join(ROOT, "out", "i31", "fields.json")))
HC = [0.6, 0.3, 0.15, 0.05, 0.01]
KNOWN = {"all", "prime", "rough100", "rough1000", "smooth_u1.5", "smooth_u2", "smooth_u3", "lam+1", "lam-1", "omega1"}   # registered known departures / reference
data = {}   # (D, xtag, ring, set) -> (Dlow, Dhigh, d);  control: (D, xtag, ring, 'hc', j) -> (Dlow, Dhigh, d)
cov = {}
for f in fields:
    D = f["D"]; cov[D] = {"lnD": math.log(D), "R": json.load(open(os.path.join(ROOT, "out", "i31", f"params_{D}.json")))["regulator"], "set": f["set"]}
    for xtag, X in (("x7", 1e7), ("x8", 1e8)):
        stem = os.path.join(ROOT, "out", "i31", f"f{D}_{xtag}", f"hist_CT{D}_{'1e7' if xtag == 'x7' else '1e8'}")
        if not os.path.exists(stem + "_sw.bin"): continue
        sj = json.load(open(stem + "_sw.json")); names = sj["sets"]; M = sj["m"]; R = sj["rings"]
        sw = np.fromfile(stem + "_sw.bin", dtype="<u4").reshape(R, len(names), M, M)
        hc = np.fromfile(stem + "_hc.bin", dtype="<u4").reshape(R, len(HC), M, M)
        freq = np.fft.fftfreq(M, 1.0 / M); m1, m2 = np.meshgrid(freq, freq, indexing="ij"); mm = np.hypot(m1, m2)
        edges = np.unique(np.round(np.geomspace(8, M / 2, 16)).astype(int)); sel = [(mm >= a) & (mm < b) for a, b in zip(edges[:-1], edges[1:])]
        for ring in (0, 1):
            allh = sw[ring, 0].astype(np.float64); Na = allh.sum(); Sa = np.abs(np.fft.fft2(allh)) ** 2 / Na
            cov[D]["rho_" + xtag] = Na / (X / 2 ** (ring + 1)) if ring == 0 else cov[D].get("rho_" + xtag)
            def stat(H):
                Ns = H.sum()
                if Ns < 50: return None
                dl = Ns / Na; Ss = np.abs(np.fft.fft2(H)) ** 2 / Ns; St = (1 - dl) + dl * Sa
                diff = np.array([Ss[s].mean() - St[s].mean() for s in sel]); return float(diff[:4].mean()), float(diff[-4:].mean()), dl
            for j, nm in enumerate(names):
                if nm == "all": continue
                r = stat(sw[ring, j].astype(np.float64))
                if r: data[(D, xtag, ring, nm)] = r
            for j in range(len(HC)):
                r = stat(hc[ring, j].astype(np.float64))
                if r: data[(D, xtag, ring, "hc%.2f" % HC[j])] = r
sets = sorted({k[3] for k in data if not k[3].startswith("hc")}, key=lambda s: (s not in KNOWN, s))
Dd = [f["D"] for f in fields if f["set"] == "discovery"]; Dh = [f["D"] for f in fields if f["set"] == "holdout"]
def vals(Ds, x, ring, nm, k=0): return np.array([data[(D, x, ring, nm)][k] for D in Ds if (D, x, ring, nm) in data])
def summ(v):
    if len(v) == 0: return "n=0"
    med = np.median(v); frac = np.mean(np.sign(v) == np.sign(med)); return f"med {med:+.3f} same-sign {frac:.0%} (n={len(v)})"
out = []
P = lambda s="": (out.append(s), print(s))
P(f"I31 screen: {len(Dd)} discovery and {len(Dh)} hold-out fields; D_set (low 4 bins | high 4 bins), median over discovery fields")
for x in ("x7", "x8"):
    for ring in (0, 1):
        P(f"--- {x} ring {ring}")
        for nm in sets:
            v = vals(Dd, x, ring, nm, 0); w = vals(Dd, x, ring, nm, 1)
            if len(v): P(f"  {nm:12s} d~{np.median(vals(Dd, x, ring, nm, 2)):.4f}  low: {summ(v)} | high: {summ(w)}")
P("\n=== controls: hash-thinning (should give |D| < 0.07)")
badc = {}
for x in ("x7", "x8"):
    for ring in (0, 1):
        for j in HC:
            v = np.concatenate([vals(Dd + Dh, x, ring, "hc%.2f" % j, 0)]); P(f"  {x} ring {ring} d={j}: median {np.median(v):+.3f}, 90th pct |D| {np.percentile(np.abs(v), 90):.3f}")
P("\n=== registered bets")
b1 = []
for ring in (0, 1):
    for om in ("omega2", "omega3"):
        v = vals(Dd, "x8", ring, om, 0); ok = len(v) and np.mean(v <= -0.10) >= 0.8; b1.append(bool(ok)); P(f"B1 {om} x8 ring {ring}: D <= -0.10 in {np.mean(v <= -0.10):.0%} of discovery fields, median {np.median(v):+.3f} -> {'PASS' if ok else 'FAIL'}")
P(f"B1 overall: {'PASS' if all(b1) else 'FAIL'}")
res = [n for n in sets if n.startswith("mod")]; b2fail = []
for nm in res:
    allv = np.concatenate([vals(Dd + Dh, x, r, nm, 0) for x in ("x7", "x8") for r in (0, 1)])
    frac_null = np.mean(np.abs(allv) < 0.05); frac_big = np.mean(np.abs(allv) >= 0.10)
    if frac_null < 0.9: b2fail.append(nm)
    P(f"B2 {nm}: |D| < 0.05 in {frac_null:.0%} of combos (need 90%), |D| >= 0.10 in {frac_big:.0%} -> {'ok' if frac_null >= 0.9 else 'VIOLATED'}")
P(f"B2 overall: {'PASS' if not b2fail else 'FAIL: ' + ','.join(b2fail)}")
for ring in (0, 1):
    for x in ("x7", "x8"):
        v = vals(Dd, x, ring, "squarefree", 0); P(f"B3 squarefree {x} ring {ring}: {summ(v)} -> {'PASS' if len(v) and np.median(v) <= -0.05 else 'FAIL'}")
P("\n=== flags (discovery median |D| >= 0.10, same sign in >= 80%, not a bet / known set), with hold-out replication")
flags = []
for x in ("x7", "x8"):
    for ring in (0, 1):
        for nm in sets:
            if nm in KNOWN or nm in ("omega2", "omega3", "squarefree"): continue
            for k, grp in ((0, "low"), (1, "high")):
                v = vals(Dd, x, ring, nm, k)
                if len(v) < 5: continue
                med = np.median(v); frac = np.mean(np.sign(v) == np.sign(med))
                if abs(med) >= 0.10 and frac >= 0.8:
                    w = vals(Dh, x, ring, nm, k); wm = np.median(w) if len(w) else float("nan"); wf = np.mean(np.sign(w) == np.sign(med)) if len(w) else 0
                    rep = len(w) and wf >= 0.8 and 0.5 <= wm / med <= 2.0
                    flags.append((x, ring, nm, grp, med, frac, wm, wf, bool(rep)))
                    P(f"FLAG {x} ring {ring} {nm} {grp}: discovery median {med:+.3f} ({frac:.0%}); hold-out median {wm:+.3f} ({wf:.0%}) -> {'REPLICATED' if rep else 'not replicated'}")
if not flags: P("no flags")
for (x, ring, nm, grp, med, frac, wm, wf, rep) in flags:
    if not rep: continue
    k = 0 if grp == "low" else 1
    Ds = [D for D in Dd + Dh if (D, x, ring, nm) in data]; y = np.array([data[(D, x, ring, nm)][k] for D in Ds])
    def sp(a, b):
        ra = np.argsort(np.argsort(a)); rb = np.argsort(np.argsort(b)); return float(np.corrcoef(ra, rb)[0, 1])
    P(f"  covariates for {x} ring {ring} {nm} {grp}: " + ", ".join(f"{c}: {sp(y, np.array([cov[D].get(c if c != 'rho' else 'rho_' + x, 0) for D in Ds])):+.2f}" for c in ("lnD", "R", "rho")))
open(os.path.join(ROOT, "out", "i31_screen.log"), "w").write("\n".join(out) + "\n")
