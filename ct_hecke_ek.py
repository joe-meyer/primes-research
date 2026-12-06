"""I17: a_K = 2 Re L'/L(1, chi) for the primitive cubic character chi of conductor f (cyclic cubic fields, D = f^2), correlated with the per-field offset delta (ct_hecke_delta.py)."""
import math, os, re, subprocess, sys
import numpy as np
ROOT = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(ROOT, "ct_hecke_chen.py")).read().split("def zeta(s)")[0]
exec(src.split('exec(open(os.path.join(ROOT, "ct_hecke_summary.py"))')[0].replace('"""I16', '"""x') if False else "")
BERN = [1 / 6, -1 / 30, 1 / 42, -1 / 30, 5 / 66, -691 / 2730, 7 / 6, -3617 / 510]
def hurwitz(s, a, N=40):
    s = complex(s); tot = sum((n + a) ** (-s) for n in range(N)); x = N + a
    tot += x ** (1 - s) / (s - 1) + 0.5 * x ** (-s); term = s * x ** (-s - 1)
    for j, b in enumerate(BERN, start=1):
        tot += b / math.factorial(2 * j) * term; term = term * (s + 2 * j - 1) * (s + 2 * j) / (x * x)
    return tot
def primroot(p):
    for g in range(2, p):
        if all(pow(g, (p - 1) // q, p) != 1 for q in range(2, p) if (p - 1) % q == 0 and all(q % r for r in range(2, q))): return g
def chi_table(f):
    w = np.exp(2j * np.pi / 3); ch = {}
    if f == 9:
        g = 2; x = 1
        for k in range(6): ch[x] = w ** (k % 3); x = x * g % 9
    else:
        g = primroot(f); x = 1
        for k in range(f - 1): ch[x] = w ** (k % 3); x = x * g % f
    return ch
def L(s, f, ch): return f ** (-s) * sum(c * hurwitz(s, a / f) for a, c in ch.items())
def logder(f, ch, s0=1.0, h=1e-3): return (np.log(L(s0 + h, f, ch) / L(s0 - h, f, ch))) / (2 * h)
res = {}
for f in (7, 9, 13, 19, 37, 79, 97):
    ch = chi_table(f); ld = logder(f, ch); res[f] = 2 * ld.real
    print(f"f={f}: L(1,chi)={L(1.0 + 1e-6, f, ch):.5f}  L'/L(1,chi)={ld:.5f}  a_K = {res[f]:+.4f}")
out = subprocess.run([sys.executable, os.path.join(ROOT, "ct_hecke_delta.py")], capture_output=True, text=True, cwd=ROOT).stdout
print(out)
m = re.search(r"field D R delta: (.*)", out); dl = {}
for tok in m.group(1).split():
    fld, v = tok.split(":"); dl[int(fld)] = float(v)
fs = [7, 9, 13, 19, 37, 79, 97]; d = np.array([dl[f] for f in fs]); a = np.array([res[f] for f in fs])
lnD = np.array([2 * math.log(f) for f in fs])
print("fields", fs); print("delta", d.round(2), "a_K", a.round(3))
print(f"corr(delta, a_K) = {np.corrcoef(d, a)[0, 1]:+.2f};  corr(delta, ln D) = {np.corrcoef(d, lnD)[0, 1]:+.2f};  sd(delta) = {d.std(ddof=1):.3f}, sd(a_K) = {a.std(ddof=1):.3f}")
A = np.vstack([np.ones(7), a]).T; c = np.linalg.lstsq(A, d, rcond=None)[0]; print(f"delta ~ {c[0]:+.2f} + {c[1]:+.2f} a_K")
