"""I16: Chen et al. (arXiv 1901.07386) Conjecture 1.2 for Q(i), Phi = 1_(0,1], f = 1_[-1/2,1/2]:  R(lambda) = Var(psi_{K,X}) / (<psi> ln X) = 2 lambda - K_Phi/(C_Phi ln X)  for lambda < 1/2,
K_Phi = C_zeta - C_L - A' + 2 pi^2 Phit(1/2)^2 + C_Phi (ln(pi^2/4) + 2), C_Phi = 4 pi^2, Phit(s) = 1/s.  Constants (9.25)-(9.27) evaluated here by my own Hurwitz-zeta code (no mpmath).
Then measure R(lambda) from our Q(i) angle histogram (X = 1e10, ring weights ln N) and compare with RW (2 lambda), Chen, and the conductor-law model.  Usage: python ct_hecke_chen.py [T] """
import json, math, os, sys
import numpy as np
ROOT = os.path.dirname(os.path.abspath(__file__))
exec(open(os.path.join(ROOT, "ct_hecke_summary.py")).read().split('print("dir field')[0])   # digamma
BERN = [1 / 6, -1 / 30, 1 / 42, -1 / 30, 5 / 66, -691 / 2730, 7 / 6, -3617 / 510]
def hurwitz(s, a, N=30):
    s = np.asarray(s, dtype=complex)
    n = np.arange(N)[:, None]
    tot = ((n + a) ** (-s[None, :])).sum(axis=0)
    x = N + a
    tot = tot + x ** (1 - s) / (s - 1) + 0.5 * x ** (-s)
    term = s * x ** (-s - 1)
    fact = 2.0
    for j, b in enumerate(BERN, start=1):
        tot = tot + b / math.factorial(2 * j) * term * x ** 0
        term = term * (s + 2 * j - 1) * (s + 2 * j) / (x * x) if j < len(BERN) else term
    return tot
def zeta(s): return hurwitz(s, 1.0)
def Lchi4(s): return 4.0 ** (-np.asarray(s, dtype=complex)) * (hurwitz(s, 0.25) - hurwitz(s, 0.75))
def logder(F, s, h=1e-5): return np.log(F(s + h) / F(s - h)) / (2 * h)
# sanity: zeta(2) = pi^2/6, zeta(0.5+14.134725j) ~ 0, L(1) = pi/4
print("checks:", abs(zeta([2.0])[0] - math.pi ** 2 / 6), abs(zeta([0.5 + 14.134725141734693j])[0]), abs(Lchi4([1.0 + 0j])[0] - math.pi / 4))
T = float(sys.argv[1]) if len(sys.argv) > 1 else 150.0; dt = 0.01; eps = 0.1
t = np.arange(-T, T + dt / 2, dt); beta = eps + 1j * t
PP = 1.0 / (0.25 - beta ** 2)                       # Phit(1/2+b) Phit(1/2-b)
Cz = 2j * math.pi * np.trapezoid(PP * (logder(zeta, 1 - 2 * beta) + logder(zeta, 1 + 2 * beta)) * 1j, t)
CL = 2j * math.pi * np.trapezoid(PP * (logder(Lchi4, 1 + 2 * beta) + logder(Lchi4, 1 - 2 * beta)) * 1j, t)
ps = [p for p in range(3, 20000, 4) if all(p % q for q in range(2, int(p ** 0.5) + 1))]
S = np.zeros_like(beta)
for p in ps:
    lp = math.log(p)
    S += ((p ** (2 + 8 * beta) + p ** 2 - 2 * p ** (4 * beta)) * lp) / (p ** (2 + 8 * beta) + p ** 2 - p ** (4 * beta) - p ** (4 + 4 * beta))
Ap = -4j * math.pi * np.trapezoid(PP * S * 1j, t)
CPhi = 4 * math.pi ** 2
K = Cz - CL - Ap + 2 * math.pi ** 2 * 4 + CPhi * (math.log(math.pi ** 2 / 4) + 2)
print(f"T={T}: C_zeta {Cz:.4f}  C_L {CL:.4f}  A' {Ap:.4f}  K_Phi {K:.4f}  K_Phi/C_Phi {K / CPhi:.4f}")
Kc = (K / CPhi).real
# ---- data
meta = json.load(open(os.path.join(ROOT, "out/iq10/hist_D4_1e10.json"))); B = meta["bins"]; rings = meta["rings"]; sets = 1 + len(meta["z"]); X = float(meta["X"])
raw = np.memmap(os.path.join(ROOT, "out/iq10/hist_D4_1e10.bin"), dtype="<u4", mode="r").reshape(rings + 1, sets, B)
Hw = np.zeros(B)
for r in range(rings + 1):
    w = math.log(X) - (r + 0.5) * math.log(2) if r < rings else math.log(X) - rings * math.log(2) - 1.0
    Hw += w * np.asarray(raw[r, 0], dtype=np.float64)
W = np.fft.rfft(Hw); P = np.abs(W[1:]) ** 2; k = np.arange(1, len(W)); W0 = W[0].real
print(f"sum of weights {W0:.4e} (X = {X:.1e}); ratio {W0 / X:.4f}")
lnX = math.log(X)
lnC = 2 * np.log(2 * 1.0) * 0 + math.log(4) + 2 * digamma(0.5 + 4 * k / 2.0).real - 2 * math.log(2 * math.pi)
print("lambda     K       R_meas   RW(2lam)  Chen     model(d=0)  model(d=+0.1) | delta-equivalents: meas, Chen (vs model d=0)")
for lam in (0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45):
    Kf = X ** lam
    Fh2 = (np.sin(np.pi * k / Kf) / (np.pi * k / Kf)) ** 2 / Kf ** 2
    var = 2 * (Fh2 * P).sum()                       # +-k, Var = sum_{k != 0} |F^(k)|^2 |W_k|^2
    meanpsi = W0 / Kf
    R = var / (meanpsi * lnX)
    mod = lambda d: 2 * (Fh2 * X * np.minimum(lnX, lnC + d)).sum() / (meanpsi * lnX)
    sl = (mod(0.1) - mod(0.0)) / 0.1; chen = 2 * lam - Kc / lnX
    print(f"{lam:5.2f} {Kf:9.1f}  {R:8.4f}  {2 * lam:7.3f}  {chen:7.4f}  {mod(0.0):8.4f}  {mod(0.1):8.4f} | {(R - mod(0.0)) / sl:+6.2f} {(chen - mod(0.0)) / sl:+6.2f}")
