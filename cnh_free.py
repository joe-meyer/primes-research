"""Free-exponent fit over all fields: kappa = c0 - a ln|D| - b ln w - d ln h, and the L(1,chi) alternative.
h * w = 2 pi sqrt|D|-scaled: L(1,chi_D) = 2 pi h / (w sqrt|D|), so ln L = ln h + ln(2 pi / w) - 0.5 ln|D|."""
import json, math, os, sys
import numpy as np
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "gpu")
E = sys.argv[1] if len(sys.argv) > 1 else "1e11"
recs = json.load(open(os.path.join(OUT, f"cnh_model_{E}.json")))
W = {-4: 4, -3: 6}
D = np.array([r["D"] for r in recs], float); h = np.array([r["h"] for r in recs], float)
w = np.array([W.get(int(d), 2) for d in D], float)
lnQ = np.log(np.abs(D) * (w / 2) ** 2)
kappa = np.array([r["c"] for r in recs]) - lnQ
e = np.hypot([r["se"] for r in recs], 0.1)
lnL = np.log(2 * np.pi * h / (w * np.sqrt(np.abs(D))))
def fit(cols, names, label):
    A = np.vstack([np.ones_like(kappa)] + cols).T
    W8 = 1 / e**2
    cov = np.linalg.inv(A.T @ (W8[:, None] * A)); coef = cov @ A.T @ (W8 * kappa)
    chi = float((((kappa - A @ coef) / e) ** 2).sum())
    print(f"{label:46s} chi2 {chi:5.1f}/{len(kappa) - A.shape[1]}: " + ", ".join(f"{n} = {c:+.3f}+-{math.sqrt(cov[i + 1, i + 1]):.3f}" for i, (n, c) in enumerate(zip(names, coef[1:]))) + f", c0 = {coef[0]:.3f}")
lnD = np.log(np.abs(D)); lnw = np.log(w); lnh = np.log(h)
fit([lnD, lnw, lnh], ["ln|D|", "ln w", "ln h"], "A free: kappa = c0 + x ln|D| + y ln w + z ln h")
fit([lnD, lnw], ["ln|D|", "ln w"], "B no class-number term")
fit([lnQ, lnh], ["lnQ", "ln h"], "C kappa = c0 + x lnQ + z ln h")
fit([lnQ, lnL], ["lnQ", "ln L(1,chi)"], "D kappa = c0 + x lnQ + z ln L(1,chi)")
fit([lnD, lnw, lnL], ["ln|D|", "ln w", "ln L"], "E free with ln L(1,chi) instead of ln h")
print("expected if kappa = c0 - ln Q - 0.42 ln h : x = -1 (lnQ), z = -0.42")
