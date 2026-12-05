"""omega(n) statistics vs the independent-prime (CRT) model: lag covariances and short-interval variances across scales."""
import glob, json, math, os
import numpy as np
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "om")
files = sorted(glob.glob(os.path.join(D, "om_*_2e9.json")), key=lambda f: json.load(open(f))["A"])
HMAX = 65536
# model covariance c(h) = sum_{p | h} 1/p - sum_p 1/p^2   (p = q term: P(p|n, p|n+h) = 1/p if p | h else 0; minus 1/p^2)
c = np.zeros(HMAX + 1)
sieve = np.ones(HMAX + 1, bool); sieve[:2] = False
for p in range(2, HMAX + 1):
    if sieve[p]:
        sieve[2 * p::p] = False
        c[p::p] += 1 / p
P2 = sum(1 / p**2 for p in range(2, 5_000_000) if all(p % q for q in range(2, int(p**0.5) + 1))) if False else 0.45224742004106549850
c -= P2
c[0] = 0.0
cum = np.cumsum(c)  # sum_{h<=H} c(h)
cumh = np.cumsum(c * np.arange(HMAX + 1))
print("scale A   mean(omega)  var(omega)   lnln A+0.2615   var - lnln A")
res = {}
for f in files:
    d = json.load(open(f)); A = d["A"]; n = d["N"]; o = d["omega"]
    mu = o["sum"] / n; var = o["sum2"] / n - mu**2
    lag = np.array(o["lag"]) / n
    cov = lag - mu**2  # cov[0] = var
    res[A] = (mu, var, cov)
    ll = math.log(math.log(A))
    print(f"{A:9.0e}   {mu:8.4f}   {var:8.4f}   {ll + 0.2615:8.4f}      {var - ll:7.4f}")
print("\nCov(omega(n), omega(n+h)) - model sum_{p|h}1/p - sum_p 1/p^2, h = 1..12 and averaged over h=1..64 (observed in units of 1e-3):")
print("    A      " + "".join(f"h={h:<7d}" for h in range(1, 13)) + "  mean(1..64)")
for A, (mu, var, cov) in res.items():
    r = [(cov[h] - c[h]) * 1e3 for h in range(1, 65)]
    print(f"{A:9.0e}  " + "".join(f"{x:8.2f} " for x in r[:12]) + f"  {np.mean(r):8.3f}")
print("\nShort-interval variance of S_H = sum omega over H consecutive integers: observed / model, model = H var + 2 sum_{h<H}(H-h) c(h)")
Hs = [2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096, 8192, 16384, 32768, 65536]
print("    A      " + "".join(f"H={h:<6d}" for h in Hs))
for f in files:
    d = json.load(open(f)); A = d["A"]; o = d["omega"]; mu, var, cov = res[A]
    guess = d["guess"]; hs = d["hs"]
    row = []
    for H in Hs:
        k = hs.index(H); nW = o["win_n"][k]
        m1 = o["win_sum"][k] / nW; v_obs = o["win_sum2"][k] / nW - m1**2
        v_model = H * var + 2 * ((H * cum[H - 1]) - cumh[H - 1])
        row.append(v_obs / v_model)
    print(f"{A:9.0e}  " + "".join(f"{x:8.4f}" for x in row))
