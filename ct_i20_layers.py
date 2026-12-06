"""I20 registered test: effective exponent b(u) of S_R = sum_k w_k c_k pred^k / sum_k w_k with c_k = 1/k!, w_k = share of the z-rough elements of the ring with k prime factors
(w_k proportional to g_k(1)/k!, g_k = k-fold convolution of 1/t on t > 1/u, i.e. iterated simplex integrals).  Checks sum_k g_k(1)/k! = u omega(u) (Buchstab), then b_eff at pred = 0.15, 0.3, 0.6.
Usage: python ct_i20_layers.py"""
import math, numpy as np
h = 2e-4; n = int(1 / h) + 1; t = np.arange(n) * h
def layers(u, kmax=14):
    a = 1.0 / u; g1 = np.where(t >= a - 1e-12, 1.0 / np.maximum(t, 1e-12), 0.0); g1[t < a - 1e-12] = 0
    gs = [None, g1]; cur = g1
    for k in range(2, kmax + 1):
        cur = np.convolve(cur, g1)[:n] * h; gs.append(cur)
    return [gs[k][-1] for k in range(1, kmax + 1)]   # g_k at sigma = 1
def omega(u, step=1e-3):                              # Buchstab: (u w)' = w(u-1), w = 1/u on [1,2]
    xs = np.arange(1, u + step / 2, step); uw = np.zeros(len(xs)); idx = lambda x: int(round((x - 1) / step))
    for i, x in enumerate(xs):
        if x <= 2: uw[i] = 1.0
        else: uw[i] = uw[i - 1] + step * uw[idx(x - 1)] / (x - 1)
    return uw[-1] / u
rows = []
print("u   | sum g_k/k! vs u*omega | w_k (k=1..6) | b_eff at pred 0.15 / 0.3 / 0.6 | measured b (C18 ring 0, or C20 line)")
meas = {4.42: 4.34, 2.95: 2.42, 2.39: 1.56, 2.11: 1.12, 1.99: 0.96}
for u in (4.42, 2.95, 2.39, 2.11, 1.99):
    g = layers(u); wk = np.array([g[k - 1] / math.factorial(k) for k in range(1, 15)]); tot = wk.sum(); w = wk / tot
    out = []
    for pred in (0.15, 0.3, 0.6):
        terms = np.array([w[k - 1] * pred ** k / math.factorial(k) for k in range(1, 15)])
        out.append(sum(k * terms[k - 1] for k in range(1, 15)) / terms.sum())
    print(f"{u:4.2f} | {tot:.3f} vs {u * omega(u):.3f} | {' '.join('%.2f' % x for x in w[:6])} | {' '.join('%.2f' % x for x in out)} | {meas[u]:.2f}  (line {1 + 1.37 * (u - 2):.2f})")
