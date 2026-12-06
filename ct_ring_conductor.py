"""I18 ring-factor step: ln C_ring(m) = ln D + sum_i [2 Re psi(1/2 + i t_i/2) - Re psi(1 + i t_i/2) - ln pi] + 2 Re sum_i sum_{k>=0} 2^(i t_i - 2k) / ((i t_i - 2k)(1 - i t_i + 2k))
versus the law ln C(m) = ln D + sum_i [Re psi(1/4 + i t_i/2) - ln pi].  Prints Delta_ring = <ln C_ring - ln C> and G = <s=1 shift> over the log bins of a window.
Usage: python ct_ring_conductor.py PARAMS.json M lo hi nbins"""
import math, sys, os
import numpy as np
ROOT = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, ROOT)
from ct_hecke_torus import digamma, load_l, bins
lv, r = load_l(sys.argv[1]); M = int(sys.argv[2]); lo, hi, nb = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]); n = r + 1
freq = np.fft.fftfreq(M, 1.0 / M); ms = np.meshgrid(*([freq] * r), indexing="ij"); mm = np.sqrt(sum(m ** 2 for m in ms))
kap = np.linalg.solve(np.vstack([lv, np.ones(n)]), np.stack([m.ravel() for m in ms] + [np.zeros(M ** r)]))
t = 2 * np.pi * kap; it = 1j * t
law = (digamma(0.25 + it / 2).real).sum(axis=0)
g1 = (digamma(0.5 + it / 2).real).sum(axis=0); gam = (2 * digamma(0.5 + it / 2).real - digamma(1 + it / 2).real).sum(axis=0)
T = np.zeros(t.shape[1])
for k in range(60):
    s = it - 2 * k; T += (2.0 ** s / (s * (1 - s))).real.sum(axis=0)
tiny = np.abs(t).min(axis=0) < 1e-9
ring = gam + 2 * T; G = g1 - law
D_ring = (ring - law).reshape((M,) * r); G = G.reshape((M,) * r)
edges = bins(lo, hi, nb); sel = [(mm >= a) & (mm < b) for a, b in zip(edges[:-1], edges[1:])]
dr = [D_ring[s].mean() for s in sel]; gg = [G[s].mean() for s in sel]
print(f"rank {r}: Delta_ring per bin {' '.join('%.2f' % v for v in dr)} | mean {np.mean(dr):+.2f}   (G mean {np.mean(gg):+.2f}; any t_i ~ 0 modes: {int(tiny.sum())})")
