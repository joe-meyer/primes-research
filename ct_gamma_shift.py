"""I18 first check: G(m) = sum_i [Re psi(1/2 + i t_i/2) - Re psi(1/4 + i t_i/2)], t_i = 2 pi kappa_i, averaged over the log bins of a window.
Usage: python ct_gamma_shift.py PARAMS.json M lo hi nbins"""
import json, math, sys, os
import numpy as np
ROOT = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, ROOT)
from ct_hecke_torus import digamma, load_l, bins
lv, r = load_l(sys.argv[1]); M = int(sys.argv[2]); lo, hi, nb = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]); n = r + 1
freq = np.fft.fftfreq(M, 1.0 / M); ms = np.meshgrid(*([freq] * r), indexing="ij"); mm = np.sqrt(sum(m ** 2 for m in ms))
kap = np.linalg.solve(np.vstack([lv, np.ones(n)]), np.stack([m.ravel() for m in ms] + [np.zeros(M ** r)]))
G = (digamma(0.5 + 1j * np.pi * kap).real - digamma(0.25 + 1j * np.pi * kap).real).sum(axis=0).reshape((M,) * r)
edges = bins(lo, hi, nb); vals = [G[(mm >= a) & (mm < b)].mean() for a, b in zip(edges[:-1], edges[1:])]
print(f"rank {r}: G per bin {' '.join('%.2f' % v for v in vals)} | mean over bins {np.mean(vals):+.2f}")
