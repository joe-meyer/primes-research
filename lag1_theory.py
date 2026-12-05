"""First-order Hardy-Littlewood prediction for Cov(g_n, g_{n+1}) / L, checked numerically.

Model (units of the mean gap L; intensity 1): Poisson plus a pair correlation 1 + psi/L.
Higher correlations are linearized (sums of pair terms), as in Montgomery-Soundararajan.
The smoothed HL pair deficit is Phi(t) = int_0^t psi = -1/2 ln t (+ const).

The Palm density of consecutive gaps (a, b) to first order in 1/L is
  f(a, b) = e^-(a+b) [1 + F(a, b)/L] / Z
  F = psi(a) + psi(b) + psi(a+b)                      (three-point factor)
      - [2 Phi(a+b) + Phi(a) + Phi(b)]                (conditional intensity, emptiness)
      + Psi2(a+b),  Psi2(T) = int_0^T (T - r) psi(r) dr = int_0^T Phi   (pair cumulant)
Cov(a, b) = E0[(a-1)(b-1) F] / L  (scaled), i.e. Cov_raw / L = E0[(a-1)(b-1) F].
Terms in a alone or b alone vanish; constants and linear terms in a+b vanish (so the
short-range delta mass -1/2 ln L + C0 drops out). With T = a+b ~ Gamma(2):
  E[(a-1)(b-1) | T] = T^2/6 - T + 1,
  K = int_0^inf e^-T (T^3/6 - T^2 + T) H(T) dT,  H = psi - 2 Phi + Psi2.
"""

import math

from scipy.integrate import quad


def w(T):
    return math.exp(-T) * (T**3 / 6 - T**2 + T)


psi = lambda T: -0.5 / T
Phi = lambda T: -0.5 * math.log(T)
Psi2 = lambda T: -0.5 * (T * math.log(T) - T)

I1 = quad(lambda T: w(T) * psi(T), 0, math.inf, limit=200)[0]
I2 = quad(lambda T: w(T) * (-2 * Phi(T)), 0, math.inf, limit=200)[0]
I3 = quad(lambda T: w(T) * Psi2(T), 0, math.inf, limit=200)[0]
print(f"three-point term  {I1:+.6f}  (exact -1/6)")
print(f"emptiness term    {I2:+.6f}  (exact -1/6)")
print(f"pair-cumulant     {I3:+.6f}  (exact -1/6)")
print(f"K = Cov/L at lag 1, first order: {I1 + I2 + I3:+.6f}  (exact -1/2)")
# sanity: constants and linear functions of T are annihilated by w
print("checks: int w =", round(quad(w, 0, math.inf)[0], 12), " int T w =", round(quad(lambda T: T * w(T), 0, math.inf)[0], 12))
