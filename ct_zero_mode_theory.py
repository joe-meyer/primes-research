"""I31 step 0: the zero mode (sum) of the Liouville weight over odd-norm points is the Polya-type main term F(x) ~ kappa^(2) sqrt(x) / zeta_K^(2)(1/2),
where (2) removes the Euler factors at the primes above 2.  Cyclic cubic of conductor 7 (D = 49, R = 0.5255, h = 1), 2 inert (one prime of norm 8).
Prediction (no free parameter): F(x)/sqrt(x) = -2.744, odd-norm ideal density 0.26275.  Measured (ct_zero_mode.py, out/lam7): cumulative F/sqrt(x) = -2.90, -2.93, -2.57, -2.80; points/x = 0.26272."""
import math, cmath
B = [1/6, -1/30, 1/42, -1/30, 5/66, -691/2730, 7/6]
def hz(s, a, N=30):   # Hurwitz zeta by Euler-Maclaurin
    t = sum((n + a) ** (-s) for n in range(N)) + (N + a) ** (1 - s) / (s - 1) + 0.5 * (N + a) ** (-s)
    for k in range(1, len(B) + 1):
        poch = 1.0
        for j in range(2 * k - 1): poch *= (s + j)
        t += B[k - 1] / math.factorial(2 * k) * poch * (N + a) ** (-s - 2 * k + 1)
    return t
s = 0.5; w = cmath.exp(2j * math.pi / 3); chi = {}; x = 1
for k in range(6): chi[x] = w ** k; x = x * 3 % 7
L = 7 ** (-s) * sum(chi[a] * hz(s, a / 7) for a in range(1, 7))
zK = -1.4603545088095868 * abs(L) ** 2; R = 0.5255; kappa = 8 * R / (2 * 7)
print("zeta_K(1/2) =", zK, " kappa =", kappa, " odd-norm density =", kappa * (1 - 1 / 8))
print("predicted F(x)/sqrt(x) =", kappa * (1 - 1 / 8) / (zK * (1 - 8 ** -0.5)))
