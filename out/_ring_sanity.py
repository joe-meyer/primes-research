import numpy as np, math, cmath, sys
sys.path.insert(0, '.')
from ct_hecke_torus import digamma
def loggamma(z):
    z = complex(z); sh = 0
    while z.real < 12: sh += cmath.log(z); z += 1
    z2 = 1/(z*z)
    return (z-0.5)*cmath.log(z) - z + 0.5*math.log(2*math.pi) + 1/(12*z)*(1 - z2*(1/30 - z2*(1/105 - z2/140))) - sh
B2 = [1/6, -1/30, 1/42, -1/30, 5/66, -691/2730, 7/6]
def hurwitz(s, a, N=300):
    tot = sum((n+a)**(-s) for n in range(N))
    z = N + a; tot += z**(1-s)/(s-1) + 0.5*z**(-s)
    term = s*z**(-s-1); fact = 2.0
    for j, b in enumerate(B2, start=1):
        tot += b/fact*term
        term *= (s+2*j-1)*(s+2*j)/(z*z); fact *= (2*j+1)*(2*j+2)
    return tot
q, a = 3, 1
def L(s): return 3**(-s)*(hurwitz(s, 1/3) - hurwitz(s, 2/3))
def Lam(t):
    s = 0.5 + 1j*t
    return cmath.exp(((s+a)/2)*math.log(q/math.pi) + loggamma((s+a)/2)) * L(s)
ph = Lam(0.0); ph /= abs(ph)
f = lambda t: (Lam(t)/ph).real
print("imag part check", (Lam(5.3)/ph).imag, " first value", f(1.0))
T = 80.0; step = 0.05; zs = []; t = 0.2; fp = f(t)
while t < T:
    t2 = t + step; f2 = f(t2)
    if fp*f2 < 0:
        lo, hi, flo = t, t2, fp
        for _ in range(60):
            mid = (lo+hi)/2; fm = f(mid)
            if flo*fm <= 0: hi = mid
            else: lo, flo = mid, fm
        zs.append((lo+hi)/2)
    t, fp = t2, f2
print("zeros found", len(zs), "first", [round(z, 4) for z in zs[:4]], "(known: 8.0397, 11.2492 for L(s,chi_-3))")
W = lambda g: abs(1 - 2**(-(0.5+1j*g)))**2/(0.25+g*g)
S_num = 2*sum(W(g) for g in zs)
c = q/(2*math.pi); tail = 2*(1/(2*math.pi))*1.5*(math.log(c*T)+1)/T
print("sum W numeric", S_num, "+ tail", tail, "=", S_num+tail)
x = 0.5; psi = lambda z: digamma(z).real
g1 = math.log(q)/2 + (psi((1+a)/2) - math.log(math.pi))/2
g0 = math.log(q)/2 + (psi((0+a)/2) - math.log(math.pi))/2
Tsum = sum(x**(-(-a-2*k))/((-a-2*k)*(1-(-a-2*k))) for k in range(0, 80))
print("formula 2g(1)-g(0)+T =", 2*g1 - g0 + Tsum, " (g1,g0,T)", g1, g0, Tsum)
print("no-ring exact diag gamma part 2*g(1) =", 2*g1, "(plus 2Re L'/L(1) in the exact no-ring sum)")
