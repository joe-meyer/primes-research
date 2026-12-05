from fractions import Fraction
def isprime(m):
    if m < 2: return False
    i = 2
    while i * i <= m:
        if m % i == 0: return False
        i += 1
    return True
primes = [p for p in range(2, 200) if isprime(p)]
xs = list(range(1, 21)); ys = primes[:20]
# Newton divided differences (exact rationals)
c = [Fraction(y) for y in ys]
for j in range(1, 20):
    for i in range(19, j - 1, -1):
        c[i] = (c[i] - c[i - 1]) / (xs[i] - xs[i - j])
def f(x):
    r = c[19]
    for k in range(18, -1, -1):
        r = r * (x - xs[k]) + c[k]
    return r
print("Newton coefficients c0..c19 (f(n) = c0 + c1(n-1) + c2(n-1)(n-2) + ...):")
print(" ", [str(v) for v in c])
print("matches p_1..p_20 exactly:", all(f(x) == y for x, y in zip(xs, ys)))
print("\nAfter the data:")
for k in range(21, 31):
    v = f(k)
    iv = int(v) if v.denominator == 1 else None
    print(f"  n={k}: f(n) = {v}   actual p_{k} = {primes[k-1]}   prime? {isprime(iv) if iv is not None else 'not even an integer'}")
print("\nf(0) =", f(0), "  f(1.5) =", float(f(Fraction(3, 2))))
print("\nleading coefficient (of n^19):", c[19], " ~", float(c[19]))
