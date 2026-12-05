# Overnight report: patterns, other number systems, and the base question

Started 2026-12-05 00:07 ET. This file is rewritten as results land; `LOG.md` has the timeline. Every number here
is reproducible from the scripts named next to it, and every "pattern" was compared with a null model first.

## 1. Are primes only prime in base 10?

**No: primality does not depend on the base.** It is a property of the number (divisibility), not of how it is written.
What does depend on the base is which divisibility tests are cheap to read off the digits:

| digit test in base b | what it reads off | divisibility by |
|---|---|---|
| last digit | n mod b | primes dividing b |
| digit sum | n mod (b − 1) | primes dividing b − 1 |
| alternating digit sum | n mod (b + 1) | primes dividing b + 1 |

So the base-b digits carry exactly the information of "n mod lcm(b, b−1, b+1)", which is the information in
"is n divisible by a prime dividing b(b²−1)?". By Dirichlet's theorem nothing else about n mod m helps (primes are equally
dense in every class coprime to m).

**Measured** (`base_study.py`, 4×10⁸ integers near 10⁹, 1.9×10⁷ primes, bases 2…64, `out/17_base_study.png`):
- The observed information about primality from the cheap tests matches the exact Dirichlet prediction in all 63 bases,
  to within 7×10⁻⁵ bits (the simulated plug-in bias is 1×10⁻⁴).
- It depends on the base **only through the survivor fraction s = ∏(1 − 1/q) over primes q | b(b²−1)**: all 63 points lie on
  the curve I = H(f) − s·H(f/s).
- Base 2: s = 0.333, 0.079 bits per number. Base 10: s = 0.242, 0.103 bits. Base 34 (= 2·17; b − 1 = 3·11, b + 1 = 5·7): s = 0.196,
  0.120 bits, the best base up to 64. **Primorial bases are not best:** base 30 has s = 0.249 (b − 1 = 29, b + 1 = 31 add almost
  nothing), base 210 has 0.196, base 2310 has 0.208.
- **Digit features that are not residues are null.** The digit sum modulo m (for several bases and m coprime to b − 1) and the binary
  digit count (popcount) modulo 2, 3, 5, 7 show no information about primality once divisibility leakage is removed (population: no prime
  factor below 10⁴; all |z| ≤ 1.4 except base-10 digit-sum parity at z = 2.6, which is 1 outlier in 10 tests). With the weaker
  population (no factor below 97) that same test gave z = 15: the excess was leakage through factors of 10ᵏ ± 1 (101, 9091, ...), not a
  digit pattern.

**Prior art.** Mauduit–Rivat: digit sums of primes are equidistributed (Gelfond's conjecture). Maynard: infinitely many primes miss any
given digit in large bases. Bourgain: a positive proportion of binary digits of primes can be prescribed. Recreational base-dependent
classes (palindromic, permutable, repunit primes) are properties of representation, not of primality. Nothing found suggests a
digit-level pattern beyond divisibility, and the measurement agrees.

**What it means for sieves.** The digits give you the cheap "casting out" tests, and they are exactly the tests that a wheel
already includes. Choosing the base to make those tests stronger gains at most the survivor fraction in the table; it does not reveal
new information.
