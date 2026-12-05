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

## 2. Can anything predict the next prime gap better than the sieve?

**Setup** (`gap_info2.py`, `gap_plot.py`, `out/18_gap_info_vs_depth.png`). Sieve a window by every prime up to depth z. For each prime p, the
*survivor pattern* is the distances to the next three numbers that survive. Measure the bits of information this pattern gives about the size
of the next gap (gap class, 41 classes; entropy H = 4.61 bits near 10⁹, 4.81 bits near 10¹¹), with permutation bias correction and
chunk-to-chunk errors. The null is the Granville model at z₀ = 10⁴: the same density, its points a random subset of the numbers that
survive the 10⁴ sieve, so its correlations are exactly the Hardy–Littlewood singular series cut at 10⁴. For z ≤ z₀ the model contains the
same sieve information as the real primes, so any difference would be structure beyond the sieve.

| depth z | 3 | 11 | 100 | 1,000 | 10⁴ | 3×10⁴ | 10⁵ |
|---|---|---|---|---|---|---|---|
| bits near 10⁹ (of 4.61) | 0.545 | 1.039 | 1.833 | 2.553 | 3.055 | 3.461 | |
| bits near 10¹¹ (of 4.81) | 0.527 | 0.971 | 1.668 | 2.349 | 2.737 | 2.887 | 3.078 |
| bits near 10¹³ (of 4.91) | 0.507 | 0.913 | 1.512 | 2.129 | 2.498 | 2.607 | 2.714 |

- **Real primes = sieve model.** For z ≤ 10⁴ the two agree to within 0.0009 bits (10⁹), 0.0005 bits (10¹¹) and 0.0004 bits (10¹³), with errors ≈ 0.001. There
  is no information about the next gap in the real primes beyond what the sieve gives.
- **Beyond z₀ = 10⁴ only the real primes can follow**, since the model has no sieving there: they keep gaining (3.08 bits at 10⁵ near 10¹¹)
  because those survivors are truly primes. That is trial division, not a pattern.
- **A wheel alone (p mod 2310) gives about 1.2 bits** (of 4.6) about the next gap; `gap_info.py` (quick run at 10⁹): real and model agree to
  0.0003 bits at every modulus up to 30030, and the Cramér model, which has no wheel, gives 0.
- **The cost is mild and the returns shrink:** about 0.25 bits per doubling of z for small z, about 0.18 per doubling by z = 100, and under
  0.1 per doubling beyond 10³ near 10¹¹. To know the next gap exactly you must sieve to √X, which is the sieve itself.

**Prior art.** Entropy and incompressibility of prime gaps are discussed in theory (Kolmogorov-complexity preprints), and gap residues are
chaotic with forbidden blocks (2018). I did not find a measurement of the conditional entropy of the next gap given the wheel residue or the
survivor pattern, nor one compared with a sieve-model null. These numbers appear to be new, though they follow what Hardy–Littlewood says.

**What it means.** Gap ranges are predictable only through sieve information, and sieve information has a known price. No learned model or
other feature can beat the null without being given more sieving. This is a ceiling for "pattern" approaches to prime gaps.
