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

## 3. Primes in other number systems: the one place where primes differ from the null

Everything above was a null result: whatever structure the real primes have in the integers, the matched sieve model has it too. The exception
appears when primes are studied inside other rings (Gaussian integers, imaginary quadratic fields, quaternions), where an extra source of
structure, the zeros of Hecke L-functions, lets the primes be *more regular* than any random selection of lattice points.

**3.1 Gaussian-prime angles** (`gaussian_angles.py`, `gaussian_rings.py`, GPU pipeline `gpu-angles/`). The prime ideals of Z[i] have angles on a
circle. Counting how many fall in an arc, the variance is lower than random selection of lattice points can give: with the sieve level matched
across scales (z = X^(1/3)) and six independent norm rings as realizations, the primes sit **4.3σ, 5.6σ and 15.7σ below the independent-selection
floor** at 10⁸, 10⁹ and 10¹⁰ (ten arcs). The onset of the rigidity moves like √N (arc size at which Var/mean falls to 0.8: 0.22, 0.34, 0.37 √N).
Eisenstein primes follow the same curve (χ² = 1.9 on 8 points); the lattice-dependent part differs between fields, the arithmetic part does not.

**3.2 A conductor law** (nine fields with class number 1, X = 10¹¹, 4.1×10⁹ angles each, GPU on an RTX 4070, 11 minutes per field,
`slope2.py`, `kappa_model.py`). Write y = (Var/mean of the arc count) × ln X for K equal arcs. Then for 30 ≲ K ≲ 0.3√N, y ≈ 2 ln K + ln Q − c, with
Q = |D|(w/2)² (D the field discriminant, w the number of units) and c = 6.27 ± 0.05. The slope in ln K is 1.96 ± 0.05 for the primes against
0.4–1.4 for sieve models of increasing depth (z = 100, 1000, 4642). The integer exponents of the conductor were recovered by a free fit
(1.03 ± 0.05 on ln|D|, 2.04 ± 0.18 on ln w), and D = −163 was predicted before its run (κ ≈ 1.2 ± 0.2; measured 1.11 ± 0.16).

**3.3 The correction that matters.** I then ran the class-number-above-1 fields (35 fields in total, h up to 10, D down to −427 where finished).
The raw constant fell with class number (c ≈ 6.27 − 0.40 ln h), and I pre-registered a prediction that this was caused by complex class
characters only. That prediction **failed** (fields with class group Z/2 × Z/2, where every character is real, fell as well). Then the control
did what it should: **the sieve models show the same class-number dependence** (K = 1000: ln h coefficient 0.37 ± 0.09 for primes, 0.49 ± 0.12 for
the matched model), so it is a finite-density effect of taking 1/h of the lattice points, not arithmetic. After subtracting the matched sieve
model, Δy = y(primes) − y(model), the remaining dependence is on the conductor combination only (35 fields):

| | K = 30 | K = 300 | K = 3000 |
|---|---|---|---|
| mean Δy (primes are more rigid) | −3.4 | −1.8 | −0.3 |
| coefficient on ln\|D\| | 1.16 ± 0.17 | 0.64 ± 0.11 | 0.17 ± 0.08 |
| coefficient on ln w | 2.63 ± 0.47 | 1.51 ± 0.31 | 0.45 ± 0.30 |
| coefficient on ln h | −0.57 ± 0.25 | −0.16 ± 0.15 | +0.15 ± 0.11 |

The ln w coefficient is 2.3–2.6 times the ln|D| coefficient at every K, as for a dependence on |D|w², and the class number does not enter once the
null is subtracted. The size of the effect decays with K (it vanishes for arcs smaller than about √X), as the Hecke picture predicts.

**3.4 Quaternion primes on the 3-sphere** (`gpu-angles/src/bin/quat.rs`, `quat_bins.py`). For the lattice points (a, b, c, d) of prime norm,
viewed as unit vectors on S³, I measured the structure factor S(ℓ) = E_c|Σ U_ℓ(⟨x_i, c⟩)|²/N (Monte Carlo over random centers, summed over the
384 symmetries; validated against the exact pair sum to 1σ). At X = 60,000 against sieve models matched at z = 10 and z = 39, averaging over
windows of degrees ℓ = 12…96: primes ÷ model = 0.46 ± 0.18, 0.57 ± 0.31, 0.87 ± 0.21, 0.63 ± 0.06 (combined ≈ 0.63 ± 0.05), so quaternion-prime
directions are about 40% more regular than random shells of the same sieve level. The ℓ-dependence is not resolved at this size (a larger run, X = 10⁵,
was in progress). A check at X = 30,000, where the z = 1000 model coincides with the primes, gives 0.99–1.04, so the pipeline is unbiased.

**3.5 Prior art and novelty.** The variance conjecture (Rudnick–Waxman 2017; refined with the Ratios Conjecture by Chen et al. 2019) is stated for
Gaussian primes only, with a function-field analogue; I found no numerical or theoretical statement for other discriminants, for the
class-number question, or for quaternion primes (only plots of Hurwitz primes on S³ and a variance conjecture for lattice points on S²). The
analytic-conductor heuristic that predicts ln(|D|w²) is standard, so the qualitative dependence would be expected by specialists; the measurement
at 10¹¹ over 35 fields, with the null control and the correction above, appears to be new. I have not shown this to any expert.

**3.6 Caveats.** Errors on each field are ring-to-ring scatter from six rings, and the line fits scatter by about 0.14 in the constant between fields
(real field-dependent terms or underestimated errors); the sieve-model comparison uses one model (Granville, z = X^(1/3)) and one realization;
the quaternion windows rely on a Poisson reference that depends on the symmetric harmonic count; these are exploratory numbers, not theorems.
