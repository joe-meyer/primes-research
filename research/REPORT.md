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

**3.3 The correction that matters.** I then ran the class-number-above-1 fields (36 imaginary quadratic fields in total, h up to 10, D down to −427).
The raw constant fell with class number (c ≈ 6.27 − 0.40 ln h), and I pre-registered a prediction that this was caused by complex class
characters only. That prediction **failed** (fields with class group Z/2 × Z/2, where every character is real, fell as well). Then the control
did what it should: **the sieve models show the same class-number dependence** (K = 1000: ln h coefficient 0.37 ± 0.09 for primes, 0.49 ± 0.12 for
the matched model), so it is a finite-density effect of taking 1/h of the lattice points, not arithmetic. After subtracting the matched sieve
model, Δy = y(primes) − y(model), the remaining dependence is on the conductor combination only (35 fields):

| | K = 30 | K = 300 | K = 3000 |
|---|---|---|---|
| mean Δy (primes are more rigid) | −3.1 | −1.7 | −0.3 |
| coefficient on ln\|D\| | 1.00 ± 0.11 | 0.59 ± 0.07 | 0.16 ± 0.05 |
| coefficient on ln w | 2.42 ± 0.44 | 1.45 ± 0.28 | 0.44 ± 0.28 |
| coefficient on ln h | −0.40 ± 0.22 | −0.11 ± 0.13 | +0.15 ± 0.10 |

The ln w coefficient is 2.4–2.8 times the ln|D| coefficient at every K, as for a dependence on |D|w², and the class number does not enter once the
null is subtracted. The size of the effect decays with K (it vanishes for arcs smaller than about √X), as the Hecke picture predicts.

**3.4 Quaternion primes on the 3-sphere** (`gpu-angles/src/bin/quat.rs`, `quat_bins.py`). For the lattice points (a, b, c, d) of prime norm,
viewed as unit vectors on S³, I measured the structure factor S(ℓ) = E_c|Σ U_ℓ(⟨x_i, c⟩)|²/N (Monte Carlo over random centers, summed over the
384 symmetries; validated against the exact pair sum to 1σ). At X = 60,000 against sieve models matched at z = 10 and z = 39, averaging over
windows of degrees ℓ = 12…96: primes ÷ model = 0.46 ± 0.18, 0.57 ± 0.31, 0.87 ± 0.21, 0.63 ± 0.06 (combined ≈ 0.63 ± 0.05), so quaternion-prime
directions are about 40% more regular than random shells of the same sieve level. At X = 100,000 (ℓ ≤ 128, models z = 10 and z = 46, 60 centers) the ratio against z = 46 rises with the degree: 0.34 ± 0.21 (ℓ 12–24), 0.50 ± 0.11 (24–40),
0.66 ± 0.11 (40–64), 1.04 ± 0.14 (64–97), i.e. the extra regularity is concentrated at low and medium degrees and is gone by ℓ ≈ 80, the direction the conductor
heuristic predicts (rigidity ∝ (2 ln ℓ + c)/ln X). A fit of ln X · ratio against ln ℓ gives slope 5.4 ± 1.7 at X = 10⁵ and 0.9 ± 1.3 at X = 6·10⁴ (prediction 2):
the sign is right, the slope is not resolved. Treat the quaternion result as suggestive, not a law. A check at X = 30,000, where the z = 1000 model coincides with the primes, gives 0.99–1.04, so the pipeline is unbiased.

**3.4b Real quadratic fields** (`gpu-angles/src/bin/realquad.rs`, `rq_analyze.py`, `rq_plot.py`, figure `out/21_real_quadratic_conductor.png`). For
Q(√d) with class number 1 the prime ideals of norm ≤ X have generators in a fundamental domain of the unit group; the "angle" is the hyperbolic angle
u = ln(x/|y|) mod 2 ln ε, wrapped onto a circle. The tool was validated by an exact count: the number of prime-ideal points equals twice the number of
split primes, for 20 fields plus d = 43, 67 (regulators up to 11.5). I ran 30 fields (d = 2…97, regulators 0.48–11.5, D_K 5–284) to X = 10¹⁰ with the
same arc-count variance statistic and the same null (Granville model at z = 2154 ≈ X^(1/3)) as for the imaginary fields. The second batch of ten
(d = 19, 31, 43, 47, 59, 67, 71, 73, 89, 97) was added to pull D_K and R apart.
- Slope of y = (Var/mean) ln X_r against ln K: **1.953 ± 0.024 for the primes** (prediction 2), 1.313 ± 0.033 for the sieve null (which should not reach 2).
- Null-subtracted gap Δy, regressed on ln D_K and ln R (K = 30): **+0.86 ± 0.21 per ln D_K** (imaginary fields: +1.00 ± 0.11 per ln|D|) and
  **−1.47 ± 0.29 per ln R**; a conductor D_K/R² predicts a ratio of −2, found −1.7 ± 0.5. Against the single combination ln Q_real, Q_real = D_K(π/2R)²:
  slope **+0.64 ± 0.13** (K = 30, 5σ), +0.42 ± 0.09 (K = 300), +0.06 ± 0.08 (K = 3000), the same decay with K as in the imaginary case
  (χ² 34/28, 22/28, 14/28).
Scaling check at X = 10¹¹ (d = 5, 13, 43, 97; 4.1·10⁹ prime-ideal points each, z = 4642 null, 2²⁴ bins): primes' slope in ln K 1.90 ± 0.03, 2.09 ± 0.10,
1.93 ± 0.05, 2.05 ± 0.05; null-subtracted Δy at K = 30 / 300 is −1.1 ± 0.7 / −0.7 ± 0.3 (d=5), −2.9 ± 0.8 / −1.7 ± 0.5 (13), −4.0 ± 0.5 / −2.3 ± 0.3 (43),
−4.0 ± 0.5 / −2.2 ± 0.3 (97), consistent with the 10¹⁰ values (the statistic should not depend on X). The slope of Δy(K=30) on ln Q over these four
fields is 0.91 ± 0.26, closer to the imaginary value (≈1.0) than the 10¹⁰ fit; the 0.64 above is probably a finite-X effect.
So the arithmetic rigidity of prime ideals is not special to imaginary quadratic fields: the same law with the same size of the discriminant coefficient
holds on the hyperbolic circle of real quadratic fields, with the regulator playing the role of w. Caveats: 30 fields, class number 1 only, a single X,
and the single-Q slope (0.64) is lower than the imaginary one (about 1.0), which I have not explained (the K=30 window may sit closer to the
saturation point in these fields). Prior art: Rudnick–Waxman (arXiv 1903.04005) only mention the real quadratic analogue in a short section; Baier–Roy
(2024) treat equidistribution in sectors; I found no variance measurement.

**3.4c Totally real cubic fields: rank-2 torus** (`gpu-angles/src/bin/cubictorus.rs`, `ct_analyze.py`, `ct_delta.py`). Fields Q(ζ₇)⁺ (D = 49, regulator
0.5255) and Q(ζ₉)⁺ (D = 81, regulator 0.8493), both class number 1 with every sign pattern realised by units. Every prime ideal has exactly one totally
positive generator α; reducing log|α_i| − ln(N)/3 modulo the lattice of totally positive units (generated by η₁², η₂²) puts it on a 2-torus, and the
count of points with prime norm is exactly 3 × (split primes) + 1 (validated at 3·10⁶, 10⁹ and 5·10⁹, for both fields). Statistic: counts in L × L boxes
at every one of the M² = 2048² positions (periodic), K = M/L boxes per side, y = (Var/mean) ln X_r as before, same Granville nulls
(z = 2154 for X = 10¹⁰).
- X = 10¹⁰, six norm rings, K in [30, 400]: slope of y in ln K = 2.83 ± 0.06 (Q(ζ₇)⁺) and 2.86 ± 0.02 (Q(ζ₉)⁺), against 2.23 ± 0.10 and 2.09 ± 0.13 for the matched sieve null
  (z = 2154). The circle (real quadratic) had 1.95 for primes and 1.3 for the null, so absolute slopes are not comparable between 1D and 2D (the 2D null is not flat in this K window).
- The cleaner statement is the gap Δy(K) = y(primes) − y(null): −1.55 ± 0.25 (Q(ζ₇)⁺) and −1.92 ± 0.32 (Q(ζ₉)⁺) at K = 30, shrinking monotonically to ≈ −0.1 at K ≈ 340.
  The rigidity vanishes where the number of boxes K² reaches about 3.3 √N_ring (N_ring ≈ 2·10⁸, 3.3 √N ≈ 5·10⁴, K ≈ 220), the same "boxes ≈ 3.3 √N" scale as the circle,
  so the cutoff seems to be set by the number of boxes, not the side length.
- Rank 3 and above, and the conductor dependence on the torus, are not measured yet. 2 fields are too few to fit a conductor law.
Prior art: equidistribution of prime ideals on tori (multi-dimensional Hecke, arXiv 1509.04378) and the spin of prime ideals (arXiv 1110.6331) exist; I found no variance
measurement on a rank ≥ 2 torus. This search was shallow.

**3.4c-ter Conductor dependence on the rank-2 torus** (`ct_conductor.py`, cyclic cubic fields of prime conductor from `cyc_cubic_params.py`: q = 13, 19, 37, 79 plus Q(ζ₇)⁺, Q(ζ₉)⁺;
D = 49 … 6241, regulator 0.53 … 4.70; every field passes the exact count 3 × split + 1 at 3·10⁷ and, for the ones run at 10¹⁰, at X = 10¹⁰). Δy(K) = y(primes) − y(z = 2154 null) at K = 30 boxes per side:
−1.55 ± 0.25 (D = 49), −1.92 ± 0.32 (81), −1.94 ± 0.19 (169), −1.68 ± 0.40 (361), −1.39 ± 0.29 (1369), −0.93 ± 0.31 (6241). Regression on [1, ln D, ln R]:
+0.72 ± 0.29 per ln D and −1.26 ± 0.65 per ln R (K = 30; χ² 0.3/3), and +1.01 ± 0.44 / −1.86 ± 0.98 at K = 20; against ln(D/R²) alone: slope +0.80 ± 0.28 (K = 30), 1.08 ± 0.42 (K = 20), 0.63 ± 0.23 (K = 50).
So the same structure as the circle (real quadratic: +0.86 per ln D_K, −1.47 per ln R) and the imaginary fields (+1.0 per ln|D|): rigidity weakens with the discriminant and strengthens with the regulator,
in the ratio ≈ −2 expected for a conductor ∝ D/R². The statistical power is modest (6 fields, the range of ln(D/R²) is only 4.5–5.6, since D and R² grow together), so this is consistency with the conductor law, not a measurement of the exponent.
Not yet in: q = 97 (host1), and 10¹¹ runs for Q(ζ₇)⁺, Q(ζ₉)⁺ (laptop).

**3.4c-quater Scaling in X on the rank-2 torus** (Q(ζ₇)⁺ at X = 10¹¹ on the laptop, z = 4642 ≈ X^(1/3), 2048² grid, exact count 4,118,062,933 = 3 × split + 1). At fixed K, Δy is larger at 10¹¹
(−2.31 ± 0.31 at K = 30 vs −1.55 ± 0.25 at 10¹⁰), but the two curves coincide when the box count K² is scaled with √X, i.e. K → K·10^(1/4):
10¹⁰: K = 11.6, 18.8, 30.1, 48.8, 78.8, 128 → Δy = −2.62, −2.03, −1.55, −1.05, −0.63, −0.34;
10¹¹: K = 22.0, 35.3, 56.9, 93.1, 146, 205 → Δy = −2.84, −2.06, −1.38, −0.83, −0.45, −0.26 (errors 0.1–0.5; all pairs agree within 1σ).
So on the 2-torus the rigidity gap is a function of K²/√N (boxes per √N) alone, as for the arcs of the circle (K/√N); the cutoff at ≈ 3.3 √N boxes is a property of the problem, not of the run.

**3.4c-bis Quartic field Q(ζ₁₆)⁺: rank-3 torus** (`quartictorus.rs`, `qt_analyze.py`; D = 2048, regulator 2.44, cyclotomic-unit lattice, count exactly 4 × split primes + 0 at 3·10⁶, 10⁸, 10⁹).
X = 10⁹ (ring 0 has 2.5·10⁷ points, 128³ grid, K boxes per side): Δy = y(primes) − y(z = 2154 null) is −2.3 ± 0.6 at K³ = 41 boxes, −1.25 ± 0.17 at 621, −0.84 ± 0.16 at 1575,
−0.22 ± 0.09 at 16,800 and zero (0.02 ± 0.04) at 2.6·10⁵. The rigidity again dies where the number of boxes reaches ~3.3 √N_ring (≈ 1.7·10⁴).
Correction to an earlier guess of mine: I had predicted weak rigidity (|Δy| ≲ 1 everywhere) from the large discriminant; it is not weak. A caution on the 10⁸ pre-run
(Δy −0.75 at K³ = 41): there the z = 2154 null is X^0.42, much deeper than the X^(1/3) matching used elsewhere, so it nearly coincides with the primes; use z ≈ X^(1/3) nulls only.
Across ranks, at a fixed number of boxes B ≈ 600 the gap is ≈ 0 (circle, X = 10¹⁰), ≈ −1.7 (rank 2), −1.25 (rank 3): the rigidity is present in every dimension I could reach and is
cut off by the number of boxes, not by the box side.

**3.4d Diffraction (structure factor) of prime ideals on the rank-2 torus** (`ct_fourier.py`; Q(ζ₇)⁺ and Q(ζ₉)⁺ at X = 10¹⁰, 2048² grid, rings 0 and 3).
S(m) = |Σ e^{−2πi m·x}|²/N from the point histogram (Poisson = 1; values at |m| above ~500 are depressed by the binning). Results:
- **No Bragg peaks.** The largest S over ~1.3·10⁶ modes at |m| > 20 is 14–16× the mean, as expected for exponential speckle (ln of the number of modes ≈ 15), for the primes and the
  sieve model alike (one outlier, 18× for Q(ζ₉)⁺ ring 0 at (61, −995) near the Nyquist edge, is a 2% fluctuation and not repeated in the other ring or field). The prime-ideal arrays are diffuse.
- **Suppressed density fluctuations (hyperuniform-like) at low |m|.** For Q(ζ₇)⁺, ring 0: S = 0.06 at |m| = 1, 0.2 at |m| = 2–5, 0.3 at 10–14, 0.5 at 40–50, reaching the
  sieve model's value (≈ 0.6) at |m| ≈ 100–140, while the z = 2154 sieve model sits at 0.25–0.6 over |m| = 1–50. So S_primes/S_null ≈ 0.35 for |m| < 5, rising to 1 near |m| ≈ 100–150,
  the Fourier-space version of "rigidity until the number of boxes ≈ 3.3 √N" (|m| ≈ 100–150 corresponds to ~ 4·10⁴ boxes). Q(ζ₉)⁺ and ring 3 show the same shape.
- This agrees with the 2024 finding that the primes on the line have a purely diffuse (absolutely continuous) diffraction spectrum (arXiv 2406.13687), contradicting earlier claims of
  Bragg-like peaks; I found no prior work on the diffraction of prime ideals of other quadratic or cubic fields, but this is the same information as the box variance in different language.

**3.6 Factor structure of the number line** (`gpu-angles/src/bin/omegastats.rs`, `omega_analyze.py`; windows of 2·10⁹ integers starting at 10⁷ … 10¹¹, ω(n) = distinct prime factors, segmented prime-power sieve).
Asked in the brainstorm: "how often do factors show up, and what changes as we scale up?" Single-prime frequencies are exactly 1/q; the content is in the joint statistics.
- **Variance of ω.** Observed Var(ω) − ln ln A = −1.44, −1.56, −1.65, −1.69, −1.71 (A = 10⁷ … 10¹¹). The independent-prime (Kubilius) model would give ln ln x + B₁ − Σp⁻² = ln ln x − 0.19; the observed value is
  lower by almost exactly π²/6 = 1.645: Cov(1_p, 1_q) = −1/(pq) for the pairs of primes with pq > x (they can never both divide the same n ≤ x), and Σ_{pq > x, p,q ≤ x} 1/(pq) → ∫₀¹ ln(1/(1−t)) dt/t = π²/6.
  So Var ω → ln ln x + B₁ − Σp⁻² − π²/6 = ln ln x − 1.836, approached slowly (the gap is 0.13 at 10¹¹, about 3/ln x). This is where π enters the factor statistics; I derived it myself and have not checked whether it appears in the literature in this form.
- **Lag covariances.** Cov(ω(n), ω(n+h)) = Σ_{p|h} 1/p − Σ_p p⁻² (independent-prime model: p ≠ q terms vanish by CRT, p = q gives 1/p if p | h and 0 otherwise). Observed − model at h = 1: +0.073, +0.071, +0.068, +0.063, +0.058 (10⁷ … 10¹¹);
  averaged over h ≤ 64: +5.7·10⁻³ → +2.9·10⁻³. The residual is small, decays with scale, and has the h-dependence of the model's own terms (e.g. h = 6, 10, 12 negative, h = 7, 11 positive, a finite-size large-prime effect); no sign of anything beyond CRT.
- **Interval variances.** The variance of Σ_{n∈I} ω(n) over H consecutive integers cannot be tested against a model without knowing every lag covariance to about 10⁻⁶ (the H² Σ cov terms cancel against H Var), so with the first-order model the ratio is meaningless for H ≳ 64. I report no result here.
Conclusion: the factor-structure statistics follow the classical (Kubilius/Erdős–Kac) picture with large-prime corrections, converging at a 1/ln x rate; no anomalies; nothing here is new apart from the explicit check and the π²/6 explanation above.

**3.5 Prior art and novelty.** The variance conjecture (Rudnick–Waxman 2017; refined with the Ratios Conjecture by Chen et al. 2019) is stated for
Gaussian primes only, with a function-field analogue; I found no numerical or theoretical statement for other discriminants, for the
class-number question, or for quaternion primes (only plots of Hurwitz primes on S³ and a variance conjecture for lattice points on S²). The
analytic-conductor heuristic that predicts ln(|D|w²) is standard, so the qualitative dependence would be expected by specialists; the measurement
at 10¹¹ over 35 fields, with the null control and the correction above, appears to be new. I have not shown this to any expert.

**3.6 Caveats.** Errors on each field are ring-to-ring scatter from six rings, and the line fits scatter by about 0.14 in the constant between fields
(real field-dependent terms or underestimated errors); the sieve-model comparison uses one model (Granville, z = X^(1/3)) and one realization;
the quaternion windows rely on a Poisson reference that depends on the symmetric harmonic count; these are exploratory numbers, not theorems.

## 4. Map of connections, with what was checked

| Direction | Prior art (searched 2026-12-05) | What I did | Verdict |
|---|---|---|---|
| Other bases / digits | Mauduit–Rivat, Maynard, Bourgain; recreational classes | Exact information of base-b digits; 10 digit features with null | Closed: digits carry divisibility only (section 1) |
| ML / learned patterns | Several papers, no sieve-model ceiling found | Information about the next gap vs sieve depth, real vs Granville model | Closed: no information beyond the sieve (section 2) |
| Entropy / compressibility of gaps | Theory preprints, residue-gap dynamics | Measured bits about the next gap from wheel residues and survivor patterns, 10⁹–10¹³ | New numbers, null result |
| Hecke / random-matrix rigidity of prime-ideal angles | Gaussian primes only (RW 2017, Chen et al. 2019) | 35 imaginary quadratic fields at 10¹¹, GPU pipeline, null-subtracted | Real, arithmetic-specific effect; depends on |D|w² (section 3) |
| Quaternion (Hurwitz) primes on S³ | Plots only; variance conjecture for S² lattice points | Structure factor with sieve-model null, X up to 10⁵ | Rigidity present (≈ 0.63 of the null), ℓ-dependence unresolved |
| Real quadratic fields (hyperbolic angles) | Theory sketched in Huang–Liu–Rudnick §4; no numerics found | Not run (needs a new kernel, 2–3 h) | Best next direction |
| Arithmetic topology (primes as knots) | Conceptual; no computational work found | Not run | No route to sieving; low priority |
| Visibility graphs of prime gaps | Done for d-primes; ordinary primes not found | Not run | Expected null (depends on the marginal and weak correlations the sieve explains) |
| Function fields F_q[T] | Rudnick–Waxman prove their analogue | Not run | Calibration, not discovery |
| Zeta zeros as a prime locator | Explicit formula, classical | Argued only | Needs ~x/H zeros to resolve a window of width H: no gain over sieving |

## 5. What this means for finding primes and improving sieves

**It does not give a shortcut, and the measurements say why.** Prime gaps and primality are predictable from a given amount of sieving (bits about the next gap grow
slowly with the depth z: about 0.18 per doubling of z near z = 100 and under 0.1 beyond 10³), and *nothing else I tested adds information beyond
that*: not other bases, not digit sums or binary digit counts, not the previous gaps, not the Gaussian/Hecke structure of the primes. The sieve
models match the real primes to 0.001 bits at every depth.

What would be useful:
- The bits-versus-depth curve (`out/18_gap_info_vs_depth.png`) is a quantitative guide for gap hunters on how much pre-sieving to buy before deciding which
  windows to test, and it can be computed from the Granville model without real primes (it agrees to 0.0005 bits).
- Base choice affects only which small-prime tests are cheap to read from digits, along one curve (section 1). Base 34 has the highest cheap-test yield below
  65; primorial bases do not.
- The sieve itself is already at the practical limit (primesieve: wheel 210, segmented, bucket sieve); no practical sublinear sieve exists. Any
  speed-up would be engineering (GPU, memory layout), not a pattern.

**Where the primes really are different** is in the extra regularity inside number fields (section 3), which is about the distribution of primes
over directions, not about locating primes. It is an arithmetic structure with a clean dependence on the field's conductor, but it does not predict
where the next prime is.

## 6. Summary of what is new and how confident I am

| Result | Status |
|---|---|
| Base-b digits give exactly the divisibility information of b(b²−1); all bases on one curve | Follows from Dirichlet's theorem; the measurement is clean but not surprising |
| Digit-sum / popcount features null once leakage removed | Consistent with Mauduit–Rivat; my first z-score (z = 15) was leakage, fixed |
| Next-gap information vs sieve depth, real = model to 0.001 bits | New numbers; consistent with Hardy–Littlewood |
| Gaussian-prime angles beat the independent-selection floor by up to 15.7σ | Matches the Rudnick–Waxman picture; floor argument is elementary |
| Conductor dependence ln(|D|w²) of the null-subtracted rigidity, 35 fields | Appears new (numerics); heuristic standard |
| Class-number dependence of the raw constant | Real but NOT arithmetic: shared by the null (a trap I fell into and caught) |
| Quaternion primes on S³ about 0.63 of the null | Preliminary; appears new (numerics); ℓ-dependence unresolved |

Nothing here is a theorem, nothing is peer reviewed, and the gap between "a measurement I could defend to a specialist" and "a result" is still
wide. The most valuable next step, if you want to push, is the real quadratic field (hyperbolic angle) experiment, then showing the 35-field
result to someone who works on Hecke angles (Rudnick or Waxman), who will know instantly whether the conductor dependence is already
understood.
