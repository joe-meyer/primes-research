# prime-patterns

Pattern tests on consecutive prime gaps, each compared against null models so
that sieve structure can be separated from anything else.

## Summary (read this first; details and corrections in `research/REPORT.md`, timeline in `research/LOG.md`)

- **Real line.** Every pattern tested (gap histograms, equal gaps, lag matrices, autocorrelation, recurrence plots, digit statistics in other bases) is
  reproduced by a sieve null model (Granville) to within noise. Nothing here helps find primes or predict gaps beyond what sieving already encodes.
  The gap autocorrelation follows rho_k ~ -1/(2k(ln p - ln ln p + B)) (Hardy-Littlewood plus point-process duality).
- **Other bases.** Primality does not depend on the base; digits only leak information through divisibility by primes dividing b(b^2-1).
- **Number fields (the only place arithmetic beats the null).** Angles of prime ideals in quadratic fields are more regular than any sieve model.
  Measured on a GPU pipeline: slope 2 in ln K (primes) vs ~1.0-1.5 (null); the null-subtracted rigidity grows with ln(|D| w^2) for 36 imaginary
  quadratic fields (class number does not matter once the null is subtracted: an earlier "c = 6.27 - 0.40 ln h" was a finite-density artifact shared
  with the null), the same law holds on the hyperbolic circle of real quadratic fields with conductor D_K/R^2, and quaternion primes on S^3 are
  ~0.6x as variable as random shells at low degree. A previous claim of a "2 sqrt N departure" from a provable floor was wrong and is retracted.
- **Status.** Prior art found only for Gaussian primes (Rudnick-Waxman, Chen et al.); the multi-field measurements appear new numerically but follow
  the standard analytic-conductor heuristic. None of this is a sieve improvement.
- **Cubic and quartic fields (December 2026).** The same rigidity gap appears for norms of prime ideals on the unit-log torus of totally real
  cubic (rank 2) and quartic (rank 3) fields: primes are more regular than the sieve null, and the gap vanishes beyond about 3.3 sqrt(N) boxes.
  Across 13 cubic fields the gap depends on both the discriminant D and the regulator R (R matters at ~3 sigma), consistent with a D/R^2 law, but a
  one-parameter law fitted on the cyclic fields did **not** extrapolate (all out-of-sample fields were shallower; refuted as a quantitative law).
  Closest prior art (Rudnick-Waxman, Chen et al., Kuperberg-Rodgers-Roditty-Gershon) has now been **read in full** (arXiv HTML versions). The crossover at about sqrt(N) cells matches Rudnick-Waxman's conjecture, whose cap 2 ln K is really twice the log-conductor of the Hecke characters; a naive rank-2 slope prediction from it failed (measured 2.2-2.8 per ln K, not 4). All three papers treat Q(i) or additive lattice boxes only; none treats multiplicative sectors on the unit torus of a field of unit rank >= 1, or dependence on discriminant or regulator. That gap is the possible novelty here. A first citation search (three web searches) found nothing either, so novelty is unconfirmed but plausible. **Result (C13 in `research/ideas.md`):** extending Rudnick-Waxman's random-matrix cap to a cubic field gives a parameter-free law, structure factor of the primes on the unit torus S(m) = ln C(m) / ln X, with C the analytic conductor of the Hecke character (it contains the discriminant and, through the character's frequency, the regulator). It fits 17 totally real cubic fields (D = 49 to 9409) to rms about 0.03 and reproduces the box variance for K >= 50 to within a few percent; dropping the discriminant or the regulator dependence makes it clearly worse. The sieve null is now decomposed as well: it is an exact random thinning of the unthinned z-rough candidate set R (C14), whose own structure factor follows a power of the same law, S_R = a pred^b with b = 1 + 1.37 (u - 2), u = ln X / ln z (C16, C18, C20, checked on a second field), and these pieces together predict the original prime-minus-null gap dy(K) for the 16 cubic fields of the test (17 with the later out-of-sample field 733) with correlation 0.9 and bias about -0.4, which equals the measured offset (C21, pre-registered). On the rank-3 field Q(zeta_16)^+ the law holds in shape and in its discriminant dependence but with a larger, |m|-dependent offset (C15); a second real cyclic quartic (conductor 17, D = 4913) run at X = 1e8 and 1e9 shows the same slope (1.1) and the same offset profile (delta +0.9..+1.4 at low |m| rising to about +1.8..+2.1), so the offset looks like a rank effect, not a property of one field (X = 1e10 run pending, I11b). The offset itself and the linear form of b(u) are not derived.
  A two-page working note summarising the law, the evidence by unit rank, the null decomposition and the open questions is in [`research/NOTE_conductor_law.md`](research/NOTE_conductor_law.md); it includes the conductor-17 quartic at X = 1e10 (pre-registered I11b, scored 2026-12-06: the quartic offset is a rank effect shared with Q(zeta_16)^+ and its rise with |m| reproduces, but the strict slope/rms band failed; claim C19). At X = 1e11 (prime-only GPU run, pre-registered, hypothesis H1 passed) the offset has not shrunk and its rise with X is decelerating; the earlier reading that the slope drifts upward with X is withdrawn (claim C19, I19c). The prime fraction of the sieve null is the Buchstab function for every degree (C27).
  Exact-norm reruns are done for fields 621, 404, 733, 568 and 756; 564 (R = 5.40) is the one float-only field that could matter (C9).
- **Sieve-survivor sets, the ring-factor conductor and the amplitude rule (December 2026, I18-I28).** (a) A ring-factor correction to the conductor (ln C_ring) reproduces the cubic/quartic/quintic offsets (+0.12, +0.35/+0.28, +0.94 at ranks 2-4) and the per-bin shape with no free parameter (pre-registered, passed); family-average derivation and ranks 0/1 are open. (b) For the z-rough candidate set the variance is S_R = a pred^b with an exponent b(u) that now comes from a formula (Dickman-weighted sums of a sqrt(C/N) law for all ideals; 22 of 22 cases within 0.7), and the amplitude follows 5.4 (0.268/rho)^1.6 / ln^2 z with rho the ideal density: passed on three fresh fields (18 of 18 cases, median model/measured 0.95; the version without rho fails 6 of 18). The exponent 1.6 and pivot were fitted after an earlier failure, rho is collinear with R/sqrt(D), and there is no derivation; cubic fields, X = 1e9. (c) The Liouville (parity) layer over ideals is exactly random on the torus (S = 1.00): the prime indicator is rigid, the sign layer is not. (d) Cost model for large primes (I23): P(prime | survives sieve to z) = e^gamma ln z / ln N regardless of k, so choosing candidates cannot beat sieve depth (Mertens ceiling). **None of this speeds up sieving or prime finding;** it is a measured, partly derived description of how primes and sieve survivors sit on these tori.
- **Smooth, Omega-layer and congruence sets on the torus (December 2026, I30-I32).** Points whose norm is y-smooth, and every Omega = k layer, are flatter on the torus than a random thinning of the lattice points (variance 0.2-0.7 lower at low frequencies, 36 cubic fields for the Omega layers, hash control and lambda = +-1 controls clean); sets defined by congruences on the norm (norm = a mod q, squarefree) are as rigid as the lattice itself, which follows from the norm form being periodic mod q; the sign layer lambda = +-1 is exactly thinning. A quantitative independent-coset model of the congruence sets failed (I32). The zero-mode Liouville sum is the standard Polya sqrt(x) term (parameter-free check on the cyclic field of conductor 7). Two screens for factoring-relevant structure (special-form numbers; NFS smoothness) found no speed-up.
- **Things that came out null** (each with a prediction written beforehand, see `research/LOG.md`): a torus neighbour-conditional test (a tiny repulsion
  that shrinks with size and is useless for search); a Walsh-Hadamard scan of 6.7e7 bitmasks of the binary representation (nothing beyond residues
  mod small primes); Ulam-type layouts on square, hexagonal, triangular and 3D shells (layout changes visibility, not information); and a formula
  fitted to the first 20 primes and scored on primes 21-1000 (no exact predictor; Cipolla's formula tracks the density best).
- **Map of the research.** `research/ideas.md` is the working hub: claim ledger (proven / empirical / null / refuted), idea grid with prior-art checks,
  a relationship graph, and an experiment ledger.

## Licence, citation and how this was made

- **Code** (`*.py`, `*.rs`, `*.wgsl`, `*.sh`): MIT, see `LICENSE`.
- **Text, figures and data** (`README.md`, `research/`, `out/`): CC BY 4.0, see `LICENSE-CC-BY-4.0.txt`.
- Use it, change it, build on it. The only condition is attribution: keep the copyright notice, and cite the work. `CITATION.cff` is read by
  GitHub's "Cite this repository" button.
- **AI assistance.** Much of the code, analysis and writing was done by Claude (Anthropic) working under Joe Meyer's direction, and the commits carry a
  `Co-Authored-By` trailer. Results and claims have not been peer reviewed. Treat every "new" claim here as unconfirmed until prior art has been checked.
- `gpu-angles/` depends on a local checkout of [megamath](https://github.com/joe-meyer/megamath) (see `gpu-angles/Cargo.toml`); the Python parts need only
  `requirements.txt`. The helper scripts that mention specific hosts and paths are my own lab machines and are left in as examples.
- Rubino's Zenodo package is **not** included; see "Running" for where to get it.

## Setup

- Three windows of width 1e9, at 1e9, 1e11 and 1e13: 47.4M, 39.5M and 33.4M primes.
- Null models in the same windows:
  - **Cramér**: each integer is "prime" independently, with probability 1/ln n.
  - **Granville, z=100 and z=10,000**: only integers coprime to every prime up
    to z can be chosen, with an acceptance probability set so the density is
    exactly 1/ln n.
  - **Shuffled**: the real gaps in random order.

## Findings

| Test | Primes | Sieve model (Granville z=10⁴) | Verdict |
|---|---|---|---|
| Hardy–Littlewood pair counts, d = 2..240 | observed/predicted within ±0.15% at every d and scale, consistent with counting noise | (n/a) | HL holds |
| Gap histogram (multiples-of-6 spikes) | matches model within ~0.5% for g ≤ 80 | same | sieve structure |
| Consecutive equal gaps (g, g) | 0.47–0.49× the independent rate | 0.47–0.49× | sieve structure |
| Repeated gaps 24 and 30 specifically | \|z\| ≤ 1.5 vs model at all scales | (n/a) | no extra avoidance (contradicts the Prime-Helix claim) |
| Full lag matrix (g(n), g(n+1)), 700 cells | χ² consistent with noise (p = 1, 1, 0.54) | (n/a) | no structure beyond the sieve |
| Lag-1 autocorrelation of g/ln p | −0.0288, −0.0233, −0.0188 | −0.0290, −0.0232, −0.0188 | within 1σ at every scale |
| Decay \|ρ₁\| ~ (ln p)^−c | c = 1.23 | c = 1.24 (z=100: 1.30) | sieve structure; agrees with reddoma742's c = 1.28 ± 0.05 |
| Recurrence determinism (DET) | 3–4σ **below** shuffled gaps | matches primes (\|t\| ≤ 2) | sieve-induced anticorrelation lowers DET |

The model with z=100 misses about 10% of the lag-1 autocorrelation, and the
z=10⁴ model recovers it. The autocorrelation therefore comes from sieving by
mid-sized primes too, not only by 2, 3 and 5. Nothing in these tests needs
anything beyond a sieve by primes up to 10⁴ plus the 1/ln n density.

**Side result.** With Mertens' constant c_z = ∏ p/(p−1), the z=10⁴ model near
1e9 came out 3.2% too sparse. Its candidate density follows Buchstab's
function, e^γ·ω(u) with u = ln n / ln z ≈ 2.25, which gives 0.968. This is the
mechanism behind Maier's theorem. The model now sets its acceptance
probability from the measured candidate count.

## A Hardy–Littlewood formula for the gap autocorrelation

`hl_acf.py` and `hl_analyze.py` test a closed-form prediction with no
fitted parameters.

**Derivation (heuristic).** Under Hardy–Littlewood, Montgomery and
Soundararajan (2004) give the variance of prime counts in (x, x+H], with
L = ln x:

    Var ≈ (H/L)(1 − (ln H − B)/L),    B = 1 − γ − ln 2π ≈ −1.4152

For a sum of k consecutive gaps S_k, point-process duality gives
Var(S_k) ≈ L²·Var(count in an interval of length kL) = kL(L − ln k − ln L + B).
Since Var(S_k) = k·σ² + 2Σ_{j<k}(k−j)c_j, the lag-k covariance c_k is half the
second difference in k. Only the −L·k ln k term has curvature, so:

    Cov(g_n, g_{n+k}) ≈ −L/(2k)
    Var(g)            ≈ L(L − ln L + B)
    ρ_k               ≈ −1 / (2k(L − ln L + B))

**Measured, 10⁸ to 10¹³** (see `out/hl_acf_summary.md`):

- **The 1/k tail holds.** k·Cov/L = −0.50 within error bars from lag 4 to lag
  1000, at all six scales.
- **Small lags are low.** At lags 1–3 it is −0.465, about 7% short, at every
  scale.
- **ρ₁** is 0.945–0.963 × the prediction from 10⁸ to 10¹³.
- **Var(g)** is 2–4% below the prediction. The shortfall is roughly −0.56·L.
- **reddoma742's fitted exponent is explained.** Averaged over their range,
  10⁴–10⁹, the formula's local exponent d ln|ρ₁|/d ln L = (L−1)/(L − ln L + B)
  is 1.32. They fitted c = 1.28 ± 0.05. The exponent is not a constant; it
  drifts toward 1 as L grows.

The autocorrelations sum to a divergence, Σρ_k ~ −ln K / (2L), so prime gaps
have weak long-range memory. This is the gap-side view of the −H ln H term in
the Montgomery–Soundararajan variance.

**Prior work: Rubino (Zenodo 20558075, June 2026, unrefereed).** His 72-page
manuscript overlaps heavily with this section:

- **Variance:** an empirical master formula, V = L² − L ln(2πL) + κL + …, with
  fitted constants. It is more accurate than our L(L − ln L + B).
- **Envelope:** an empirical 1/k envelope, α = 0.998 ± 0.02, and a heuristic
  eq. (15), C(k,L) ≈ −[1 + ln(2πL)/L]/(2kL). To first order that is the formula
  above.

The one real disagreement is his Theorem 5.1 (tagged empirical and heuristic):
−C(k,L)·kL → γ − γ²/π ≈ 0.471 for every k. His own eq. (15), and the derivation
above, give 1/2 for large k. `rubino_compare.py` tests this:

1. **Large k.** Pooled over our five 1e9-wide windows (L = 21–30), k·Cov/L for
   k ≥ 4 is −0.4945 ± 0.0028, with no drift in L. That is consistent with −1/2
   and about 8σ from −0.471.
2. **Lag 1 has its own constant.** k·Cov/L = −0.4652 ± 0.0014, flat across scales
   (χ² 2.3/4). It is close to his 0.471 but about 4σ from it.
3. **His windows bias the covariances upward.** He centres each unit-width log
   window, [e^(L−½), e^(L+½)], on its global mean. The mean gap drifts by ±½
   across that window, which adds Var(ln p) ≈ 0.08 to every covariance. In his
   units the bias is k·L·Var(ln p)/V. Re-creating his window at L = 21 reproduces
   his variance exactly (338.237 vs his 338.2376). Measured and predicted bias
   agree to 4 decimals at every lag tested, from 1 to 60.
4. **His table, corrected.** Removing that bias from his published L = 29 table
   (`out/8_rubino_comparison.png`) gives mean k·Cov/L = −0.498 over k = 4–30, and
   −0.467 at k = 1. That matches our numbers. His oscillation ("tower") around
   the envelope survives the correction. Our per-lag errors are too large to test
   it.
5. **His high-lag code** (`cov_highk_parallel.py`) uses the same window and global
   mean, so C(k) there carries a constant positive offset, Var(ln p)/V ≈ 1.15e-4
   at L = 29. At k ≳ 100 that exceeds the true |C|. His de-enveloping removes a
   quadratic in log d, which does not exactly cancel the offset. Whether this
   affects the tower results has not been checked here.

## The lag-1 constant

- **First-order theory gives exactly −1/2** (`lag1_theory.py`). Write the Palm
  density of (g_n, g_{n+1}) to first order in 1/L, with the smoothed
  Montgomery–Soundararajan pair deficit −½ ln r. Then Cov/L = E[(a−1)(b−1)H(a+b)]
  with a, b ~ Exp(1). The three-point, emptiness and pair-cumulant terms each
  give exactly −1/6. The short-range ln L piece drops out.
- **Testing at larger L** (`granville_virtual.py`). The measured −0.465 at
  L = 19–30 has to come from higher order. To check, the Granville model (z =
  10⁴) is run at a "virtual" scale L on real integers near 10¹². Its correlations
  are exactly Hardy–Littlewood with the singular series truncated at z. At L = 25
  it reproduces the primes (−0.464). Each L uses 40 windows of 10⁹ integers:

  | L | 25 | 50 | 100 | 200 |
  |---|---|---|---|---|
  | lag-1 k·Cov/L | −0.4640 ± 0.0005 | −0.4710 ± 0.0016 | −0.482 ± 0.005 | −0.496 ± 0.014 |

- **Conclusion.** The offset shrinks as L grows, so a constant −0.464 is rejected
  (4.4σ at L = 50, 3.8σ at L = 100). Under Hardy–Littlewood the lag-1 constant
  tends to −1/2, like every other lag. The −0.465 seen in real primes is a
  finite-L correction. Its decay is roughly (ln L)²/L to L^−½; the coefficient
  is not derived here. Rubino's lag-1 limit γ − γ²/π ≈ 0.471 is passed by
  L = 100–200.

## Angles of Gaussian primes (`gaussian_angles.py`, `gaussian_report.py`)

**Setup.** Prime ideals of Z[i] with norm ≤ X, inert primes excluded. Angles are
θ ∈ (0, π/2), with both conjugates included, studied as φ = 4θ on the circle.
This follows the Rudnick–Waxman (RW) convention.

**Null models.** All match the prime density per radius bin and keep the
θ ↔ π/2 − θ mirror symmetry:

- Poisson.
- 2D Cramér: random visible lattice points of odd norm.
- 2D Granville: visible lattice points whose norm is coprime to P(z), kept
  independently, for z = 100 and z = 1000.

Runs: X = 10⁸, 10⁹ and 10¹⁰, with N = 5.8M, 50.8M and 455M angles. Charts:
`out/9_gaussian_number_variance_1e9.png`, `…_1e10.png` and
`out/10_gaussian_scaling.png`.

**Results.**

- **Small arcs.** Primes give Var/mean ≈ 0.87–0.90, below Poisson. That is a
  lattice effect: a sparse subset of a very regular set. The sieve models
  reproduce this plateau, z = 1000 most closely. Lattice "Farey holes" around
  low-height rational directions dominate local spacing statistics in every
  lattice model, so full-disk spacing histograms and gap autocorrelations are
  not clean tests.
- **Large arcs.** The primes keep getting more rigid, while the sieve models
  level off. At 10¹⁰:

  | m | 1.4×10⁵ | 3.9×10⁵ | 1.1×10⁶ | 2.9×10⁶ | 7.9×10⁶ |
  |---|---|---|---|---|---|
  | K arcs | 3180 | 1168 | 429 | 157 | 58 |
  | primes | 0.55 | 0.46 | 0.37 | 0.26 | 0.21 |
  | z = 1000 | 0.63 | 0.58 | 0.55 | 0.51 | 0.45 |
  | z = 100 | 0.71 | 0.68 | 0.64 | 0.57 | 0.58 |
  | ± (primes) | 0.014 | 0.019 | 0.025 | 0.030 | 0.039 |

- **A provable floor.** By the law of total variance, any model that keeps
  candidates independently with probabilities p_i has
  Var/mean ≥ 1 − Σp_i²/Σp_i (`gaussian_report.py`).

  | X | z = 1000 floor | z = 100 floor | primes below the z = 1000 floor |
  |---|---|---|---|
  | 10⁹ | 0.37 | 0.57 | 0.27 ± 0.04 (K = 105), 0.21 ± 0.05 (K = 43): about 3σ |
  | 10¹⁰ | 0.44 | 0.61 | 0.26 ± 0.03 (K = 157), 0.21 ± 0.04 (K = 58): about 6σ |

  With z fixed, the floor rises with X (the model gets less prime-like), while
  the primes stay low. So the gap widens with scale. Matching the primes would
  need candidates that are almost all primes (z close to √X), which makes the
  comparison circular.
- **Where the rigidity sets in.** The bend in the primes' own curve moves
  roughly like √N, not like N:

  | X | Var/mean falls to 0.80 at m = | m/√N | m/N |
  |---|---|---|---|
  | 10⁸ | 521 | 0.22 | 9.0×10⁻⁵ |
  | 10⁹ | 2,450 | 0.34 | 4.8×10⁻⁵ |
  | 10¹⁰ | 7,920 | 0.37 | 1.7×10⁻⁵ |

  The local exponent is 0.71, then 0.53, trending toward 0.5. That is consistent
  with RW's transition at K ≈ √N, up to log corrections. Plotted against m/√N
  the primes' curves nearly collapse; the sieve models' curves do not.
- **Correction.** An earlier claim that the z = 1000 model departs from the
  primes at m ≈ 2√N does not hold up. The departure point depends on z and X:
  never at 10⁸, 6.3√N at 10⁹, 0.33√N at 10¹⁰. What does scale with √N is the
  primes' own onset of rigidity.
- **Interpretation.** This is consistent with RW's account that large-scale
  angular rigidity comes from zeros of Hecke L-functions. Lattice and sieve
  models reproduce the small-arc plateau but neither the √N-scaled onset nor the
  depth of the rigidity, and no independent-selection model can reach that depth
  (about 6σ at 10¹⁰).

### Matched sieve level and independent rings (`gaussian_rings.py`, `gaussian_rings_chart.py`)

**Setup.** The sieve level is z = X^(1/3), so u = 3 at every scale. Norms are
split into 6 dyadic rings (X/2^(j+1), X/2^j], each an independent realization.
Errors are ring-to-ring standard errors. The floor is compared with the primes
ring by ring (paired). See `out/12_gaussian_rings.png`.

**How far the primes fall below the floor** (floor − primes, in σ):

| arcs K | 10⁸ (z = 464) | 10⁹ (z = 1000) | 10¹⁰ (z = 2154) |
|---|---|---|---|
| 10 | +4.3σ | +5.6σ | **+15.7σ** |
| 25 | +1.9σ | +5.7σ | +8.1σ |
| 63 | +0.3σ | +2.9σ | +5.6σ |
| 100 | −0.7σ | +1.0σ | +3.4σ |

**Results.**

- **The floor is stable.** At fixed u it holds at about 0.31–0.35 across
  scales (ring means).
- **The primes keep getting more rigid.** At fixed K their Var/mean falls: at
  K = 10 it is 0.130, then 0.109, then 0.083. That is the direction Hecke theory
  predicts. The gap therefore widens with X, and the range of K where the primes
  break the floor extends to more arcs.
- **The model tracks the primes where it should.** The matched model agrees with
  the primes for K ≳ 10³ at 10⁸–10⁹ and K ≳ 10⁴ at 10¹⁰. It then levels off at
  about 0.4–0.45.

### Universality: Eisenstein primes (`eisenstein_angles.py`, `universality.py`, `universality_stats.py`)

**Setup.** Z[ω] has 6 units, so angles are taken mod π/3, with φ = 6θ and Hecke
characters e^{6ikθ}. The lattice basis is 1 and e^{iπ/3}, with norm
s² + st + t². The ramified prime is 3. Null models and statistics are the same
as for Z[i]. See `out/11_universality_1e9.png`.

**Results at X = 10⁹:**

| | Gaussian Z[i] | Eisenstein Z[ω] |
|---|---|---|
| angles N | 50,846,982 | 50,845,426 |
| small-arc plateau | 0.883 | 0.889 |
| z = 1000 floor | 0.3725 | 0.3723 |
| bend to 90% / 70% of plateau | 0.371√N / 2.577√N | 0.343√N / 2.576√N |
| primes at K = 58, 43, 32, 24 | 0.22, 0.21, 0.19, 0.16 | 0.22, 0.19, 0.16, 0.16 |
| local spacing variance | 1.30 | 1.43 |
| local lag-1 ACF | +0.005 | +0.014 |

**Agreement between the two systems** (χ², arc sizes m ≥ 1000):

| set | χ² | verdict |
|---|---|---|
| primes | 1.9 / 8 | same |
| Granville z = 1000 | 6.4 / 8 | same |
| Granville z = 100 | 9.9 / 8 | same |
| 2D Cramér | 24.3 / 8, p = 0.002 | different |

**Conclusion.** Two things are universal across Z[i] and Z[ω]: the large-scale
rigidity of the prime angles, and the primes' shortfall against sieve models and
the independent-selection floor. Local spacing statistics are not universal;
they are set by the square vs hexagonal lattice geometry. This is what Hecke
L-functions and random-matrix theory predict: both families have the same
symmetry type, and their zero statistics control the large scales. Measured
against the leading-order formula min(1, 2(1 − ln m/ln N)), both systems lie well
below it at 10⁹.

### Nine fields: does the conductor set the curve's position? (`imag_quad_angles.py`, `conductor_shift.py`, `conductor_fixed_m.py`)

**Setup.** All class-number-1 imaginary quadratic fields:

- D = −3 (Z[ω], 6 units) and D = −4 (Z[i], 4 units);
- D = −7, −8, −11, −19, −43, −67, −163, with units ±1.

`imag_quad_angles.py` handles any field with units ±1 from its norm form.
Its D = −8 output reproduces `sqrt2_angles.py` exactly. Its angle counts
equal 2 × the split primes for every D. Each field has N ≈ 5.08×10⁷ angles at
X = 10⁹.

**Hypothesis.** In leading-order Hecke/RMT theory the rigidity at φ-frequency k
depends on ln(analytic conductor) ~ ln(|D|·(w k/2)²). So the curves should be
ordered by Q = |D|(w/2)², with d(Var/mean)/d ln Q ≈ plateau / ln X ≈ +0.043
below the transition.

**Results.**

- **Shifts track the conductor, but loosely.** Fitted horizontal shifts in
  ln m against Z[i] correlate best with ln Q (R² 0.74; ln|D| alone 0.28, ln w
  alone 0.05). The slope is +0.26, against the naive +0.5, and the trend is not
  smooth.
- **Small and medium arcs (m ≤ 10⁴) are geometry.** The Var/mean dependence on
  ln Q is shared by the sieve model: primes − Granville gives a slope of
  +0.001 ± 0.003 and −0.009 ± 0.007. Large-|D| lattices are very elongated
  (spacing variance 2.4 for D = −163), and that inflates variance. The Z[√−2]
  offset seen earlier is at least partly this.
- **Large arcs (m = 3×10⁴–10⁵, the zeros-controlled regime).** The primes are
  cleanly linear in ln Q: slope +0.028 ± 0.007 and +0.031 ± 0.009, χ²/dof 0.7–0.8,
  about 0.7× the leading-order prediction. The sieve model's slope is smaller
  (+0.021 ± 0.008 and +0.015 ± 0.012). The difference, +0.007 ± 0.010 and
  +0.016 ± 0.015, is not yet significant.

**Status.** Consistent with conductor control at large scales, but not
established. Separating the zeros' effect from geometry field by field needs
about 5× smaller large-arc errors, which means X ≈ 10¹¹–10¹². That is the case
for the GPU (megamath + gapsieve) streaming pipeline.

**Caveats.**

- Each variance comes from one realization, so the precision is only about
  √(2/K) for K arcs.
- Neighbouring m values share data.
- The floor argument covers independent-selection models over a fixed candidate
  set. It says nothing about models with correlated selection.

## GPU pipeline (`gpu-angles/`, Rust + WGSL on megamath)

**Dependencies.** The crate depends on megamath
([joe-meyer/megamath](https://github.com/joe-meyer/megamath), formerly
bigmont-wgpu) at main `55af587` (PR #54, the rename) by path, through a worktree
at `N:\Programming\megamath-main`, and on the same pinned wgpu revision.
`Cargo.lock` is seeded from megamath's. The 10¹¹ batch was built against
`11357e8`, which has the same library code. The
device is opened with SHADER_INT64 + SHADER_F64 and wrapped in megamath's `Gpu`
(health checks, waits, read-back).

**How a run works.**

- Norms are processed in bands of 2³⁰ odd numbers.
- The CPU sieves each band: a prime bitmap, plus z-rough bitmaps for the
  Granville models.
- One WGSL kernel walks every lattice row crossing the band, using exact i64
  norms. It handles the unit sector for w = 4, 6 and the half plane for w = 2.
- **Pass 0** counts primes and candidates per ring.
- **Pass 1** bins each angle φ = wθ into 2²⁴ bins per (ring, set), with a
  hand-written f64 atan (error 4.4×10⁻¹⁶ rad).
- The models accept candidates with the band's measured probability, using a
  deterministic hash as the random source.
- `arcvar` turns the histograms into arc variances, using every bin position
  and arcs of whole bins (so arc lengths are exact).

**Validation.** `angles --cpu-check` re-enumerates the lattice on the CPU with
`f64::atan2` and compares every bin. At 10⁸ (Z[i]) and 10⁹ (D = −4, −3, −163),
all 117,440,512 bins are identical. The totals equal the Python runs
(50,846,982 / 50,845,426 / 50,851,094 at 10⁹).

**Cross-vendor check.** The same runs on the desktop's Radeon RX 6700 XT
(Vulkan, AMD proprietary 26.10.1, Windows) also match the CPU exactly (D = −4
and −163 at 10⁹). The full output files, models included, are byte-identical
to the laptop's (md5 `58a49d0d…` for D = −4, `87fc6be8…` for D = −163). So the
kernel, the f64 atan and the hash-based model sampling are deterministic across
NVIDIA and AMD. The 6700 XT's GPU time is about 1.7× shorter than the 4070's
(2.5 s vs 4.2 s for D = −4 at 10⁹).

**Speed (RTX 4070 Laptop).** About 10–13 s per field at 10⁹, against 5–7 min
for the numba code. GPU tests run on the laptop (`meyer@192.168.0.134`,
`~/pp/`), not on the desktop.

**Estimator note.** On one histogram, the all-positions, random-position and
disjoint-arc variances agree within about 0.01. A 200k-random-position estimate
scatters by about ±0.01 at small arcs, more than √(2/K) suggests, because the
lattice holes give heavy-tailed counts. The earlier Python small-arc values
carry that noise. The GPU `arcvar` estimate uses every position.

### The 2 ln K + ln Q law (nine fields at X = 10¹¹; `slope2.py`, `kappa_model.py`, `conductor_gpu.py`)

**Data.** `gpu-angles` on the laptop's RTX 4070: nine class-number-1 fields,
4.118×10⁹ angles each, six dyadic rings, three sieve models (z = 100, 1000,
4642 = X^(1/3)). About 11 minutes per field. All histogram totals match the
pass-0 counts; D = −4 is exactly 2 × the primes ≡ 1 (mod 4) below 10¹¹.

**Statistic.** y = (Var/mean of the arc count) × ln X_r, per ring, where K is
the number of equal arcs (exact: K = bins / arc length in bins, with every bin
position used) and ln X_r = ln(X/2^r) − 0.307 is the effective log-norm of the
ring. In the normalization of Rudnick–Waxman and Chen et al., y ≈ 2 ln K −
(constant) for 1 ≪ K ≪ √X.

**Result 1: the slope in ln K is 2 for the primes and not for sieve models.**
Fit window K ∈ [30, 0.33√N_ring], mean over rings:

| set | slope in ln K, nine-field mean | fields' range |
|---|---|---|
| primes | **1.958 ± 0.020** | 1.70 – 2.10 |
| Granville z = 4642 (u = 3) | 1.413 ± 0.023 | 0.88 – 1.69 |
| Granville z = 1000 | 0.891 ± 0.024 | 0.65 – 1.24 |
| Granville z = 100 | 0.405 ± 0.033 | 0.11 – 0.55 |

The models' slopes rise with z, toward the primes' as the candidates become
almost all primes. The field-to-field scatter of the primes' slope exceeds the
quoted ring-to-ring errors (D = −67: 1.70 ± 0.06), so ±0.05 is a safer error on
the mean.

**Result 2: the intercept follows the analytic conductor.** With the slope
fixed to 2, y = 2 ln K − κ, and κ for the primes (mean over rings ± SE):

| D | w | ln Q | κ | κ + ln Q |
|---|---|---|---|---|
| −7 | 2 | 1.95 | 4.47 ± 0.11 | 6.42 |
| −8 | 2 | 2.08 | 4.12 ± 0.09 | 6.20 |
| −11 | 2 | 2.40 | 4.04 ± 0.19 | 6.44 |
| −4 | 4 | 2.77 | 3.52 ± 0.14 | 6.29 |
| −19 | 2 | 2.94 | 3.04 ± 0.03 | 5.98 |
| −3 | 6 | 3.30 | 2.98 ± 0.16 | 6.27 |
| −43 | 2 | 3.76 | 2.57 ± 0.11 | 6.34 |
| −67 | 2 | 4.20 | 2.10 ± 0.15 | 6.31 |
| −163 | 2 | 5.09 | 1.11 ± 0.16 | 6.21 |

Here Q = |D|(w/2)². So y ≈ ln(Q K²) − c, with **c = 6.27 ± 0.05** (equal-weight
mean; field-to-field sd 0.14). The variance is governed by the log of the
analytic conductor Q·K² of the Hecke characters at frequency K.

- **Free fit** κ = c − a ln Q: a = 1.003 ± 0.045 (theory: 1).
- **Separate exponents** κ = c − a ln|D| − b ln w: a = 1.007 ± 0.045 and
  b = 1.78 ± 0.15 (theory: 2). The three unit groups (w = 2, 4, 6) fall on the
  same line.
- **Out-of-sample prediction.** From the first eight fields (c = 6.28) I
  predicted κ(D = −163) ≈ 1.2 ± 0.2 before its run finished. It came out at
  1.11 ± 0.16.
- **No ring dependence.** κ's slope in ln X_r is −0.03 ± 0.04, so all of the
  X-dependence is in the 1/ln X factor.
- **Charts:** `out/15_kappa_collapse.png` (nine fields collapse onto 2 ln K − c
  once ln Q is subtracted, while the matched sieve model fans out) and
  `out/16_kappa_vs_lnQ.png`.

**Caveats.**
- With ring-to-ring errors alone the line fits poorly (χ² = 38/7). The
  fields scatter around it by about 0.14 in κ, more than their statistical
  errors. With an error floor of 0.1 the fit is good (χ² = 9/7, a = 1.01 ± 0.06).
  That residual is plausibly real field-dependent O(1) terms (Euler–Kronecker
  type constants), which have not been identified here.
- Each ring's error comes from one realization of six rings.
- Rings are sharp windows in norm, and the counts are unweighted prime counts,
  with ln X_r an effective average. Chen et al.'s statistic is smooth and
  Λ-weighted. The constant c is therefore not comparable to their K_Φ.
- The fit window starts at K = 30 and ends well below the saturation near
  K ≈ 3.3√N.
- Prior work: Rudnick–Waxman and Chen et al. treat Z[i] as far as I read. I have
  not found the field-dependent form stated for other fields, but the
  analytic-conductor heuristic is standard and an expert would expect the
  qualitative dependence. What this adds is the measured law at 10¹¹ with a
  fitted constant.

## Caveats

- The per-cell z-scores use Poisson variance. Overlapping consecutive pairs
  make that slightly conservative (std(z) is 0.8–1.0, not 1).
- RQA uses an embedding dimension of 3, a delay of 1, and a max-norm threshold
  of 0.3·ln X. A single parameter choice was tested.
- A z=10⁴ model is only a partial sieve. Agreement shows that the effects come
  from primes up to 10⁴, not that larger primes contribute nothing.

## Running

```
# Part 1: null models for real-line gaps (windows at 1e9, 1e11, 1e13)
python experiments.py          # about 7 minutes, ~5 GB RAM; writes out/results_*.json
python plots.py                # charts 1–5 and out/summary.md
python stats_check.py          # significance tests
python experiments.py --quick  # small windows, for smoke tests

# Part 2: gap autocorrelation vs Hardy–Littlewood
python hl_acf.py               # ACF to lag 1000 at 1e6..1e13 -> out/hl_acf.json
python hl_analyze.py           # charts 6–7, out/hl_acf_summary.md
python lag1_theory.py          # first-order lag-1 integral (= -1/2)
python granville_virtual.py 40 # Granville model at virtual L = 25..200 (~6 min)

# Part 3: Rubino comparison (needs his Zenodo package extracted; path as argument)
python rubino_compare.py
python rubino_chart.py <path-to-extracted-Rubino_spectral_gaps_repro>

# Part 4: Gaussian-prime angles
python gaussian_angles.py 1e9          # ~8 min, ~20 GB RAM
python gaussian_angles.py 1e10 --lean  # streaming, ~30–60 min, ~30 GB RAM
python gaussian_report.py 1e9          # floors + chart 9
```

Needs numpy, scipy, numba and matplotlib (pypdf only to read Rubino's PDF).
Rubino's package: https://zenodo.org/records/20558075, file
`Rubino_spectral_gaps_repro.zip`, md5 2490b59d76cf9acf929cba0e543a1b31.

## Literature and prior work checked

- **Visual and statistical patterns in primes.** Ulam and Sacks spirals,
  Hardy–Littlewood Conjecture F, Chebyshev bias (Rubinstein–Sarnak 1994),
  Lemke Oliver–Soundararajan 2016, Goldbach's comet, Montgomery–Dyson pair
  correlation, Maier 1985, and Benford's law for primes. All are well studied.
- **GitHub, December 2026.**
  - reddoma742/prime-gaps-autocorrelation: lag-1 ρ₁ fits (log p)^−1.28, with no
    null model. Explained here: the exponent drifts toward 1.
  - ninjas1337/Prime-Helix: claims extra avoidance of repeated gaps 24 and 30.
    Not reproduced here, with |z| ≤ 1.5.
  - polancodf2024/primes-residues: says sequential structure is explained by
    density and the marginal gap distribution. Consistent with these results.
  - No recurrence-plot or RQA analysis of prime gaps was found anywhere.
- **Gap autocorrelation formula.** No source states ρ_k ≈ −1/(2k(L − ln L + B))
  explicitly. Rubino (Zenodo 20558075, unrefereed) has the empirical 1/k envelope
  and a heuristic eq. (15) that agrees to first order. His k-independent
  constant γ − γ²/π is contradicted here (see above).
- **Gaussian angles.** Rudnick–Waxman (arXiv:1705.07498) give the variance
  conjecture and the minimal-gap lemma. Chen et al. (arXiv:1901.07386) give a
  refined conjecture via the Ratios Conjecture. Huang–Liu–Rudnick
  (arXiv:1903.04005) cover almost all narrow sectors. No numerical study of
  consecutive-angle gaps, or of sieve models against Hecke rigidity, was found.

## Novelty assessment (honest)

- **Part 1.** Not new. Every pattern tested is sieve structure plus 1/ln density.
- **Parts 2–3.** The derivation is standard (Montgomery–Soundararajan plus
  point-process duality). New contributions are modest:
  - the explicit gap-autocorrelation law, tested at 10⁸–10¹³;
  - the explanation of reddoma742's fitted exponent;
  - the window-drift bias in Rubino's covariances;
  - the virtual-L method showing lag 1 tends to −1/2.

  That is a short note or comment, not a paper on its own.
- **Part 4.** The multi-field, null-subtracted conductor law (imaginary and real quadratic fields, plus the quaternion check) appears new as numerics;
  the heuristic behind it is standard. An earlier version of this README claimed primes "break a provable floor" beyond arcs of ~2 sqrt N; that was
  an artifact of comparing against the wrong floor and has been retracted (see `research/REPORT.md` section 3).

## Status and next steps (2026-12-06)

- [x] Gaussian, Eisenstein, nine class-number-1 and 27 higher-class-number imaginary quadratic fields at 10^11 (GPU pipeline, validated bin-for-bin).
- [x] Null control: sieve models run through every regression; class-number dependence is null-shared; conductor ln(|D|w^2) dependence survives.
- [x] Real quadratic fields (20 fields, 10^10) and quaternion primes on S^3 (X up to 10^5).
- [x] Base study, gap-information ceiling vs sieve depth.
- [x] Chen et al.'s Conjecture 1.2 constants evaluated and compared with the Q(i) offset (C24, I16). Their weighted/smoothed statistic itself is not reproduced.
- [ ] Function fields F_q[T] as a calibration against a known theorem.
- [x] Cubic (13 fields) and quartic torus work; neighbour-conditional, Walsh, layout and fit-on-20 tests (null results logged).
- [x] Exact-norm reruns for fields 621, 404, 733, 568, 756; regression redone on 19 fields (C9, E7, I1). Open: exact reruns of 564, 469, 785.
- [x] Degree-generic GPU enumerator `tgpu` (degrees 2-5): cubic 1e11 in 6696 s, quartic 1e11 in 1737 s, first quintic exact at 1e8 (I19-I19d).
- [ ] Derive the offset (I18; 2026-12-06: the ring-factor conductor ln C_ring gives bin-averaged +0.12, +0.35/+0.28, +0.94 vs fitted +0.17, +0.40, +0.93 at ranks 2-4, registered rule passed; per-bin scoring passed too: rms falls 3-4x at the quintic and the offsets drop to +-0.1, no free parameter; family average and ranks 0-1 open) and the rough-set exponent b(u) (I20); explain the rank-4 offset +0.83 and the low-|m| excess (the quintic I22 is run). New 2026-12-06 (I21, exploratory): most of the measured 'rank offset' is the histogram cell window, so I18 now targets the remainder: the corrected ladder is +0.07, +0.17, +0.15, +0.36 for ranks 0-3 (ranks 0 and 1 are unchanged by the correction), and +0.83 at rank 4 (I22, quintic at 1e10, pre-registered; strict fit bands missed).
- [x] Read Rudnick-Waxman and Kuperberg-Rodgers-Roditty-Gershon against the torus statistic (`research/ideas.md`, I0, done).
- [x] Test the gap against the Dedekind zeta residue kappa (I1: done, no extra power beyond (D, R)).
- [x] Rough-set law and amplitude (I20, I25-I28): exponent from a formula; amplitude rule passed on fresh fields but fitted, not derived. Liouville probe (I24): no angular structure. Cost model (I23): no candidate-selection gain.
- [ ] Derive the amplitude rho^-1.6 / ln^2 z; test it at X = 1e10 and on a quartic field.
- [ ] 2026-12-06 pivot: look for where new math could find factors faster (see I29 onwards in `research/ideas.md`).
- [ ] A Beurling-primes lab (I2), function-field calibration (I3).
- [ ] Write-up and expert feedback (Rudnick, Waxman). Any outreach to authors is the maintainer's decision.
