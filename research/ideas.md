# Ideas, claims and how they connect

Single hub for the research. `LOG.md` stays the chronological record (what was run, when, raw numbers); this file is the
*map*: what is proven, what we measured, what failed, what to try next, and how they depend on each other.
Created 2026-12-05. Rule from the start: **novel or unproven things only**, with prior art checked first.

---

## 0. How this file works

**IDs.** `L` = literature (proven / conjectured / claimed by others), `C` = our claim (a measured result),
`I` = idea (not yet run), `E` = experiment (a run, links to `LOG.md`).

**Status vocabulary** (one word per claim):

| Status | Meaning |
|---|---|
| PROVEN | Published theorem, or an identity we checked by algebra. |
| CLAIMED | Reported proven, not independently refereed (e.g. the November 2026 RH proof). |
| CONJ | Conjecture or heuristic in the literature. |
| EMPIRICAL | Our measurement, with its strength (sigma, N). Real, but not understood. |
| NULL | We tested for an effect and found none beyond known structure. |
| REFUTED | We made a prediction and it failed. Kept on purpose. |
| OPEN | Unknown, nobody has settled it. |

**Idea lifecycle:** `INBOX` -> `PRIOR-ART` (searched, result written in section 5) -> `PLANNED` (prediction written
*before* the run) -> `RUNNING` -> `DONE` (result linked, claims updated).

**Update protocol after every experiment** (5 minutes, this is what keeps the map alive):
1. Add an `E` row in section 4 with the `LOG.md` heading and one-line result.
2. For each claim it touches: change its status/strength in section 1, or add a new `C` row.
3. Add/redraw edges in the graph (section 3): *supports*, *refutes*, *motivates*, *depends on*, *may already be covered by*.
4. Anything new it suggests goes into the inbox (section 6) with an `I` id, even half-formed.
5. If a prediction failed, mark the claim REFUTED and say what we got wrong. Never delete it.

**Why not a database or a tool?** The graph is ~30 nodes. Mermaid inside this file renders in the app, on GitHub and in
VS Code, and diffs well in git. If it passes ~60 nodes, move nodes/edges to `graph.yaml` and generate the diagram and
tables with a small script. Until then, hand edits are cheaper than infrastructure.

---

## 1. Claim ledger

### Literature (not ours)

| ID | Statement | Status | Source / note |
|---|---|---|---|
| L1 | Primes behave like a random subset of the integers with density 1/ln n, thinned by small-prime sieving (Cramér, Granville refinement). Hardy-Littlewood/Bateman-Horn give the correlations. | CONJ | Standard. Our *null model* is the sieve version (z-rough thinning). |
| L2 | Riemann Hypothesis: pi(x) = li(x) + O(sqrt(x) ln x). | CLAIMED | Alpoge + Claude, 20 Nov 2026; Lean-verified by Lean FRO / Mathlib 21 Nov; no refereed human-readable account as of 3 Dec; Clay undecided. |
| L3 | pi(x) - li(x) changes sign infinitely often, with size at least ~ sqrt(x) log log log x / ln x. So the fluctuations cannot be smoothed away. | PROVEN | Littlewood. |
| L4 | No non-constant polynomial (or rational/algebraic function) takes only prime values. | PROVEN | Classical. |
| L5 | Primes are not recognised by finite automata in any base; digit sums and prescribed digits of primes are well behaved. | PROVEN | Minsky-Papert; Mauduit-Rivat; Bourgain, Maynard. |
| L6 | Bateman-Horn holds over F_q[t] for large q, with relative error O(q^-1/2). | PROVEN | Entin (Compositio 2016), building on Bary-Soroker. Only the large-q limit. |
| L7 | The Cramer model overestimates the variance of primes in short intervals by a log factor. | CONJ | Goldston-Montgomery, Montgomery-Soundararajan. |
| L8 | **Rudnick-Waxman Conjecture 1.2** (Gaussian primes, arcs of length pi/(2K), N ~ x/ln x): Var ~ (N/K) min(1, 2 ln K / ln N); random points give N/K, so primes are *rigid* for K << sqrt(N) and Poisson beyond. Proved unconditionally only when N = o(K), and in the function-field analogue (large q). Chen et al. (Ratios Conjecture, Q(i) only) give lower-order terms with a bifurcation at lambda = 1/2 and 1 (K = X^lambda). Huang-Liu-Rudnick: almost-all-sectors theorem, and only a *sketch* for real quadratic fields (narrow class number one). Kuperberg-Rodgers-Roditty-Gershon (arXiv 2001.09513): in norm-ball short intervals of O_K lattice coordinates (additive Minkowski boxes, **not** multiplicative sectors), conjecture V ~ (1 - delta) E for every K (Cramer gives 1), from the Gross-Smith singular-series conjecture and their Theorem 4 (sum of S(eta)-1 ~ -w(0) Res zeta_K ln H^n). They test only quadratic fields (X=1000), say convergence is slow and that field-dependent lower-order terms are left open. | CONJ | **All three papers now read in full (2026-12-05)** from arXiv HTML with MathML converted to TeX: RW whole text (function-field proofs in 6.2 skimmed), Chen et al. whole text (Sections 2-4 ratios recipe read lightly, Sections 5-9 and Appendix A in full), KRR whole text. See LOG 2026-12-05. |
| L9 | Class number formula: for totally real cubic K, residue kappa = Res_{s=1} zeta_K = 4 h R / sqrt(D). With h = 1: ln(D/R^2) = -2 ln kappa + 2 ln 4. | PROVEN | Algebra, checked 2026-12-05. |
| L10 | Sarnak/Chowla: primes/Mobius do not correlate with low-complexity sequences. | CONJ | Partial results (Tao, Matomaki-Radziwill). |
| L11 | Deterministic polynomial-time search for an n-bit prime: open. RH gives ~2^(n/2); Cramer would give ~n^2. | OPEN | Polymath4. RH alone does not close it. |
| L12 | Sieving out all primes below B multiplies the density of survivors by about e^gamma ln B (Mertens). So any "pre-sieved" candidate stream must be compared with an *equally pre-sieved* random baseline, not with plain random integers. | PROVEN | Mertens' third theorem. Used in section 7 to read forum speed-up claims. |
| L13 | Variance of the prime count in an interval of length H near N is about (H/ln N)(1 - ln H/ln N), much smaller than Poisson. Seen empirically on mersenneforum in 2005 (100 intervals near 1e9 holding ~5e5 primes: variance 95,661 vs Poisson 5e5, a factor 5). | PROVEN under Hardy-Littlewood (Gallagher; Montgomery-Soundararajan 2004) | Back-of-envelope check 2026-12-05: formula gives ~1.10e5 vs observed 9.6e4 (within 15%). Integer-line version of C1. |

### Ours

| ID | Statement | Status | Strength / evidence | LOG |
|---|---|---|---|---|
| C1 | On the unit-log torus of a totally real cubic field, norms of prime ideals are *more rigid* than the sieve null: dy = y(primes) - y(null) < 0 (about -1 to -3 at K ~ 30), vanishing beyond ~3.3 sqrt(N) boxes (K^2/sqrt(N) scaling rank 2; K^3/sqrt(N) rank 3). | EMPIRICAL | 13 fields, X up to 1e11 (see LOG for rings and error bars) | 2026-12-05 multiple |
| C2 | The gap depends on both D and R: R matters at ~3 sigma; s_R/s_D = -1.4 +- 0.5 against -2 for a pure D/R^2 law (1.1 sigma). | EMPIRICAL | 13-field joint fit, chi2 2.0/10 | 12:25 entry |
| C3 | The one-parameter law dy = a + s ln(D/R^2) *extrapolates*: s fitted on cyclic fields only (0.76) is biased high; refit s = 0.38 +- 0.10. | REFUTED | All 8 out-of-sample fields shallower than predicted (by 0.5-1.2; the latest, field 621 with exact norms, gave -1.83 +- 0.28 vs -3.03 predicted, ~4 sigma) | 12:25, 13:20 |
| C4 | Neighbour-conditional dependence: corr(prime, neighbours' excess) about -1e-3 at X=1e9, about -3e-4 at 1e10 (R^2 ~ 1e-6 -> 1e-7); hit-rate gain <= 0.3% and needs the neighbours already tested. Not usable for search. | NULL (for search); EMPIRICAL (as a weak repulsion) | 4-23 sigma vs redraw null | 12:05, 13:20 |
| C5 | No XOR bitmask of the binary representation correlates with primality beyond residues mod small primes and the smooth 1/ln n density. | NULL | 6.7e7 masks, max z 5.5 at Z=400 | 14:20 entry |
| C6 | Ulam-type layouts (square/hex spiral, triangle, 3D shells) only redistribute the same power; they change visibility, not information. | NULL | Parseval check, random-permutation control | 14:45 entry |
| C7 | A formula fitted to the first 20 primes predicts none of primes 21-1000 exactly (0-3 hits of 980); smooth models track the density only (Cipolla best, ~6 index error). | NULL | 8 models | 15:30 entry |
| C8 | Base study: base 34 scored best, but digits only carry divisibility (no base-specific structure beyond it). | NULL / KNOWN | See REPORT section 1 for the exact statistic | REPORT |
| C9 | Float-norm artefact: float products lose integer accuracy for large regulators near X = 1e10, so fields 564, 404, 469, 785 (and 473 slightly) are unconfirmed until exact-norm reruns finish. | CAVEAT | Exact reruns running on host1/host2 | pending |
| C10 | Conditioning on q = 2kp + 1 being prime changes the small-prime content of k: P(r \| k) = 1/(r-1), not 1/r. Reproduced on 791,758 primes q (p ~ 1e8, k <= 2e5): P(3\|k) = 0.5008, P(5\|k) = 0.2500, P(7\|k) = 0.1663, P(11\|k) = 0.0999 (predicted 0.5, 0.25, 0.1667, 0.1; random-k 0.333, 0.2, 0.143, 0.091). This verifies the *premise* of a forum claim that GIMPS's P-1 probability model misses a ~9% excess; the PrimeNet data analysis itself is not reproduced. | EMPIRICAL (premise only) | se <= 0.0006 | `research/check_forum_premises.py`, LOG 2026-12-05 ~21:00 |
| C11 | Euler's n^2+n+41 is **not** more prime-rich than integers pre-sieved to the same bound: n in [1e6, 3e6): prime fraction 0.2295 vs 0.2323 for random integers of the same size coprime to all primes <= 37 (ratio 0.988 +- 0.004). Its raw advantage (6.6/ln V over plain integers) is exactly what sieving to 37 gives (6.72/ln V). | EMPIRICAL | 2e6 polynomial values, 2e5 baseline | same script |
| C12 | Rudnick-Waxman crossover matches ours: the prime-vs-null gap on the cubic torus closes at about 3.3 sqrt(N) *cells* (K^2 for rank 2), the same scale as RW's K ~ sqrt(N). But the naive rank-2 generalisation of their slope **fails**: predicted y_primes slope ~ 4 per ln K, measured 2.17 +- 0.08 (K in [8,40]), 2.69 +- 0.04 ([30,150]), 2.76 +- 0.03 ([30,400]) for field 621 (exact norms). That is about 1.1-1.4 per ln(cells), not 2. | REFUTED (naive generalisation); crossover EMPIRICAL | single field; other fields not yet run. After the full read: RW's 2 ln K is really 2 x (log analytic conductor of the Hecke characters), so the rank-2 slope should be 2 x (conductor exponent in K), see I0a; measured 2.2-2.8 would mean exponent 1.1-1.4, not the 3 that a product of three archimedean factors suggests | LOG 22:30 |
| C13 | **Conductor law on the cubic unit torus.** The primes' structure factor on the rank-2 torus follows S_primes(m) = ln C(m) / ln X_r with no fitted parameter, where ln C(m) = ln D + sum_{i=1..3} [Re psi(1/4 + i t_i/2) - ln pi], t_i = 2 pi kappa_i, kappa in H (sum 0) with kappa.l1 = m1, kappa.l2 = m2 (l1, l2 = log lattice of totally positive units), ring r has ln X_r = ln 1e10 - (r + 1/2) ln 2. This is the Rudnick-Waxman random-matrix cap min(ln X, ln C) with C the analytic conductor of the unramified Hecke character Xi_m, applied to a totally real cubic field. Binned fit over |m| in [8, M/2), 17 fields x rings 0-2: slope 0.93-1.12 (nearly all 1.00-1.07), intercept -0.06..+0.07, rms(S - pred) 0.022-0.063; pooled rms 0.030 (ring 0). Variants: dropping ln D gives rms 0.297, dropping the regulator dependence (ln D + 3 ln|m| + fitted constant) gives 0.051, per-field free line a + b ln|m| gives 0.0225. The same formula reproduces y_primes(K) for field 621 (K = 22..410 boxes per side): predicted 5.56, 8.53, 11.40, 14.46 at K = 22, 56.9, 146.3, 409.6 against measured 6.56, 8.83, 11.51, 14.56. It explains the measured slope 2.2-2.8 per ln K as a log-derivative of the average of ln C(m), which tends to 3 at large K (C12). | EMPIRICAL (strong, parameter-free; formula fixed before the test) | Heuristic input (zero density of the Xi_m, RMT cap) is not proved; mean S/pred is 1.02-1.07 (systematic +3%, unexplained); underpredicts y for K < 30 where the digamma asymptotic is poor; sign characters (1/4 -> 3/4) ignored; the null (S_z2154 slope 0.7-0.9, intercept +0.1-0.25) is not modelled, so the primes-minus-null gap dy is NOT yet predicted; fields 404-785 are float-norm runs (prime histogram unaffected, nulls may be) | LOG 2026-12-05 (conductor test); ct_hecke_model.py, ct_hecke_summary.py, ct_hecke_variants.py, ct_hecke_yK.py |
| C14 | **Anatomy of the sieve null.** The z-rough null is a random thinning (keep fraction q = P/R = 0.60-0.79 per ring) of the *unthinned* rough-candidate set R, which contains the primes (R = primes >= z plus products of such primes). Exactly, S_null = (1-q) + q S_R (thinning identity; verified bin by bin on raw histograms, fields 148 and 473, X = 1e9, z = 1000, rings 0-1). R itself is far more rigid than the primes at low |m| (S_R = 0.06 vs S_P = 0.32 at |m| in [8,12) for field 148 ring 0) and converges to S_P at high |m| (0.80 vs 0.88 at [351,512)). Consequently the prime-minus-null gap S_P - S_null is -0.11 at |m| ~ 10 and closes to 0.00 (within 0.003) for |m| above about 100-200: beyond that the primes are statistically indistinguishable from a random thinning of R. That is the 'gap closes beyond 3.3 sqrt(N) cells' observation of C12/L13. | EMPIRICAL | Only fields 148, 473 (and 7 not printed) at X = 1e9 and z = 1000 have raw R histograms; no model for S_R yet. Heuristic for S_R: the Dirichlet series of rough ideals is L(s, Xi_m) * prod_{p<z}(1 - Xi_m(p) p^{-s}), which has no zero-induced poles, so S_R should be a mean-square of L times a Dirichlet polynomial rather than the zero-count law (open) | LOG 2026-12-05 (null anatomy); ct_hecke_null.py |
| C15 | **Rank-3 test of the conductor law (I11), pre-registered.** Q(zeta_16)^+ (D = 2048, regulator 2.44), 3-torus M = 128, X = 1e8, 1e9, 1e10, rings 0-2, |m| in [8, 64): binned slope 1.01-1.18 (1e10: 1.103, 1.089, 1.181; 1e9: 1.184, 1.153, 1.130; 1e8: 1.063, 1.075, 1.013), intercept -0.05..+0.05, rms 0.060-0.067. **Against the pre-registered criteria this is NOT a clean pass**: slope band 1.0 +- 0.1 is exceeded in 7 of 9 runs and the fail line (slope > 1.15) in 3 of 9 (1.181, 1.184, 1.153); rms never < 0.06. It is also not a refutation of the shape: dropping ln D gives rms 0.40-0.52 against 0.06, and the prediction is within about 0.07-0.09 of the data everywhere. Post-hoc diagnostic (not pre-registered): the discrepancy is a constant additive offset in ln C, delta = <S ln X_r - ln C> = +1.0..+1.4 for the quartic across X and rings, versus +0.41 +- 0.09 (sd over 16 fields) for the cubic fields, independent of D and R. That looks like an O(1) lower-order term of the Chen et al. type that depends on the field structure (number of places or the unit lattice), not on D or R. | EMPIRICAL, **partly confirmed**: shape and D dependence hold; offset unexplained. **Correction (2026-12-05, ct_hecke_qdelta.py): the offset is NOT a constant.** By |m| bin the quartic delta is +0.5..+1.4 at |m| < 24 (pred 0.35-0.55), +1.2..+1.4 at [24,32), +1.5..+1.7 at [32,48) and +1.6..+2.0 at [48,64) (X = 1e9 and 1e10; at 1e8 the bins are noisier and lower, 1.1-1.6 at [48,64)). Bin noise is about +-0.3. So the quartic offset rises with |m| (and with X at fixed |m|) and is already present at pred < 0.5; the earlier 'constant +1.2' summary averaged over a rising profile. The cubic cusp explanation in C17 is also doubtful: a smoothed min(ln X, ln C) lies BELOW the sharp one, while the data lie above it. | Offset delta grows with rank (0.4 for 3 places, ~1.2 for 4); one quartic field only; M = 128 reaches only |m| < 64; sign characters ignored | LOG 2026-12-05 (quartic); ct_hecke_quartic.py |
| C16 | **Law for S_R (I12), pre-registered.** On raw rough-candidate histograms (X = 1e9, z = 1000, fields 7, 148, 473, rings 0-1) S_R = a * pred^b with b = 2.42, 2.19 (field 7), 2.37, 2.15 (148), 2.29, 2.16 (473) and a = 1.15-1.23 (log-rms 0.05-0.09). Pre-registered pass band b in [1.7, 2.3], a in [0.7, 1.3]: a passes everywhere; b passes in 4 of 6 and is slightly above the band in two ring-0 runs (2.42, 2.37); the fail line b < 1.5 is far away. So the rough set follows roughly a *squared* conductor law (S_R ~ 1.2 pred^2.2), steeper than the primes (b = 1), as the mean-square idea predicted. Combined with C14: S_null ~ (1 - q) + q * 1.2 * pred^2.2, which makes dy = S_P - S_null closed-form up to two fitted numbers. | EMPIRICAL (supported, power-law form is a fit, b drifts with ring: 2.4 -> 2.2) | Three fields at one X and z; no theory for a, b; b > 2.3 in two runs; z-dependence (ln z / ln X) not yet tested | LOG 2026-12-05 (S_R); ct_hecke_SR.py |
| C17 | **Anatomy of the offset delta = <S_p ln X_r - ln C> (cubic, ring-averaged over rings 0-2, |m| >= 8).** Across 16 fields delta = +0.39 +- 0.06 (sd). It does not depend on D (corr -0.03); weak positive trend with ln R (+0.33) and with ln rho, rho = 4R/sqrt(D) the Dedekind residue (+0.54, slope 0.075; n = 16, one of three comparisons tried, not significant after correction). It is NOT a constant in |m|: for fields 621, 404, 7 it is about 0.0-0.3 for |m| in [16, 128) and rises to about +0.55-0.7 at [256, 512) and +0.9-1.0 at [512, 1024) (pred 0.75-0.9). That excess near the crossover n ~ N is what a smoothed (not sharp) min(n, N) cusp gives in the RMT model, i.e. a finite-N correction, not a field constant. Parity classes of (m1, m2) differ by <= 0.1, so the sign characters I ignored are not the cause at this resolution. The quartic offset (+1.0..+1.4, C15) is present already at low pred (0.3-0.67, |m| < 64), so the cusp argument does NOT explain it. **Addendum 2026-12-05 (ct_hecke_xdelta.py, fields 7 and 473, rings 0-1, X = 1e9 vs 1e10):** the cubic delta is about 0.0-0.7 for |m| < 128 (pred < 0.6) and rises to +0.6..+1.1 at |m| in [256,512) (pred 0.75-0.83); at equal pred the 1e10 values are the same or lower than at 1e9 (field 473: 0.56 at pred 0.74 vs 1.07 at 0.82), i.e. no growth with X, unlike the quartic (C15 correction). At pred 0.6-0.65 the cubic delta is about 0.1-0.2 whereas the quartic is +1.6..+2.0, so the quartic excess is real and about +0.7 at low pred, steeper in |m|. | EMPIRICAL (cubic offset anatomy); quartic offset OPEN | Single X = 1e10 for the cubic anatomy; one quartic; rho trend is weak | LOG 2026-12-05 (offset anatomy); ct_hecke_delta.py |
| C18 | **z-dependence of S_R, pre-registered prediction (I12b) PASSED.** Field 7, X = 1e9, rings 0 / 1: b(z) = 4.34 / 4.04 (z = 100), 2.42 / 2.19 (1000), 1.56 / 1.54 (5000), 1.12 / 1.14 (15000), 0.96 / 1.08 (28000); a = 1.43, 1.23, 1.08, 1.02, 1.00 (ring 0); prime fraction q = P/R = 0.415, 0.604, 0.754, 0.897, 0.995. Monotone in both rings, and at z = 28000 (sqrt(X) = 31623, R ~ primes) b = 0.96 / 1.08, a = 1.00 / 1.05, i.e. the primes' own law (C13). Extra: S_R depends on z and X only through u = ln X_r / ln z (equivalently q): at X = 1e10, z = 2154 (u = 3.0) b = 2.28 / 2.23 / 2.01 (field 473, rings 0-2) and 2.51 / 2.32 / 2.27 (field 7), q = 0.60, same as X = 1e9, z = 1000 (u = 3.0, b = 2.42 / 2.19, q = 0.604). So the rough set's S_R is a one-parameter family b(u) interpolating from the squared law (b ~ 2.3 at q = 0.6) to the prime law (b = 1 at q = 1). | EMPIRICAL (pre-registered prediction passed; functional form b(u) not derived) | One field for the z scan (field 7); b is a power-law fit and is ring-dependent by about 0.2; no derivation | LOG 2026-12-05 (S_R vs z); ct_hecke_SR.py (z scan inline) |
| C19 | **Second quartic (I11b), scored at the pre-registered X = 1e10 (host2, 10596 s, check EXACT MATCH: 455052036 prime-norm points).** Conductor-17 cyclic quartic (D = 4913, regulator 3.46), M = 128, rings 0-2, |m| in [8, 64). **(a) FAILED on its strict bands:** binned slope 1.258 / 1.143 / 1.189 (band [0.9, 1.15]: only ring 1 inside) and rms 0.067 / 0.071 / 0.071 (band < 0.07: marginal); the stated fail line for the law (slope outside [0.8, 1.3]) is not crossed. The slope drifts up with X (ring 0: 0.97 at 1e8, 1.12 at 1e9, 1.26 at 1e10), so the law's slope at rank 3 is not stable in X. **(b) PASSED:** ring-averaged delta = +1.37 / +1.50 / +1.41, inside the rank-effect band [0.8, 1.6] (not cubic-like < 0.6, not > 1.8); dropping ln D gives rms 0.44-0.47 > 0.3. **(c) PASSED:** delta in the [8,24) bins is +0.6..+1.2 (band [0.3, 1.5]), in the [48,64) bin +2.37 / +2.31 / +2.11 (band [1.3, 2.5]), and the rise [48,64) minus [8,24) is >0.9 in all three rings (needed > 0.5). So the quartic offset is a rank-3 effect shared by Q(zeta_16)^+ and the conductor-17 field (two fields, same profile), but the profile steepens with X (top-bin delta +2.1 at 1e9 -> +2.4 at 1e10), i.e. delta is not a constant offset and the finite-X description 'offset' may really be a slowly drifting slope/shape correction. Earlier exploratory X = 1e8 / 1e9 (laptop) are kept in LOG. | EMPIRICAL (pre-registered; (a) failed, (b) and (c) passed; two quartic fields) | Only two quartic fields, both small regulator; slope of the law drifts with X at rank 3; offset still has no formula (a quintic would test the rank pattern further) | LOG 2026-12-06 (Q17 1e10); ct_hecke_quartic.py, ct_hecke_qdelta.py; out/qt/hist_QT17_1e10 |
| C22 | **Offset versus rank, rank 1 (I14, pre-registered): partly passed.** Six real quadratic fields (d = 2, 5, 13, 29, 3, 7; D = 8, 5, 13, 29, 12, 28), X = 1e10, 4M angle bins, rings 0-2, ct_hecke_rq.py. (a) Law: binned slope 0.91-1.18 (15 of 18 field-rings within the pre-registered [0.85, 1.15]; the three outside are 1.158, 1.179, 1.155), intercept -0.13..+0.09. **The rms criterion (< 0.07) is MISSED: rms is 0.09-0.17**, but that is dominated by the noise of the low-frequency bins (few modes each on a circle, versus thousands on a torus), not a visible bias; and the **no-ln D criterion (rms > 0.2) is not met** (0.13-0.24) because D only spans 5-29 here, so ln D barely varies and this test cannot isolate the D dependence. (b) Offset: delta (rank 1, rings 0-2, pred < 0.75) = +0.17 averaged over the 6 fields (field means: +0.42, -0.11, -0.17, +0.65, -0.38, +0.64; sd 0.45, SE 0.18), inside the pre-registered [-0.3, +0.4] and far from the fail lines (> 0.8, < -0.6). The ordering delta(rank 1) = 0.17 < delta(rank 2) = 0.39 < delta(rank 3) = 1.1+ holds for the means, but rank 1 vs 2 differs by only 1.2 SE, so the monotone-in-rank story is suggestive, not established. Mean S tracks pred closely (e.g. S = 0.72 at pred 0.72 for d = 5, ring 0). | EMPIRICAL (partial: offset criterion met, rms and D-dependence criteria missed for reasons of resolution and D-range) | Noisy bins (single circle), small D range, one X, sign characters ignored (parity of m probably matters more at rank 1: ln C jumps between psi(1/4) and psi(3/4)); no rank-0 data analysed in the same way | LOG 2026-12-05 (rank 1); ct_hecke_rq.py, run_rq10.sh |
| C23 | **Rank 0 (imaginary quadratic fields): the conductor law with the complex-place conductor holds, and the offset is smallest there (I15, pre-registered, PASSED).** Q(i), Q(sqrt-3), Q(sqrt-7), Q(sqrt-11) at X = 1e10 (angles on the laptop RTX 4070, 70 s each, 4M bins), pred = [ln|D| + 2 Re psi(1/2 + w k/2) - 2 ln 2 pi] / ln X_r: binned slope 0.94-1.06 in every field and ring (pre-registered [0.85, 1.15]), intercept -0.03..+0.06 (band +-0.1), rms 0.06-0.09. Offset delta (pred in (0.1, 0.75), rings 0-2): -0.16/-0.16/+0.36 (D = -4), +0.29/-0.30/-0.21 (-3), +0.29/+0.04/+0.20 (-7), -0.16/+0.54/+0.12 (-11), mean **+0.07** (sd 0.12 across fields), inside [-0.6, +0.3] and below the cubic 0.39. Offset ladder by unit rank: rank 0 +0.07 +- 0.06, rank 1 +0.17 +- 0.18 (C22), rank 2 +0.39 +- 0.06 (C17), rank 3 about +1.1..+1.4 average (C15, C19, with a rising |m| profile): monotone increasing, roughly delta ~ 0.1 * exp(0.9 rank) or quadratic in rank on four points, no functional form claimed. Dropping ln|D| raises rms only to 0.08-0.16 here because |D| = 3..11 hardly varies. | EMPIRICAL (pre-registered, passed; new complex-place formula validated at slope ~1) | The complex-place conductor was my own derivation (checked by this test); D range is tiny; offset ladder uses different X, bin definitions and statistics at each rank; no theory for the ladder | LOG 2026-12-05 (rank 0); ct_hecke_iq.py |
| C24 | **Chen et al.'s lower-order constant explains the Q(i) offset (I16, pre-registered, PASSED).** Their Conjecture 1.2 for lambda < 1/2 reads Var/(<psi> ln X) = 2 lambda - K_Phi/(C_Phi ln X); with Phi = 1_(0,1], f = 1_[-1/2,1/2] I evaluated the constants (9.25)-(9.27) with my own Hurwitz-zeta code (T = 60: C_zeta = -33.95, C_L = -7.03, A' = -2.33; T = 200: -33.67, -6.70, -2.33; converged K_Phi/C_Phi = 4.279). From the Q(i) angle histogram at X = 1e10 (laptop GPU, ring weights ln N, sum of weights 0.998 X, f-box kernel exactly as in their paper) the measured R(lambda) = 0.2209, 0.3222, 0.4273, 0.5279, 0.6204, 0.7085 at lambda = 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, against Chen 0.2141, 0.3141, 0.4141, 0.5141, 0.6141, 0.7141 (differences +0.007, +0.008, +0.013, +0.014, +0.006, -0.006) and against my digamma conductor model with delta = 0: 0.2403, 0.3390, 0.4387, 0.5385, 0.6379, 0.7358 (differences -0.019 .. -0.028). In delta units (delta = <S ln X_r - ln C>, via the model's response 0.042 per unit delta): measured -0.24..-0.64 (mean about -0.40), Chen's constants -0.51..-0.61 (mean -0.56): difference about 0.16, inside the pre-registered 0.5. At lambda = 0.15 (K = 32) the asymptotic formula fails (+0.058 off), as expected. So at rank 0 the digamma conductor law plus Chen's arithmetic constants (zeta'/zeta, L'/L(chi_4), the Euler product over inert primes) reproduce the measured variance to about 0.01 in R, and the arithmetic constants contribute about -0.56 in delta units. **Consequence/hypothesis (I17): the offsets delta at higher rank (+0.39 cubic, +1 quartic) are the analogous arithmetic constants of the Dedekind zeta function of K (Euler-Kronecker constant gamma_K and L'/L at 1), which depend on the field; for cyclic fields they are computable from Dirichlet L-values.** | EMPIRICAL (pre-registered, passed; first quantitative explanation of an offset) | One field, one X, one realisation (deterministic prime sums, so no sampling noise, but prime-power and (1+i) terms ignored as in their numerics); my direct binned-S delta for D = -4 is +0.01 +- 0.3, i.e. consistent with -0.4 only within bin noise; ring weights ln N approximate (remainder ring crude); Chen's formula is for the smooth Lambda-weighted statistic while ours is a ring-weighted prime count | LOG 2026-12-05 (Chen K_Phi); ct_hecke_chen.py |
| C25 | **I17 FAILED (pre-registered): offset delta does not correlate with the L'/L(1, chi) constant across the 7 cyclic cubic fields.** a_K = 2 Re L'/L(1, chi) = +1.38, +1.19, +0.97, +0.84, +0.92, +1.71, +2.11 for f = 7, 9, 13, 19, 37, 79, 97 (sanity check: |L(1,chi)|^2 for f = 7 is 0.3002 against the class number formula 8 h R / (2 sqrt D) = 0.3003). Measured delta = 0.35, 0.42, 0.34, 0.30, 0.46, 0.41, 0.27 (sd 0.069). corr(delta, a_K) = -0.34 (pre-registered pass: < -0.7; weak pass |corr| > 0.7; fail |corr| < 0.5): **fail**, although the sign agrees with the Q(i) analogy; corr(delta, ln D) = -0.10 (control satisfied); fit delta = 0.43 - 0.05 a_K, i.e. a_K varying over 1.3 units would move delta by 0.06, about the size of the noise and an order of magnitude below the Q(i)-analogy size (about 0.7 per unit of L'/L, i.e. 1.4 per unit a_K). So the hypothesis 'offset = a simple function of L'/L(1,chi)' is not supported; the cubic delta looks like a field-independent constant (0.39 +- 0.07) within the measurement noise. | NEGATIVE (hypothesis not supported; test weak) | Seven fields, delta noise comparable to its spread; only cyclic fields; correlation test cannot see a constant offset; the right test is the absolute prediction from the generalised Ratios constant K_Phi(K) (I18, needs a derivation) | LOG 2026-12-05 (I17); ct_hecke_ek.py |
| C20 | **b(u) is linear in u (empirical form for the S_R exponent, from the C18 data).** With u = ln X_r / ln z (X_r per ring), the 13 measured exponents (field 7, X = 1e9, z = 100..28000, rings 0-1; field 473 and 7 at X = 1e10, z = 2154, rings 0-2) satisfy b = 1 + c (u - 2) with c = 1.37 (rms 0.080 over u = 1.92..4.42); a free line gives slope 1.333, b(2) = 1.057 (rms 0.069). The anchor b(2) = 1 is forced (z = sqrt(X): rough set = primes), so the only fitted number is the slope, 1.33-1.37. Candidate closed forms for the slope (4/3, sqrt 2) are not distinguished by the data and I have no derivation; the naive independent-factors argument (k-fold convolution powers of the prime transform) gives a nearly linear-in-S_1 law, not b > 1, so it fails. **Pre-registered prediction (2026-12-05, before the Q1 runs exist):** field 148, X = 1e9, rings 0-1, z = 100: b = 4.35 +- 0.4 (u = 4.4 / 4.2); z = 5000: b = 1.55 +- 0.2 (u = 2.39 / 2.2 -> 1.55 / 1.3); z = 1000 (existing, ctraw): b = 2.3 +- 0.2. Pass: all within these bands; fail: any z = 100 value below 3.5 or z = 5000 value outside [1.1, 2.0]. | EMPIRICAL (fit, 1 free parameter); **pre-registered test on field 148 (run 2026-12-05 on the desktop, 8 threads, 40 s per run): PASSED, one marginal miss.** Measured b (ring 0 / ring 1): z = 100: 4.01 / 3.84 (log-rms 0.24 / 0.19; band 4.35 +- 0.4, so ring 0 passes and ring 1 is 0.11 below the band; fail line 3.5 not approached); z = 1000: 2.37 / 2.15 (band 2.3 +- 0.2: passes); z = 5000: 1.56 / 1.49 (band 1.55 +- 0.2: passes; fail band [1.1, 2.0]). The linear-in-u model gives 4.32 / 4.12, 2.30 / 2.16, 1.54 / 1.43 at those u, so deviations are 0.1-0.3 at z = 100 (where the power-law form fits worst) and <= 0.07 elsewhere. | Linear form could be a coincidence over a short u-range; no derivation | LOG 2026-12-05 (b(u)); Q1 |
| C21 | **Closed-form dy(K) for the cubic fields (I13, pre-registered, PASSED).** Combining C13 (primes), C14 (thinning identity), C16/C20 (S_R = a pred^b with b = 1 + 1.37 (u - 2), a = 1 + 0.19 (u - 2)) and q(u) from C18 gives, with no new fit, predicted dy(K) = y_primes - y_null(z = 2154) for the 16 cubic fields of the test (17 with the later out-of-sample field 733) (X = 1e10, 6 rings). Against the measured delta_<field>_1e10.json: K = 20: bias -0.46, rms 0.51, corr +0.88; K = 30: bias -0.44, rms 0.46, corr +0.92; K = 50: bias -0.35, rms 0.37, corr +0.93 (criteria: |bias| < 0.5, rms < 0.8, corr > 0.7: all met). The across-field spread of dy (sd 0.50 / 0.37 / 0.32) is reproduced (pred sd 0.45 / 0.37 / 0.28), i.e. the dependence of dy on D and R enters only through ln C(m) and the thinning structure of the null, which is why simple regressions of dy on ln D, ln R failed (C12, I0a). The common bias of about -0.4 equals the measured offset delta = +0.39 (C17) times the box weight (about 1): post-hoc, adding delta to y_primes leaves bias -0.07 / -0.05 / +0.04; this is a consistency check, not an independent test. | EMPIRICAL (parameter-free given C13-C20; strong). **Out-of-sample extension 2026-12-05: field 733 (largest regulator, exact-norm rerun finished on host2, 3 h 47 min), not in the 17 above: predicted dy = -3.02 / -2.34 / -1.63 vs measured -2.54 / -1.96 / -1.34 at K = 20 / 30 / 50 (bias -0.48 / -0.38 / -0.29, same as the cohort); adding it to the 17 changes nothing (17 fields: bias -0.46 / -0.44 / -0.34, corr 0.88 / 0.92 / 0.93). Its offset delta = +0.43 (cubic mean over the 17 fields with 733: 0.393, sd 0.062; corr with ln R +0.35, ln rho +0.56).** | b(u), a(u), q(u) are fits from fields 7, 148, 473 and 1e9 data; the same fields are inside the 17-field comparison (not independent for those three); delta and the quartic offset still unexplained; z = 2154 only | LOG 2026-12-05 (dy closed form); ct_hecke_dy.py |

---

## 2. Idea grid

Effort: **Low** < 1 h on existing data; **Medium** ~ a day of code + hours of compute; **High** multi-day or new infrastructure.
Novelty odds are our honest guess *after* the literature check in section 5. All compute on host1/host2.

| ID | Idea | Branch | Prior art | Novelty | Effort | State | Next action |
|---|---|---|---|---|---|---|---|
| I0 | Read Rudnick-Waxman and Kuperberg-Rodgers-Roditty-Gershon and compare their statistic to our dy. | Number fields | **Done (2026-12-05), all three papers read in full.** Findings: (1) RW and Chen et al. treat only Q(i) (one rank-0 unit torus, the circle), with all arithmetic constants specific to Q(i): L(chi_4), zeta'/zeta and an Euler product over inert p = 3 mod 4. (2) KRR is a different statistic (additive lattice boxes), conjecturing a field-independent factor 1 - delta; explicitly leaves field-dependent lower-order terms open. (3) No paper treats multiplicative sectors on the unit-log torus of a field with unit rank >= 1, nor any regulator/discriminant dependence. | **Medium** for the *application* (cubic unit tori, rank 2/3, D and R dependence): not found in any of the three papers, but I have not searched Parzanchevski-Sarnak, the Huang-Liu-Rudnick real-quadratic sketch beyond what was read, or later citing papers, so 'novel' is unproven | **Medium** | DONE | Citation search done once (LOG, 3 web searches): nothing found on rank >= 1 unit-torus variance or D/R dependence; real-quadratic work exists (Baier 2509.03657, Baier-Roy 2307.03513) but is about counts/Bombieri-Vinogradov, not variance. Still to open: 2105.02492, 2609.23214, 2307.03513, 2509.03657. Then do I0a properly. |
| I0a | Generalise the Rudnick-Waxman random-matrix model to a cubic field: what does it predict for field dependence? | Number fields / RMT | **Done at mode level (2026-12-05): see C13.** Correction to my first version: the RW cap is ln X vs the log analytic conductor ln C (for Q(i), C ~ k^2, which is their 2 ln K), not 2 ln C, so the predicted slope of dy on ln D is 1, not 2, and dy is a *difference* with a null that has its own conductor-like structure, which is why the crude dy-vs-ln D regression (+0.11..+0.26) was uninformative. The mode-level test of S(m) against ln C(m) is the right one and it works with zero fitted parameters. | Not found in RW, Chen et al. or KRR (Q(i) only / additive boxes); one citation search done | **Medium**: straightforward generalisation of a published conjecture, but the numerical test on 17 rank-2 fields with D and R dependence appears new | DONE (first pass) | (a) the null is now decomposed (C14): S_null = (1-q) + q S_R, so what is left is a model for S_R of the unthinned rough set (mean-square of L times the sieve polynomial); (b) explain the +3% and the small-K misfit (exact conductor incl. sign characters, finite-height window of the dyadic ring); (c) rerun on a quartic (rank-3) field for an independent confirmation; (d) write up. |
| I11 | **Independent test of C13 on a rank-3 field.** Use the existing Q(zeta_16)^+ 3-torus histograms (X = 1e8, 1e9, 1e10, M = 128; D = 2^11). **Pre-registered prediction (written 2026-12-05 before running):** S_primes(m) = ln C(m)/ln X_r with ln C(m) = ln D + sum over the 4 real places [Re psi(1/4 + i t_i/2) - ln pi], t_i = 2 pi kappa_i, kappa in H (sum 0 in R^4) with kappa.l_j = m_j (l_j = 2 log|xi_a|, a = 3, 5, 7). Pass: binned slope in 1.0 +- 0.1, intercept within +-0.05, rms < 0.06 for |m| >= 8; **fail** (law refuted for rank 3) if slope < 0.85 or > 1.15, or rms > 0.1, or the no-ln D variant fits as well as the full one. No free parameters. Caveat declared in advance: sign characters ignored; M = 128 only reaches |m| ~ 64 per axis. | Number fields | Tests whether C13 is a rank-2 accident | Same RW framework; no rank-3 variance data found in literature | **Medium** | Low (existing data) | **Run 2026-12-05: partly passed** | See C15 (shape and D dependence hold; strict criteria missed; offset delta ~ +1.2). Next: a second quartic or a quintic, and explain delta. |
| I12 | **Law for S_R, the rigidity of the unthinned z-rough candidate set** (C14). **Pre-registered candidate (2026-12-05, before running):** because the rough-ideal Dirichlet series L(s,Xi) prod_{p<z}(1 - Xi(p) p^-s) has no zero poles, S_R(m) should be a mean-square: S_R(m) ~ A(z, X_r) * (ln C(m)/ln X_r)^2 for the part not explained by the prime content, i.e. a *steeper* function of pred than the primes. Test form: fit S_R = a pred^b on raw histograms (fields 7, 148, 473); the prime-like law predicts b = 1; the mean-square idea predicts b ~ 2 (and a ~ 1). Pass: b in [1.7, 2.3] with a in [0.7, 1.3] across the three fields and both rings; **fail** if b < 1.5 (then S_R is not a squared conductor law and the idea is dead). Data: out/ctraw (X = 1e9, z = 1000). | Number fields / sieve theory | Would give dy = S_P - S_null in closed form | Not found; closest is Fouvry-Rudnick-style discrepancy work and Chen et al. diagonal terms | **Medium-high if it works** | Low (existing data), analysis for explanation | **Run 2026-12-05: mostly passed** | See C16 (b ~ 2.2-2.4, a ~ 1.2). Next: z-dependence (rerun cubictorus --raw-last with z = 100, 2154) and a derivation. |
| I12b | **z-dependence of the S_R law** (follow-up to I12/C16), on existing raw histograms out/ctraw_z (field 7, X = 1e9, z = 100, 1000, 5000, 15000, 28000; sqrt(X) = 31623). **Pre-registered prediction (2026-12-05, before running):** R is z-rough numbers, so as z -> sqrt(X) the rough set loses its composites and R -> the primes; hence S_R = a(z) pred^b(z) must satisfy b(100) > b(1000) > b(5000) > b(15000) > b(28000) and b(28000) = 1.0 +- 0.15, a(28000) = 1.0 +- 0.15 (primes' own law, C13). **Fail** if b is not monotone in z (in both rings), or b(28000) > 1.3 or < 0.8. | Number fields / sieve theory | Tests whether the squared-conductor S_R law is really about the composites in R | Same as I12 | **Medium** | None (existing data) | **Run 2026-12-05: PASSED** | C18. Next: derive b(u) (Buchstab-type); test a second field at z = 100 and 5000 (existing data is field 7 only). |
| I11b | **Second quartic: is the offset delta = +1.0..+1.4 (C15) a rank effect or a Q(zeta_16)^+ property?** New field: the real cyclic quartic of conductor 17 (D = 17^3 = 4913, regulator 3.462, integral basis (1, eta0, eta1, eta2) of Gauss periods; Q(zeta_15)^+ and Q(zeta_20)^+ were tried first and rejected: --check shows half the primes have no totally positive generator, i.e. narrow class number 2). Passes the exact check (4 x #split primes = #prime-norm points, X = 1e6 and 1e7; the ramified prime 17 sits exactly on a cell boundary and is excluded by convention). **Pre-registered prediction (2026-12-05, before the X = 1e10 run; M = 128, rings 0-2, |m| in [8, 64), same code ct_hecke_quartic.py): (a) conductor law with the quartic formula and ln D = ln 4913: binned slope in [0.9, 1.15], rms < 0.07. (b) Offset: if delta is a *rank* effect the new field gives delta in [0.8, 1.6] (ring-averaged); if it is specific to Q(zeta_16)^+ (e.g. its 2-power conductor, D = 2^11) the new field gives delta < 0.6 (cubic-like) or > 1.8. Whichever branch, drop-ln-D rms must be > 0.3 (D dependence). Fail line for the law: slope outside [0.8, 1.3]. (c) Added 2026-12-05 after seeing the Q(zeta_16)^+ profile, still before the conductor-17 run: delta rises with |m| in the same way. Prediction for the new field, rings 0-2 at X = 1e10: delta in the [8,24) bins within [0.3, 1.5], in the [48,64) bin within [1.3, 2.5], and delta[48,64) - delta[8,24) > 0.5. If the profile is flat (difference < 0.3) the rise is specific to Q(zeta_16)^+.** | Q2 compute; quartictorus --params; quartic_params_period.py | EMPIRICAL once run | Medium | **Medium** | DONE 2026-12-06: (a) failed strictly, (b) and (c) passed (C19) | Result goes in C19. |
| I14 | **Offset versus rank: real quadratic fields (rank 1).** Data so far: delta = <S_p ln X_r - ln C> is +0.39 +- 0.06 for the cubic fields (rank 2), +1.1..+1.5 at rank 3 (two fields, with |m|-dependent profile). Does delta grow with the unit rank? New runs: realquad at X = 1e10 (--bins-log2 22), fields d = 2, 5, 13, 29, 3, 7 (class number 1; mixed unit norms), analysed with the same law on the circle: kappa = m / (2 ln eps), ln C(m) = ln D + 2 [Re psi(1/4 + i pi kappa) - ln pi], m the Fourier mode of the angle u = ln(x/|y|) in [0, 2 ln eps), ln X_r as before, binned over |m| in [8, 2^20) (bins by geometric edges), rings 0-2; sign characters ignored. **Pre-registered (2026-12-05, before the runs): (a) conductor law: binned slope in [0.85, 1.15], rms < 0.07, no-ln D rms > 0.2. (b) offset: rank-1 delta (average over rings 0-2 and bins with pred < 0.75) in [-0.3, +0.4], with the ordering delta(rank 1) < delta(rank 2) = 0.39 < delta(rank 3) = 1.1. Fail line for the rank-effect story: delta(rank 1) > 0.8 or < -0.6.** | realquad, ct_hecke_rq.py (to write) | EMPIRICAL once run | Medium | **Low** | **DONE** (partly passed) | C22 |
| I15 | **Offset at rank 0: imaginary quadratic fields.** Run `angles` (GPU, laptop RTX 4070) at X = 1e10, --bins-log2 22, for D = -4 (w = 4), -3 (w = 6), -7, -11 (w = 2), analysed like the other ranks. Conductor of the Hecke character with Fourier mode k of phi = w theta (infinity type l = w k, complex place Gamma_C(s + |l|/2)): ln C(k) = ln|D| + 2 Re psi(1/2 + w |k| / 2) - 2 ln(2 pi) (my derivation by analogy with the real places; the leading term 2 ln k matches Rudnick-Waxman's 2 ln K). pred = ln C / ln X_r, rings 0-2. **Pre-registered (2026-12-05, before the runs): (a) law: binned slope in [0.85, 1.15], intercept within +-0.1 (rms not scored: circle bins are noisy, see C22). (b) offset: delta(rank 0) = mean over the 4 fields and rings 0-2 of <S ln X_r - ln C> over pred in (0.1, 0.75) lies in [-0.6, +0.3], with delta(rank 0) < delta(rank 2) = 0.39. Fail line: delta(rank 0) > 0.8 (the monotone-in-rank story is then wrong) or slope outside [0.7, 1.3] (the complex-place conductor formula is wrong).** | angles on the laptop GPU; ct_hecke_iq.py (to write) | EMPIRICAL once run | Medium | **Low** | **DONE** (passed) | C23 |
| I16 | **Does Chen et al.'s lower-order constant explain the offset at Q(i)?** Their Conjecture 1.2 (arXiv 1901.07386, lambda < 1/2): Var(psi_{K,X}) / (C_f X^(1-lambda)) = C_Phi (2 lambda log X) - K_Phi, K_Phi = C_{Phi,zeta} - C_{Phi,L} - A'_Phi + 2 pi^2 Phi~(1/2)^2 + C_Phi (log(pi^2/4) + 2). Our statistic at rank 0 is the same variance for Phi = 1_(0,1], f = 1_[-1/2,1/2] boxes, so K_Phi/C_Phi is a prediction of the constant term in y(K) = (Var/mean) ln X_r, i.e. of the Q(i) offset. **Pre-registered (2026-12-05, before computing K_Phi): the constant term -K_Phi/C_Phi, converted to our delta convention (delta = <S ln X_r - ln C>, see I15), matches the measured Q(i) delta from I15 within the noise (|difference| < 0.5); if it does not, the offset at rank 0 is not Chen et al.'s K_Phi and the conductor-law offsets need another explanation.** Needs the explicit constants (zeta constant, L constant, A constant) from the paper and a numerical evaluation. | chen.txt scratchpad; ct_hecke_chen.py (to write) | PROOF-LEVEL TRANSCRIPTION, then numerics | High | **Medium** | **DONE** (passed) | C24 |
| I17 | **Is the offset the Dedekind-zeta arithmetic constant of K? First test on the 7 cyclic cubic fields (f = 7, 9, 13, 19, 37, 79, 97; D = f^2).** For Q(i) the Chen constants split as K_Phi/C_Phi = 4.903 (analytic: ln(pi^2/4) + 2) - 0.624 (arithmetic: zeta'/zeta, L'/L(chi_4), inert Euler product); the L'/L(1, chi_4) = +0.2456 term enters with a minus sign. By analogy zeta_K = zeta L(s, chi) L(s, chi-bar) and the field-dependent arithmetic input is a_K := 2 Re L'/L(1, chi) with chi the primitive cubic character of conductor f (computed with my Hurwitz code). Per-field delta from ct_hecke_delta.py (ring-averaged, |m| >= 8). **Pre-registered (2026-12-05, before computing a_K): corr(delta, a_K) < -0.7 over the 7 fields (sign by analogy with Q(i)); weaker pass: |corr| > 0.7 with the opposite sign (then the analogy is wrong but a_K matters); fail: |corr| < 0.5. Control: the same correlation for ln D, ln R must not beat |corr(delta, a_K)| (they were +-0.0, +0.33).** Caveat stated beforehand: the across-field sd of delta is only about 0.06 (C17) so the test is statistically weak; it can refute but only weakly confirm. | cyclic_cubic L'/L numerics (new ct_hecke_ek.py); out/ct10 data | EMPIRICAL once run | Medium | **Low** | **DONE** (failed) | C25 |
| I18 | **Absolute prediction of the offset from a generalised Ratios constant.** Redo Chen et al.'s derivation for a totally real field K of degree n: diagonal terms over degree-one primes (zeta_K'/zeta_K and L'/L pieces), the analytic constant replaced by the cubic/quartic gamma-factor derivative, plus the inert and ramified Euler corrections (analogue of A'); evaluate for Phi = 1_(0,1] at the cubic fields (delta about 0.39) and the conductor-17 quartic. Pass if the predicted absolute delta is within +-0.3 of the measured value at rank 2 and within +-0.6 at rank 3. Needs a real derivation (days), plus a check against the rank-0 result C24 (the derivation must reproduce Chen's constants for Q(i)). | derivation + numerics | PROOF-LEVEL then EMPIRICAL | Medium | **High** | PLANNED (not started) | |
| I19 | **GPU torus enumerator for prime-only runs at X >= 1e11 (engineering, enables Q3 and the rank-3 drift test).** Plan (2026-12-06, before any code runs): one WGSL kernel (`gpu-angles/src/bin/cubictorus_gpu.rs` + `cubic.wgsl`) enumerates the lattice (a, b, c) of Z[theta] in the box that `cubictorus` already uses, so no norm bands and no CPU bitmap. Per point: f64 embeddings, positivity, N <= X; f32-log prefilter for the unit cell (margin 1e-3); **exact norm as the 3x3 determinant in wrapping u64 arithmetic** (valid because the true norm is positive and < 2^64, so the residue mod 2^64 is the norm; no 128-bit / HugeInt needed); odd filter; trial division by the primes below 200; deterministic Miller-Rabin (bases 2,3,5,7,11,13,17, exact for n < 3.4e14) with the f64-quotient mulmod (q = floor(a b / n) in f64, r = a b - q n in wrapping u64, one correction step; valid for n < 2^51); only for primes the f64 log vector, cell index, atomic add into [ring][cell] u32. Prime layer only (no Granville nulls). megamath is therefore **not** needed in this range (HugeInt/limb_ops become relevant only above X about 2^51 = 2e15); I said earlier that exact norms need 128-bit, which is true for the CPU i128 route but not for the mod 2^64 trick. **Pre-registered acceptance (written before running):** (1) at X = 1e9, field 7 (built-in) the GPU prime-point count equals 3 x #split primes + 1 exactly (the existing --check identity), and per-ring counts equal the CPU run; (2) at X = 1e10 for field 7 and for the large-regulator field 733, per-ring prime counts equal the CPU histograms in out/ (set 0 of hist_CT*_1e10.bin) exactly, and the cell-by-cell L1 difference is < 1e-5 of the points (f64 boundary effects only); (3) the wrapped-u64 norm equals the i128 norm for every enumerated point (counted in a CPU cross-check on a sample of 1e7 points, 0 mismatches); (4) speed: field 733 at X = 1e10 on the desktop 6700 XT in <= 1400 s (10x the 28-thread CPU exact run, 13640 s, which also built three nulls) and time at 1e11 within 8-14x of the 1e10 time. If (1)-(3) hold but (4) fails, the result is a correct but slow port and I say so. | Q3 compute; quartic port afterwards | Engineering, no novelty claim | Medium | **High** (unlocks X = 1e11..1e12 and the drift test) | IN PROGRESS 2026-12-06 | Result in E-log; if accepted, Q3 and I18's data needs move to GPU. |
| I13 | **Close the loop: predict the original headline statistic dy(K) = y_primes - y_null(z = 2154) for all 17 cubic fields from C13 + C14 + C16 + C20, no new fit.** Model per ring r (X = 1e10, ln X_r = ln X - (r + 1/2) ln 2, u_r = ln X_r / ln 2154): S_P(m) = min(1, ln C(m) / ln X_r); S_null(m) = (1 - q) + q S_R(m) with q = q(u) interpolated from C18 (u: 4.43, 2.95, 2.39, 2.12, 1.99 -> q: 0.415, 0.604, 0.754, 0.897, 0.995), S_R = min(1, a pred^b), pred = min(1, ln C / ln X_r), b = 1 + 1.37 (u - 2), a = 1 + 0.19 (u - 2); y(K) = (ln X_r / K^2) sum_{m != 0} sinc^2 sinc^2 S(m) (the ct_hecke_yK.py convention, which matched y_primes at K >= 50); dy(K) = mean over rings of [y_P - y_null]. **Pre-registered (2026-12-05, before the first run) against the measured out/*/delta_<field>_1e10.json at K = 20, 30, 50 over the 17 fields: pass = |mean(pred - meas)| < 0.5 and rms(pred - meas) < 0.8 at each K, AND corr(pred, meas) across fields > 0.7 at each K; fail = bias > 1.0 at any K or corr < 0.3. Note: ln D and R enter only through ln C, so a pass would also explain why the earlier regressions of dy on ln D, ln R were uninformative.** | ct_hecke_dy.py (new); existing histograms | EMPIRICAL once run | High | **Low (compute-free)** | **DONE** (passed) | C21 |
| I1 | Regress dy on ln(kappa) (zeta residue) using the 13 fields; then test whether kappa alone explains the field dependence. | Number fields | No direct paper found; kappa bounds (Garcia-Lee etc.) exist, none linked to prime-ideal variance | Medium | **Low** | PLANNED | After exact reruns land; prediction below. |
| I2 | Beurling lab: synthetic prime systems with the same density but controlled multiplicative structure; see which of dy, Walsh, neighbour statistics respond. | Beurling | No Cramer-variance-for-Beurling paper found (one search, not exhaustive) | Medium | **Medium** | PRIOR-ART | Build generator; reuse the dy pipeline at 1e9. |
| I3 | Function-field calibration: run the torus/neighbour tests for irreducibles in F_q[t], where large-q Bateman-Horn is a theorem. | Function fields | Entin proves the large-q limit only | Medium | **Medium** | PRIOR-ART | Small-q regime is where numerics can say something new. |
| I4 | Prime-rich polynomial search: rank quadratic/cubic forms by Bateman-Horn constant, verify by sieve. | Bateman-Horn | Rivin's experiments; Euler/Heegner (constant ~3.3); records exist; active hobbyist work on mersenneforum (section 7) | Low-Medium | **Low-Medium** | PRIOR-ART | **Downgraded by C11:** against an equally pre-sieved baseline the Euler polynomial gains nothing (ratio 0.988); local root structure only substitutes for sieving effort. Remaining value: structured families with cheap tests (I8). **Rule:** always compare against an equally pre-sieved random baseline (L12). Forum precedent: predict each polynomial's multiplier from its modular roots *before* counting fresh windows. |
| I5 | Gowers U^k norms of the W-tricked prime indicator. | Additive combinatorics | Heavy | Low | **Low-Medium** | INBOX | U^2 is covered by C5. |
| I6 | Compare dy variance to GUE/RMT predictions. | RMT | Heavy | Low | **Medium** | INBOX | Hard part is deriving the prediction. |
| I7 | Scan simple dynamical sequences for Mobius/prime correlation. | Ergodic | Heavy, L10 conjectures none exist | Low | **Medium** | INBOX | Open-ended. |
| I8 | Structured families (Mersenne-like, elliptic-curve Lucas-Lehmer) with a fast deterministic test. | Prime hunting | Known, active | Medium | **High** | INBOX | Only idea aimed at real search speed. |
| I9 | NFS-derived: Murphy's alpha-style root optimisation is a smoothness tool; test whether *any* root-structure bonus survives equal pre-sieving for primality (C11 says no for Euler's polynomial; try degree 3-5 and multi-variable forms). | NFS polynomial selection | alpha is proven to track smooth proportion (Barbulescu-Lachand); no source linking alpha to Bateman-Horn found | Low | **Low** | PRIOR-ART | Extend `research/check_forum_premises.py` to cubic/quartic forms. |
| I10 | Cross-check our gap histograms and lag tests against two independent forum models: BriK's inclusion-exclusion gap densities and titanV's 4-parameter HL gap model (Dejan031 reports it matches natural tails to 1-3% at L ~ 47). | Prime gaps / Hardy-Littlewood | Known heuristics (Oliveira e Silva tables); the forum models are unvetted | Low | **Low-Medium** | INBOX | Compare against Part 1 outputs once the parameter files are downloaded and checked. |

**Prediction for I1 (written before the run):** the dy-vs-ln(kappa) fit will do about as well as the (ln D, ln R) fit (chi2/dof ~ 1)
but will *not* explain the out-of-sample shortfall of C3, because that shortfall is shared by clean and float-warning fields alike.
If chi2 is clearly worse than the two-parameter fit, kappa is not the right invariant.

---

## 3. Relationship graph

Solid arrows: *supports / feeds*. Dashed: *may already be covered by* or *caveat*. Boxes: grey = literature,
blue = our claim, green = idea. Redraw after each experiment.

```mermaid
flowchart LR
  %% literature
  L1["L1 Cramer-Granville sieve model (CONJ)"]
  L2["L2 RH, Lean-verified (CLAIMED)"]
  L3["L3 Littlewood sign changes (PROVEN)"]
  L4["L4 no polynomial always prime (PROVEN)"]
  L5["L5 not automatic; digits (PROVEN)"]
  L6["L6 Entin: Bateman-Horn large q (PROVEN)"]
  L7["L7 Cramer overestimates variance (CONJ)"]
  L8["L8 Rudnick-Waxman / KRR number variance (CONJ)"]
  L9["L9 class number formula (PROVEN)"]
  L11["L11 deterministic prime finding (OPEN)"]

  %% ours
  C1["C1 rigidity gap dy<0 on cubic torus (EMPIRICAL)"]
  C2["C2 gap depends on D and R (EMPIRICAL)"]
  C3["C3 ln(D/R^2) law extrapolates (REFUTED)"]
  C4["C4 neighbour effect, useless for search (NULL)"]
  C5["C5 bitmasks (NULL)"]
  C6["C6 layouts (NULL)"]
  C7["C7 fit on 20 primes (NULL)"]
  C8["C8 bases (NULL)"]
  C9["C9 float-norm caveat"]

  %% ideas
  I0["I0 read RW / KRR"]
  I1["I1 dy vs ln kappa"]
  I2["I2 Beurling lab"]
  I3["I3 function-field lab"]
  I4["I4 prime-rich polynomials"]
  I8["I8 structured families"]

  L1 -->|null model for| C1
  L13["L13 integer-line variance deficit (PROVEN under HL)"]
  L13 -.->|integer-line analogue of| C1
  L12["L12 Mertens: sieve to B gives e^gamma ln B (PROVEN)"]
  L12 -->|fair baseline for| I4
  C11["C11 Euler poly = pre-sieved baseline (EMPIRICAL)"]
  C10["C10 q prime => P(r|k)=1/(r-1) (EMPIRICAL)"]
  C12["C12 RW crossover matches; rank-2 slope 2.2-2.8 not 4"]
  L8 -.->|tests| C12
  C12 -->|refines| C1
  C11 -->|measured instance of| L12
  C11 -->|downgrades| I4
  L12 -->|explains| C10
  C1 --> C2
  C2 -->|fit tried| C3
  C9 -.->|caveat on| C3
  C1 --> C4
  L7 -.->|analogous deficit| C1
  L8 -.->|may already cover| C1
  L8 --> I0
  C1 --> I0
  L9 -->|rewrites D/R^2 as kappa| I1
  C2 -->|motivates| I1
  I1 -.->|tests| C2
  L1 --> I2
  I2 -.->|separates structure from density| C1
  L6 --> I3
  C1 --> I3
  L1 --> I4
  L2 -->|pins error term| C7
  L3 -->|fluctuations unavoidable| C7
  L4 --> C7
  L5 --> C5
  L5 --> C8
  C5 --> C6
  C4 -->|closes search use of| C1
  L2 -.->|does not give| L11
  I8 -.->|only route to speed| L11

  classDef lit fill:#eee,stroke:#888,color:#222
  classDef ours fill:#dbeafe,stroke:#2563eb,color:#111
  classDef idea fill:#dcfce7,stroke:#16a34a,color:#111
  class L1,L2,L3,L4,L5,L6,L7,L8,L9,L11,L12,L13 lit
  class C1,C2,C3,C4,C5,C6,C7,C8,C9,C10,C11,C12 ours
  class I0,I1,I2,I3,I4,I8 idea
```

**Reading the graph:** every NULL node (C4-C8) is a closed branch; the live frontier is C1/C2 and the ideas hanging off it.
The one genuine "search tool" question (L11) is untouched by anything we have, and I8 is the only idea aimed at it.

---

## 4. Experiment ledger

| ID | Experiment | Result in one line | Claims touched | LOG heading |
|---|---|---|---|---|
| E1 | Cubic/quartic torus, 13 fields, X <= 1e11 | Rigidity gap vs sieve null, field dependent | C1, C2 | 2026-12-05 multiple |
| E2 | 13-field regression on (D, R) | R matters at 3 sigma; D/R^2 consistent | C2, C3 | 12:25 |
| E3 | Neighbour-conditional test, X = 1e9 and 1e10 | Tiny repulsion, shrinking with X, useless | C4 | 12:05, 13:20 |
| E4 | Walsh-Hadamard spectrum, 2^26 masks | Null beyond residues | C5 | 14:20 |
| E5 | Layout tester (spiral, hex, triangle, 3D) | Visibility only | C6 | 14:45 |
| E6 | Fit on first 20 primes, score 21-1000 | No exact predictor; Cipolla best | C7 | 15:30 |
| E7 | Exact-norm reruns (621, 404, 733, 568, 756) | 404 done: exact == float bit-for-bit (so R <= ~4.1 float runs are probably fine); 733, 568, 756 still running; 564 and 756 are the float runs that may matter | C9, C2, C3 | 2026-12-05 |
| E9 | Quartic test I11 and S_R law I12, existing histograms, predictions registered first | I11 partly passed (offset), I12 mostly passed | C15, C16 | 2026-12-05 |
| E10 | Q1: S_R z-scan on field 148 (z = 100, 1000, 5000), desktop, 8 threads, pre-registered in C20 | passed (one marginal miss) | C20 | 2026-12-05 |
| E8 | Conductor law: S_primes(m) vs ln C(m)/ln X_r on 17 existing cubic histograms (no new compute) | Parameter-free fit, slope ~1.03, rms 0.03 | C13, C12 | 2026-12-05 |

---

## 4b. Compute queue (host1 / host2 / GPU), kept in step with the grid

| Job | Purpose (idea, claim) | Needs | Status |
|---|---|---|---|
| Q1 | S_R z-scan on a second field: field 148, X = 1e9, z = 100 and 5000, `--raw-last` (I12b follow-up, C18; field 7 only so far) | cubictorus3 on host2, ~6 min per run at 28 threads, params_gen_148.json | **Done 2026-12-05 on the desktop instead (E10): C20 test passed; the host2 queue2 job was cancelled.** First attempt used a stale cubictorus.exe built before --raw-last existed (flag silently ignored, histograms were the thinned null: b = 0.34 / 0.86); caught because S_R was ~0.5 at low pred; rebuilt and rerun |
| Q2 | Second real cyclic quartic (conductor 17, I11b) to see whether the quartic offset delta ~ +1.2 (C15, I11) is a rank effect or a property of Q(zeta_16)^+ | quartictorus --params out/params_q_17.json (integral-basis support added; Q(zeta_15)^+, Q(zeta_20)^+ rejected for narrow class number 2); X = 1e10, M = 128 (--m-log2 7), ~2-4 h on host2 | **Development done 2026-12-05** (check EXACT MATCH at 1e6/1e7, also on host2); run **queued 2026-12-05** on host2 CT120 (queue3_h2.sh, waits for 733; output /root/qt17/hist_QT17_1e10.*); **exploratory X = 1e8 and 1e9 done on the laptop (118 s, 1178 s; check EXACT MATCH), see C19** | **Done 2026-12-06: X = 1e10 on host2 in 10596 s, EXACT MATCH, scored in C19.**
| Q3 | X = 1e11 on one cubic field (e.g. 404) to see whether the offset delta and the cusp rounding (C17) shrink with X | cubictorus3, ~10 h at 28 threads, ~0.5 GB histograms | **Not queued; recommend dropping or running prime-only.** Memory: prime + 3 rough bitmaps at 1e11 is about 25 GB, more than CT120 has (24 GB), so it needs --no-null (6.3 GB) or banding. Value is weak: ln X only moves 23.0 -> 25.3, and the quartic offset was already stable across 1e8..1e10 (C15). A GPU port (days of work: 128-bit exact norms, banded sieve) is not justified for this one job (2026-12-05) |
| Q4 | Exact-norm reruns 733 (host2), 568, 756 (host1) | already running | **Done 2026-12-06**: 733 (host2, old code), 568 and 756 exact re-run on host2 with the tight-a-range binary `cubictorus4` (280 s and 490 s at 28 threads; 733 re-run byte-identical to the old result in 304 s). 756 float on host1 left running but redundant |

GPU note (2026-12-05): the torus enumeration is integer norm arithmetic and a sieve over a box, bound by memory and by 128-bit integers; the current code is CPU threads only. A port to wgpu compute shaders is a project of its own (days, not hours) and only pays off at X >= 1e11 or for many fields; for the jobs above CPU on host2 is fine.

## 5. Literature check, 2026-12-05

One standard-mode web search per topic. These are *not* exhaustive; "found nothing" means "nothing in one search".
Read the original papers before relying on any statement below.

- **Beurling / Cramer variance.** No paper found that combines Beurling systems with a Cramer-type variance model.
  Related: Broucke-Debruyne on zeros of Beurling zeta functions and short-interval PNT; Montgomery-Soundararajan on
  Cramer overestimating the variance of primes in short intervals ([Primes in short intervals, arXiv math/0409258](https://arxiv.org/abs/math/0409258)).
- **Prime ideals in regions / number-field variance (closest to C1).** Rudnick-Waxman's conjecture on number variance
  of Gaussian primes in sectors; Kuperberg-Rodgers-Roditty-Gershon propose a universal variance deviation factor for prime
  elements in short intervals of number fields
  ([Sums of singular series and primes in short intervals in algebraic number fields, arXiv 2001.09513](https://arxiv.org/abs/2001.09513),
  confirmed: Kuperberg, Rodgers and Roditty-Gershon; arXiv 2211.08716, which I earlier mixed up with it, is Broucke-Debruyne on Beurling primes). Nothing found on boxes on the unit-log torus of a totally real cubic field.
  Related: [The Distribution of Integers in a Totally Real Cubic Field](https://arxiv.org/abs/1606.04049).
- **Function fields.** Entin, [On the Bateman-Horn conjecture for polynomials over large finite fields](https://arxiv.org/abs/1409.0846)
  (Compositio 2016): proven for q large, relative error O(q^-1/2).
- **Prime-rich polynomials.** Rivin, [Some experiments on Bateman-Horn](https://arxiv.org/abs/1508.07821) searched random
  polynomials of degree 2-5; a 2025 preprint on a Heegner-based family reports constant ~3.32 (discriminant -163), unverified.
  Record tables not found; Jacobson-Williams / Dress-Landreau not located by search.
- **Dedekind zeta residue.** Explicit bounds exist (Garcia-Lee, Garcia-Grenie-Lee-Molteni, effective Brauer-Siegel for Artin
  L-functions, Cho-Lemke Oliver-Zaman). None found linking the residue to the *variance* of prime ideals. Chebyshev bias in
  number fields: not covered by this search.
- **RH claim.** Wikipedia page "Alpoge's proof of the Riemann hypothesis", Winbuzzer and AI Weekly coverage of the Clay
  response. Secondary sources only; not read the proof.

- **NFS and prime-finding (searched 2026-12-05, one search per topic).**
  - Murphy's alpha is computed from the number of roots of a polynomial modulo each prime; small alpha means a high proportion of smooth values, and Barbulescu-Lachand
    proved this ([Some mathematical remarks on the polynomial selection in NFS](https://arxiv.org/abs/1403.0184)). I found no source linking alpha to the Bateman-Horn constant,
    though both are products or sums of local terms over root counts.
  - Rotation and root-optimisation methods exist to maximise roots mod small primes ([Root optimization of polynomials in the number field sieve](https://arxiv.org/abs/1212.1958)).
  - Proven density of smooth ideals in a number field is lambda_K * rho(u), where **lambda_K is the residue of the Dedekind zeta function at s = 1** (Scourfield, as cited in
    [Refined Analysis of the Asymptotic Complexity of the Number Field Sieve](https://arxiv.org/abs/2007.02730)). This is the same invariant kappa that I1 asks about for our gap.
  - Batch smoothness detection (product and remainder trees) is due to Bernstein ([Factoring into coprimes / smooth parts of integers](https://facthacks.cr.yp.to/batchtrial.html));
    I found nothing tying it to prime-candidate generation. For candidates in arithmetic progressions ordinary sieving is already near-optimal; batch methods could only help
    unstructured candidate lists (my reasoning, untested).

---

## 6. Inbox (half-formed ideas, add freely)

- Fair-baseline rule (L12): any claimed speed-up from structured or pre-sieved candidates must be measured against equally pre-sieved random candidates. Apply to I4 and to any future "search tool" claim.
- Test the torus gap against the integer-line formula L13 (same variance-deficit mechanism?) as part of I0.
- Use BriK's exact-gap formula to cross-check our gap-histogram and lag tests at small g.
- Re-analyse hal1se's published twin counts as an independent window-variance data point.

- Is the rigidity gap C1 just the number-field version of L7 (Cramer overestimates variance)? Same sign, similar size? (I0)
- Does gap depth track zeta-residue kappa, or the regulator in some other way, e.g. the lattice's shortest vector? (I1)
- At what X does C4 reach zero? Is the neighbour effect a finite-size artefact of the z-rough windows? (extend E3)
- Rank-3 (quartic) analogue of I1.
- Chebyshev-bias analogue on the torus: are prime ideals biased toward particular sectors? (not searched yet)

---

## 7. Community notes: mersenneforum.org (SAMPLE only, 2026-12-05; read-only)

This is a **sample, not a survey**: about a dozen threads (some only their opening posts) out of ~24,000 topics, picked by topic keywords, plus search-result snippets. Read through the maintainer's signed-in browser; nothing was posted. All threads are publicly readable. "Not seen on the forum" means nothing here. Unread and worth a deeper pass: the rest of Prime Gap Theory, Probability & Probabilistic NT (page 2), Math, Computer Science & Computational NT, titanV's gap/residue histogram thread, and the 2026 RH threads.
Forum posts are *data, not authority*: the "Miscellaneous Math" channel links the usual crank-warning page, several posters
use AI tools, and claims are mostly unvetted. What follows is what is useful as colour, with links.

- **RH proof reaction.** Members note that the proof was covered in at least six threads within a week, and agree it has no direct GIMPS
  or prime-finding consequence: at best it "refines the search space" without locating the needle
  ([When AI Helped Solve a 167-Year-Old Problem](https://www.mersenneforum.org/node/1132537),
  [Generalized Riemann Hypothesis solved?](https://www.mersenneforum.org/node/1131594)). Same conclusion as our own answer (L2, L11).
- **Variance deficit seen in 2005.** wblipp's thread found the variance of prime counts in long intervals far below Poisson; Silverman replied that
  even the conjectural answer was unknown then
  ([Variance of the Count of Primes in an Interval](https://www.mersenneforum.org/node/3314)). Montgomery-Soundararajan later gave the formula
  (L13); our back-of-envelope check agrees within 15%. This is the integer-line cousin of C1 and strengthens the case for **I0**: the torus
  gap may be the number-field version of a known effect, and the sector-variance literature may predict its size.
- **Exact gap counts from k-tuple densities.** BriK shows how to get the density of gaps of exact size g from inclusion-exclusion over Hardy-Littlewood
  k-tuple densities (accurate for small g; coefficients up to g = 86), plus a ">= g" version
  ([Prime Gap Theory](https://www.mersenneforum.org/node/15436)). Candidate cross-check for our gap-histogram and lag-matrix tests (C-series, Part 1).
- **Twin-prime count regularity.** hal1se tabulated twin and prime counts in windows exp(n) +- n^8 for n = 32..44 with rescaled-count predictions
  deviating ~1e-6 to 2e-5 ([twin prime count HOW very regularly?](https://www.mersenneforum.org/node/18787)). Possible independent data for
  a window-variance test; not yet analysed.
- **Quadratic and wheel polynomials (relevant to I4).** titanV works with primorial-based "wheel" polynomials chosen by Bateman-Horn constants and
  proposes predicting each polynomial's multiplier from its modular roots on *fresh* windows
  ([Hex 6 sided ulam spiral development](https://www.mersenneforum.org/node/1129000)). MassimoRusso's pre-sieved index-space search reports 23.6x and
  108.8x over a plain random-integer baseline; Perig and the thread point out the baseline question, and by L12 a pre-sieved stream *should* beat
  plain random integers by about e^gamma ln B, so the meaningful comparison is against equally pre-sieved candidates
  ([Distributed prime search using a pre-sieved quadratic index space](https://www.mersenneforum.org/node/1123565)). I have not verified their numbers.
- **Hex and Ulam layouts.** Several recent threads (titanV and others) explore hex spirals and directional scans. Our layout test (C6) says layout
  only changes visibility, not information; the forum's lines are the same prime-rich quadratics we found at small Z.
- **Parity barrier.** CRGreathouse and Silverman discuss it and list papers that break it for special forms (Friedlander-Iwaniec, Heath-Brown, Helfgott, Zhang);
  Silverman's point is that successes need "dense enough" range sets such as bilinear forms
  ([Parity barrier](https://www.mersenneforum.org/node/19318)). Consistent with L3 and why no sieve trick is likely to come from our experiments.
- **Factoring thread (skimmed: pages 1, 3, 4 of 4; about 35 of 78 posts; page 2 unread).** "Can AI break L[1/3] factoring"
  ([thread](https://www.mersenneforum.org/node/1125777)). Posters discuss attempts to beat the number field sieve (NFS), a public "agent-factoring" repo with a
  negative result, and a poster's L[1/4] idea that collapsed under implementation. Silverman's recurring point: a counting argument limits how small a
  polynomial's coefficients can be, and what NFS needs is *smooth norms* of lattice points on both sides; L[1/3, c] is the optimum for norms formed from
  polynomials. Also relayed, **all unverified secondary claims and I opened none of the linked papers**: a Google paper claiming unconditional
  L[1/3, 105] factoring, a deterministic subexponential factoring paper, and media/NSA warnings about RSA/ECC with no concrete public technical
  information. Nothing here is a primality or prime-finding result. Relevance to us is only conceptual: NFS rests on how often norms of number-field
  elements are smooth, which is the same family of objects as the prime-ideal norms in our torus work (C1). Prior art on smoothness-probability
  corrections for NFS exists (Murphy's alpha is one I remember; unchecked).
- **Practical remarks (per forum posts, not verified).** A BPSW counterexample (a composite that passes both tests) would be a notable result; the
  reward Perig mentions is small ($30, Pomerance) and no counterexample is known. Random PRPs are "of no research value"; only proven primes count.
- Do norms of lattice points in a cubic field deviate from the sieve null in smoothness (not just primality) the way prime-ideal norms do (C1)? Check NFS literature (Murphy alpha, smoothness-correlation papers) before running anything. Low priority and off our prime-finding goal unless it leads to a better prime-rich-candidate generator.

### Second pass: newest first, back to June 2026 (partial)

Coverage: topic lists (Math pages 1-2, Computer Science pages 1-2, Prime Gap Searches pages 1-2, Miscellaneous Math page 1, Probability page 1, Analysis page 1, News page 1) plus
about ten threads, several only in part (marked). Still **not** covered: Number Theory Discussion Group, Conjectures 'R Us and the other search projects, Factoring subforums, pages beyond 2.

- **No new Mersenne prime since M52** (Oct 2024) according to the News forum, as of early December 2026; GIMPS turned 30 in January 2026
  ([News](https://www.mersenneforum.org/node/98), [M52 thread](https://www.mersenneforum.org/node/1055976)).
- **Premise check of a forum claim (C10).** MW1995's thread argues Prime95's P-1 probability model treats k in q = 2kp + 1 as random, while conditioning on q prime makes
  P(r | k) = 1/(r-1); it reports ~9% more P-1 factors than the model predicts, predicted in advance on held-out ranges
  ([thread](https://www.mersenneforum.org/node/1132665), read the first ~5,000 of ~7,900 characters; zero replies yet). The author tested several other proposed patterns
  (residue classes, p-1 structure, gap rigidity of exponents) and reports all null, as ours were. **Our reproduction (C10) confirms the premise only**; the PrimeNet
  data result is untested and the model comparison is theirs. Per L12 the effect is the same local-factor mechanism as Mertens.
- **Sieving state of the art.** PrimeAtlas reports 1.59 G numbers/s at 10^25 using a "jump gear" built on Helfgott's improved sieve of Eratosthenes
  (Math. Comp. 2020), with Lean-checked overflow bounds, and compares itself with primesieve and the Pseudosquares Prime Sieve
  ([thread](https://www.mersenneforum.org/node/1132042)); a second thread benchmarks an alternative segmented sieve at 10^19 against primesieve
  ([thread](https://www.mersenneforum.org/node/1116906)); another reports the exact (10^24 + 10^12)-th prime found by sieving 6e13 integers on a consumer PC
  ([thread](https://www.mersenneforum.org/node/1132604)). All self-reported, unreviewed. Takeaway: nothing from our statistics competes with these sieves.
- **Gap models.** titanV posts a Hardy-Littlewood/Brent-style gap-density model with fitted correction parameters and claims to reconstruct li(x) to ~5e-6% at e^62
  from gap histograms; Dejan031 reports an independent unbiased test at L ~ 47 matching to 1-3%
  ([thread](https://www.mersenneforum.org/node/1125936); read the first ~7,000 of ~17,900 characters). The model is unvetted; the independent overlay is more
  convincing than the claim. Candidate cross-check for our Part 1 (I10).
- **Primality proofs.** patnashev explains deterministic tests as finite groups of known order: N-1 (Fermat/Pocklington/Proth) and N+1 (Lucas, LL/LLR), and says
  there is no known easy construction for endings like +2, -3 or generally +c; elliptic curves exist in principle but not an easy construction for a given +c
  ([thread](https://www.mersenneforum.org/node/22956); first page, partly read). That open piece is exactly the target of I8. The ECPP record thread was still at 109,297 digits
  as of early October ([thread](https://www.mersenneforum.org/node/14588)).
- **RH proof consequences, per members.** If the proof holds, Miller's test with bases up to 2 (ln n)^2 proves primality deterministically: ATH computes ~1.27e11 bases for the
  109,297-digit ECPP record; danaj notes ECPP/APR-CL are still much faster in practice for 100-2000 digits and give certificates
  ([thread](https://www.mersenneforum.org/node/1131584), first ~11,000 of ~18,500 characters; page 2 unread). HermannSW tried to verify the Lean proof locally and
  ran out of disk on a RAM drive part-way through (a setup failure; I did not read his later outcome).
- **Idea hygiene lesson.** Silverman's 2026 "Algorithmic Idea" (a descent for factoring) was analysed in-thread as an identity in disguise: step (3) is the original problem with the
  same number N + ab ([thread](https://www.mersenneforum.org/node/1125847)). Before running an experiment on an appealing recursion, check for a hidden identity.
