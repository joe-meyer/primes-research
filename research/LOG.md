# Research log (times Eastern)

- 00:07  Plan written (PLAN.md). Prior-art scan done for: base dependence, ML on primes, gap entropy, visibility graphs,
         arithmetic topology, sieve state of the art. Desktop batch (class number > 1: D=-20,-24,-35,-40) and laptop batch
         (D=-15,-23,-31,-39,-47) running.
- 00:20  W1 base study (4e8-wide window at 1e9): the cheap-test information of base b equals the exact Dirichlet theory
         (obs - theory < 1e-4 bits). With divisibility removed (population free of primes < 97, then < 1e4), all digit-sum
         and popcount features are null; the one outlier (base-10 digit-sum parity, chi2 26) fell to chi2 4.1 with the
         stricter population: leakage through factors of 10^k+-1.
- 00:21  W2 gap info (1e9 prototype): bits about the next gap class from the survivor pattern after sieving to depth z:
         0.55 (z=3), 1.04 (11), 1.83 (100), 3.06 (1e4) of H = 4.6 bits; real primes = Granville model within 0.001 bits.
- 00:25  W0 class number > 1: slope in ln K = 2.02 +- 0.04 (law holds), but kappa + ln Q is lower for h >= 3:
         h=2: 6.31, 6.24; h=3: 5.71, 5.99; h=4: 5.73; h=5: 5.43 (class number 1: 6.27 +- 0.14). Not a window artifact.
         Hypothesis: complex class characters carry a lower constant (by ~1), real ones do not. Test: Z/2xZ/2 (D=-84,-120,
         -132,-195, all real) must show NO drop; cyclic Z/4 (D=-55,-56,-68,-39) must drop ~0.5. Queued on laptop (run_cn2.sh).
- 00:29  PRE-REGISTERED PREDICTIONS (written before the queued fields finish). Constant c = kappa + ln Q; class number 1: 6.23-6.27
         (field sd 0.14, so a prediction is only distinguishable from "no change" by more than ~0.3).
         Models fitted on the first 15 fields: M2 c = c1 - 0.83 (h-r)/h (complex characters only; chi2 12.8/13),
         M4 c = c1 - 0.46 ln(h/r) (chi2 12.1/13), M1 c = c1 - 0.39 ln h (17.3), M3 c = c1 - 0.64 (h-1)/h (21.7), M0 none (52.2).
         r = 2^(t-1) real characters (t = number of distinct primes dividing D); h = class number.
         Predictions (M2 | M4 | M1 | M3), c values (c1 = 6.23):
           Z/2 x Z/2, all characters real:  D=-84, -120, -132, -195 (h=4, r=4):  6.23 | 6.23 | 5.7 | 5.7   <- discriminating
           cyclic Z/4:                      D=-55, -56, -68 (h=4, r=2):          5.81 | 5.91 | 5.7 | 5.7
           h=3:   D=-59, -83:   5.68 | 5.72 | 5.7 | 5.7       h=5: D=-79, -103: 5.57 | 5.49 | 5.5 | 5.6
           h=6:   D=-87, -104:  5.68 | 5.72 | 5.5 | 5.7       (r=2)
           h=7:   D=-71:        5.52 | 5.33 | 5.4 | 5.7       h=8: D=-95: 5.61 | 5.27 | 5.3 | 5.7       h=10: D=-119: 5.57 | 5.17 | 5.1 | 5.7
         Queued: laptop run_cn2.sh (-84 -55 -120 -68 -132 -56 -195 -59 -83 -79 -103 -87), desktop run_cn3 after run_cn (-71 -95 -119 -104).
- 01:05  RESULT of the pre-registered class-group test (24 fields): the "complex characters only" models (M2, M4) are FALSIFIED.
         Z/2 x Z/2 fields (all characters real): D=-84: 5.80+-0.28, -120: 5.71+-0.26, -132: 5.93+-0.36 (mean 5.80+-0.18) vs the
         predicted 6.23 for M2/M4 (2.4 sigma too high) and 5.7 for M1/M3 (consistent). Cyclic Z/4: -55 5.73, -56 5.28, -68 5.47, -39 5.73.
         Best simple model M1: c = 6.27 - 0.42 ln h (chi2 24.8/22 on 24 fields); M2 27.8, M4 30.3, M3 32.0, no effect 93.3.
         Free fit kappa = c0 + x ln|D| + y ln w + z ln h: x = -1.03+-0.05, y = -2.04+-0.18, z = -0.40+-0.07 (chi2 24.4/20): the integer
         exponents of the conductor law (1 and 2) are confirmed, and the class number adds -0.40 ln h. (ln L(1,chi) in place of ln h is
         algebraically the same family but gives non-integer exponents 1.23, 2.44, so h is the natural variable.)
         New PRE-REGISTERED predictions (c = 6.27 - 0.40 ln h, +-0.15 field scatter): h=3 (D=-59,-83): 5.83; h=5 (-79,-103): 5.63;
         h=6 (-87,-104): 5.55; h=7 (-71): 5.49; h=8 (-95): 5.44; h=10 (-119): 5.35; h=4 (-195): 5.72.
- 01:05  Quaternion (Hurwitz/Lipschitz) primes on S^3: tool validated (Monte Carlo vs exact pair sum within 1 sigma, l=4..12); production
         run X=30000 on the laptop (primes, Granville z=100,1000, Poisson).
- 00:37  Gap information (gap_info2) at 1e13 done; see REPORT section 2 (update with the 1e13 numbers).
- 01:25  CORRECTION to the 01:05 entry. Control (h_control.py): the sieve models (same lattices, same reduced counts, no Hecke arithmetic)
         show the same ln h dependence as the primes: at K=1000, coefficient on ln h = 0.37+-0.09 (primes) vs 0.49+-0.12 (z=4642),
         0.38+-0.16 (z=1000), 0.35+-0.19 (z=100); at K=100: 0.33+-0.14 (primes) vs 0.87+-0.14 (z=4642). So c = 6.27 - 0.40 ln h is an
         empirical regularity that is NOT specific to the primes' arithmetic (a finite-density effect of selecting 1/h of the lattice points).
         It does not support a Hecke/class-group interpretation. What survives as arithmetic-specific: the dependence on |D| and w, since the
         primes' coefficients at K=1000 (ln|D| 1.05+-0.07, ln w 2.05+-0.23) are 2-5x the models' (0.19-0.58, 0.53-1.10).
         Lesson: every "law" needs the null model run through the same regression. The complex-only prediction was falsified; the ln h fit is
         shared with the null.
- 01:25  Quaternion X=30000 (first run): S_primes/S_granville(z=1000) = 1.00+-0.04 for l=12..64, but at X=30000 numbers with no factor <= 1000
         ARE primes, so that model is the primes (trivial). z=100 too deep. Re-running at X=60000 with z=10 (u=4.6) and z=39 (u=3.0).
- 01:35  CLEAN FORM of the arithmetic signal (delta_fit.py, 24 fields, h = 1..5): delta(K) = y_primes - y_model(z = 4642), regressed on
         [1, ln|D|, ln w, ln h] (ring-paired SE + 0.15 floor):
           K=30:   mean -3.40; ln|D| +1.39+-0.18, ln w +3.01+-0.48, ln h -0.61+-0.27   (chi2 16.7/20)
           K=300:  mean -1.88; ln|D| +0.80+-0.12, ln w +1.75+-0.32, ln h -0.28+-0.17   (12.8/20)
           K=3000: mean -0.35; ln|D| +0.20+-0.09, ln w +0.53+-0.32, ln h +0.14+-0.12   (9.1/20)
         Primes are more rigid than the matched sieve model by an amount that shrinks with K; the dependence on the field is through the
         conductor combination ln(|D| w^2) (the ln w coefficient is 2.2-2.6 x the ln|D| one at every K) and NOT through the class number
         (ln h coefficient consistent with 0 once the null is subtracted). The earlier "c = 6.27 - 0.40 ln h" is a null-shared effect.
- 01:45  Prior-art recheck for the multi-field conductor dependence: the variance conjecture (Rudnick-Waxman 2017; Chen et al. 2019 refined with the
         Ratios Conjecture; Huang-Liu-Rudnick almost-all-sectors) is stated for Gaussian primes (D = -4) only, plus a function-field analogue; a 2024
         arXiv paper (2412.14792) extends argument equidistribution to general imaginary quadratic fields but not number variance. No numerical or
         theoretical statement for other discriminants found. So the 24-field measurement (dependence on ln(|D| w^2), not on h, after null subtraction)
         appears new, though the analytic-conductor heuristic behind it is standard.
- 02:00  QUATERNION PRIMES on S^3 (quat.rs, quat_bins.py). Validation: Monte Carlo vs exact pair sum within 1 sigma (l = 4..12); at X = 30000 the
         z = 1000 model IS the primes (every n < 3e4 with no factor <= 1000 is prime) and the ratio comes out 0.99+-0.02, 1.04+-0.03, 1.01+-0.02
         (pipeline unbiased). X = 60000 vs matched sieve models (z = 39 -> u = 3; z = 10 -> u = 4.6), averaging S(l)/S_Poisson(l) over
         windows of degrees with populated symmetric harmonic space (S_Poisson >= 1.5; the per-l ratio is heavy-tailed because each l has only
         a few symmetric modes):
            primes / z39:  [12,24) 0.46+-0.18, [24,40) 0.57+-0.31, [40,64) 0.87+-0.21, [64,97) 0.63+-0.06  -> combined 0.63+-0.05
            primes / z10:  0.27, 0.61, 0.50, 0.58 (same direction)
         So prime-norm quaternion shells are ~0.6 as variable as random shells of matched sieve level (about 7 sigma below 1), the GL(2) analogue of the
         Gaussian-angle result. The l dependence (conductor heuristic: (2 ln l + c)/ln X) is not resolved. Prior art: no numerics found for
         Hurwitz/Lipschitz primes on S^3 (Knill's plots; BRS variance conjecture for S^2 lattice points). Running X = 100000, lmax 128, z = 10, 46.
- 02:10  REAL QUADRATIC FIELDS. Prior art: Rudnick-Waxman (arXiv 1903.04005, Sec. 4) only mention the real quadratic analogue briefly; Baier-Roy
         (2024, arXiv 2307.03513) treat equidistribution/short sectors, not variance; arXiv 2207.14053 gives a conjecture with numerics for density
         of hyperbolic angles. No number-variance measurement found. realquad.rs validated EXACT (prime-ideal count == 2 x split primes) for 20 fields.
         Running 20 class-number-1 fields at X=1e10 on the desktop (6 threads, ~4.5 min/field, run_rq_desktop.sh, out/rq/); analysis: rq_analyze.py
         (null-subtracted dy vs ln Q_real, Q_real = D_K (pi/2R)^2). Laptop: cn4 finishing class-group fields; quaternion X=1e5 ~03:05.
- 02:50  Laptop cn4 finished: D=-187,-232,-267,-403,-427 added; final 36-field null-subtracted fit (delta_fit.py): K=30 ln|D| 1.00+-0.11, ln w 2.42+-0.44,
         ln h -0.40+-0.22; K=300 0.59/1.45/-0.11; K=3000 0.16/0.44/+0.15. Same conclusions (conductor |D|w^2, no class number). REPORT 3.3 updated.
         Quaternion X=1e5 done: primes/z46 = 0.34, 0.50, 0.66, 1.04 for l windows 12-24..64-97 (rises toward 1 with l); ln-l slope 5.4+-1.7 (X=1e5),
         0.9+-1.3 (X=6e4) vs conductor-heuristic 2: direction right, slope unresolved. REPORT 3.4 updated.
         Real quadratic: 8 of 20 fields done (d=2..14 at 1e10); first four give slope 1.96-2.07 for primes vs 1.1-1.5 for the null.
- 03:25  REAL QUADRATIC DONE (20 fields, X=1e10; desktop d=2..29, laptop d=33..93, laptop run ~2.6 min/field vs desktop ~5). Primes slope in ln K = 1.985+-0.030,
         null 1.364+-0.035. Null-subtracted dy: ln D_K +1.03+-0.34 (imag: +1.00+-0.11), ln R -1.59+-0.47 (prediction -2.06), K=30; vs ln Q_real slope
         +0.62+-0.21, +0.46+-0.15, -0.01+-0.13 for K=30,300,3000. REPORT 3.4b; figure out/21_real_quadratic_conductor.png.
- 03:50  Real quadratic extended to 30 fields (added d=19,31,43,47,59,67,71,73,89,97 on the laptop, 2-3 min each; regulators to 11.5). Primes slope
         1.953+-0.024, null 1.313+-0.033. K=30: ln D_K +0.86+-0.21, ln R -1.47+-0.29 (ratio -1.7+-0.5, conductor D_K/R^2 predicts -2); vs ln Q_real
         +0.64+-0.13 (K=30), 0.42+-0.09 (K=300), 0.06+-0.08 (K=3000). REPORT 3.4b rewritten. (Earlier log timestamps in this section are approximate.)
- 06:00  Real quadratic at X=1e11 (laptop, 20-50 min/field): d=5,13,43,97. Primes slope 1.90-2.09, dy(K=30) vs ln Q slope 0.91+-0.26 (4 fields); dy per field
         consistent with the 1e10 values. REPORT 3.4b updated. Wrapping up: all queued experiments finished, repo committed.
- 08:30  CUBIC TORUS. cubictorus.rs: Q(zeta7)+ and Q(zeta9)+, totally positive generators in the cell of the unit lattice squared; count of prime-norm points = 3*split+1
         EXACT at 3e6, 1e9, 5e9 (the 1e10 "MISMATCH" was the check using a u32 prime list; fixed to read the bitmap). X=1e10 (desktop, ~8-10 min/field):
         primes slope 2.83+-0.06 / 2.86+-0.02 vs null 2.23 / 2.09; dy(K=30) = -1.55+-0.25 / -1.92+-0.32, vanishing near K^2 ~ 3.3 sqrt(N). Laptop 1e11 runs
         died in the old check (u32 primes_up_to at 1e11) and were relaunched at 08:27. Prior-art search for rank>=2 variance: nothing found. REPORT 3.4c.
- 08:45  Compute fleet: user allowed containers on host1/host2. Created LXC 120 (host2, 16 cores, low priority) and 121 (host1, 7 cores) running generic x86-64 builds of
         cubictorus. cubictorus now takes --params (cyc_cubic_params.py: cyclic cubic fields of prime conductor via Gaussian periods + cyclotomic-unit lattice);
         EXACT count at 3e7 for q = 7, 13, 19, 37, 79, 97 (regulators 0.53, 1.37, 1.95, 3.13, 4.70, 5.17). Running q = 13, 19, 37 (host2) and 97, 79 (host1) at X=1e10,
         laptop Q(zeta7)+/Q(zeta9)+ at 1e11, desktop Q(zeta16)+ quartic (rank 3) at 1e9.
- 09:10  Fourier / diffraction of the rank-2 torus point sets (ct_fourier.py, Q(zeta7)+, Q(zeta9)+, 1e10): no Bragg peaks (max S ~ speckle expectation), strong suppression at
         |m| <~ 100 relative to the sieve model (0.06-0.3 vs 0.25-0.6), hits the null near |m| ~ 100-150. Consistent with the variance results; 1D prime diffraction is also diffuse (arXiv 2406.13687).
- 09:00  Quartic Q(zeta16)+ at 1e9 (desktop, 24 min): count EXACT; dy(primes - z2154) = -2.3+-0.6 (K^3=41), -1.25+-0.17 (621), -0.22+-0.09 (1.7e4), 0 beyond 3e4 boxes.
         My guess ("weak, within -1") was wrong; the 1e8 pre-run used a null (z=2154=X^0.42) that is too deep (almost equals the primes). REPORT 3.4c-bis. Desktop now runs cubic q=79 at 1e10.
- 09:35  Rank-2 conductor dependence (fields 7, 9, 13, 19, 37, 79 at 1e10; 13/19/37 on host2 CT120, 79 on desktop): dy(K=30) = -1.55, -1.92, -1.94, -1.68, -1.39, -0.93; regression
         +0.72+-0.29 ln D, -1.26+-0.65 ln R; vs ln(D/R^2): +0.80+-0.28 (chi2 1.5/4). Same structure as rank 1 and rank 0. REPORT 3.4c-ter. Quartic 1e10 running on host2 (28 threads);
         q=97 on host1; laptop 1e11 Q(zeta9)+ in progress (Q(zeta7)+ done, exact). Spare CPU now: desktop idle.
- 09:50  Rank-2 scaling in X: Q(zeta7)+ 1e11 vs 1e10 collapse when K -> K*10^(1/4) (dy -2.8..-0.26 vs -2.6..-0.34, all within 1 sigma). The gap is a function of K^2/sqrt(N). REPORT 3.4c-quater.
- 10:30  omegastats.rs / omega_analyze.py: omega(n) statistics on 2e9-integer windows at 1e7..1e11. Var(omega) - lnln A = -1.44..-1.71 -> approaches B1 - sum p^-2 - pi^2/6 = -1.836 (large-prime coupling, derived);
         lag covariances match sum_{p|h}1/p - sum p^-2 to a few 1e-3 (h=1: +0.073 -> +0.058); interval variance test not informative (needs lag covariances to 1e-6). Null result, classical theory. REPORT 3.6.
- 10:50  q=97 (host1, 50 min) added: rank-2 regression at K=30: +0.64+-0.25 ln D, -1.13+-0.60 ln R; K=20: +1.04, -1.93. host1 idle, desktop idle; laptop q=79 at 1e11 running; host2 quartic 1e10 running (28 threads).

## 2026-12-05 ~10:05 ET - non-cyclic totally real cubics (decouple D from R)
- `cubic_params_general.py` (brute-force unit search) + `cubictorus --params` general mode with exact check (sum over odd p<=X of #distinct roots of f mod p).
- Validated EXACT at 3e7: D=148, 316, 321, 404; at 3e6: also 469, 473, 564, 568, 621, 733, 756, 785. REJECTED: D=229, 257, 697, 761, 788 (narrow class number 2: per-prime counts 0 or 2 instead of 1; totally positive unit lattice finer than 2x unit lattice) - the cell construction needs narrow class number 1.
- ln(D/R^2) for the 12 valid fields spans 2.7-4.1 vs 4.5-5.9 for the 7 cyclic ones => the lever arm roughly doubles and moves to a new range.
- PREDICTIONS written to out/ctg/PREDICTIONS.txt BEFORE any 1e10 data (from the cyclic ln(D/R^2) law, dy = -5.35 + 0.76 ln(D/R^2) at K~30). If observed dy at K~30 is near -3 for ln(D/R^2)~3, the one-parameter D/R^2 law is confirmed out of sample; if near -1.5, the law (or the identification of D/R^2 as the right invariant) fails.
- Runs: desktop (12 threads, below-normal) 473 785 148 321 404 316 -> out/ctg; host1 CT121 (7 threads) 756 733 621 568 564 469 -> /root/ctg. Logs out/ctg/run_desktop.log, /root/run_ctg.log.

## 2026-12-05 ~10:50 ET - first two out-of-sample non-cyclic cubics (X=1e10)
- D=473 (R=2.84): dy(K~30) = -1.59+-0.34 observed vs -2.26 predicted. D=785 (R=4.10): -1.7 observed vs -2.43 predicted. Both ~0.7 less negative than the cyclic-fit ln(D/R^2) law predicted (~2 sigma each, same direction) -> the extrapolated law OVERSHOOTS; it is not confirmed.
- Refit with 9 fields: ln(D/R^2) slope drops from +0.76+-0.22 to +0.45+-0.17 at K~30; 2-param (lnD, lnR) = +0.43+-0.17, -0.61+-0.36. Signs unchanged, magnitudes shrink; chi2 still fine, so no contradiction in-sample, but the earlier "law" was over-fit to the cyclic range. Wait for the other 10 fields before drawing a conclusion.
- Note: float-round warnings (|N - round| > 0.05) were 99780 of ~1e9 candidates for D=473 (negligible, but recorded).

## 2026-12-05 ~12:05 ET - neighbour-conditional primality test (can the torus structure help SEARCH for primes?)
- Method: cubictorus --raw-last stores the deepest z-rough candidate set UNTHINNED (R) next to the prime set (P subset of R). `ct_conditional.py`: for each rough candidate, leave-one-out excess g = (primes among the OTHER candidates in a w x w cell window) - p * (their candidate count); corr(x_prime, g). Null = Binomial(R_c, p) redraw per cell (independent thinning of rough candidates).
- Prediction stated beforehand: null (corr ~ 0).
- Result (X=1e9, M=1024, ring 0, windows w=1..64 cells = 39..1.6e5 candidates): corr = -0.0003 .. -0.0013, 3-23 sigma below the null-redraw level (null noise ~ +-0.0003) for Q(zeta7)+ (D=49), D=473, D=148, same sign everywhere, strongest at w~8-32. Consistent with the rigidity (slight repulsion) found in the variance statistic. So a real but tiny dependence beyond the sieve model exists.
- Size: explained variance R^2 ~ 1e-6 (mutual information ~ 1e-6 bit per candidate). Selecting the 1% of candidates with the most neighbour-deficit raises their hit rate by ~0.0012-0.0017 absolute (0.2-0.3% relative, p~0.6). Using it requires already knowing the neighbours' primality, i.e. having done the work. Verdict: useless as a search tool; it is a measurement of the same weak anti-correlation, not an exploitable bias.
- Also: D=404 (R=3.76) out-of-sample dy(K~30) = -2.03+-0.30 vs predicted -2.80 (again shallower, 2.6 sigma).

## 2026-12-05 ~12:10 ET - finished background runs
- Cyclic q=79 (D=6241, R=4.70) at X=1e11 (z=4642): dy(K=30) = -1.43 (vs -0.95 at 1e10); gap deeper at fixed K, as for q=7,9 at 1e11 (-2.3, -2.6 vs -1.55, -1.92) - consistent with the K^2/sqrt(N) cutoff scaling.
- Quartic Q(zeta16)+ at X=1e10 (z=2154): dy = -2.94+-0.36 at 41 boxes, -1.93+-0.27 at 955, -0.67+-0.11 at 16777, -0.08+-0.04 at 2.6e5 boxes (X=1e9: -2.3+-0.6 at 41, ~0 beyond 3e4). Gap persists to more boxes at larger X, same cutoff behaviour (K^3/sqrt(N)).
- Desktop: fields 473, 785, 148, 321, 404 done; 316 running. host1: field 756 still in progress after >2h (slow CPU, large regulator).

## 2026-12-05 ~12:25 ET - 13-field regression (7 cyclic + 6 non-cyclic: 148, 316, 321, 404, 473, 785)
- D=316 (R=3.91): dy(K~30) = -2.20+-0.22 vs predicted -3.05 (shallower again). 6/6 out-of-sample fields shallower than the cyclic-only law by 0.5-0.9.
- Joint fit at K~30: dy = a + 0.44+-0.10 ln D - 0.63+-0.20 ln R (chi2 2.0/10); at K~50: +0.37+-0.07, -0.55+-0.15 (chi2 2.4/10). ln D alone: chi2 12.0/11 (K30), 16.6/11 (K50) -> worse; R matters (3 sigma). Ratio s_R/s_D = -1.4+-0.5 vs -2 expected if the gap depends on D/R^2 (consistent at 1.1 sigma).
- One-parameter ln(D/R^2) law now s = +0.38+-0.10 at K~30 (was +0.76+-0.22 from the 7 cyclic fields only): the earlier slope was biased high by the narrow (D,R^2) correlation range, as suspected.
- Desktop free; next on it: neighbour-conditional test at 1e10.

## 2026-12-05 ~13:20 ET - neighbour-conditional test at X=1e10; field 564
- Q(zeta7)+ and D=473 at X=1e10 (M=2048, z=2154 raw): corr(x, neighbour excess) = -0.0003 at best (w=8-32 cells), 4-8 sigma below null redraws; at X=1e9 the same fields gave -0.0009..-0.0013. The effect is ~3x SMALLER at 10x larger X (R^2 ~ 1e-7). So the leftover neighbour dependence weakens with scale: even less useful for search at larger sizes. (Not yet separated from the fact that windows contain more candidates at larger X.)
- D=564 (R=5.40): dy(K~30) = -2.25+-0.33 vs predicted -3.10 (shallower again; 7/7 out-of-sample).

## 2026-12-05 ~14:20 ET - Walsh-Hadamard spectrum of the prime indicator (bit patterns vs primality)
- `walsh_primes.py K Z`: FWHT over all 2^26 XOR bitmasks for primes in [2^25, 2^26) (1.9M primes), against a sieve null (integers coprime to primes <= Z, each prime with prob c/ln n; variance sum p(1-p)).
- Raw spectrum: dominated by trivial masks (bit 0: primes are odd; popcount parity z ~ -23).
- Residual, Z=31: 44 masks above |z|=12 (max 18.1): periodic bit patterns (period 7, 9, ...) = divisibility by primes 31<q<400 with small multiplicative order of 2 (e.g. 127: period 7). That is known sieve structure.
- Residual, Z=400: rms z = 1.000, max |z| = 5.5 over 6.7e7 masks, nothing above 12; Z=1500: max 6.9 (smooth top-bit mask: mismatch of the c/ln n density model, not structure).
- Conclusion: no bitmask correlates with primality beyond residues mod small primes and the smooth 1/ln n density. Consistent with Mauduit-Rivat (digit sums) and Bourgain/Maynard (prescribed digits); the full spectrum table appears new but the content is null, as predicted.

## 2026-12-05 ~14:45 ET - layout tester (Ulam-type layouts: square/hex spiral, triangle, 3D shells) - PREDICTION before run
- Statistic: T(k) = |FFT of residual r(n) = prime(n) - c_Z S_Z(n)/ln n|^2 / sum var, ~Exp(1) under independent thinning of the Z-rough integers S_Z, for each layout and Z in {7, 31, 101, 400}; N ~ 4e5.
- Prediction: strong peaks at Z=7 in all structured layouts (they are lines of prime-rich polynomials), collapsing to noise as Z -> sqrt(N); random-permutation control: no peaks at any Z; total power identical across layouts (Parseval), so shape only concentrates the same information. No layout retains peaks beyond sieve-explained structure.
- RESULT (layout_test.py, N=4e5): Z=7: strong peaks in square spiral (max T 50), hex spiral (31), triangle (61), row-major (460); 3D shells none (11.3); random permutation control none (13.1 ~ noise max). Total residual power/var = 1.00 in every layout (Parseval: shape only redistributes power). Z=31: spirals/triangle ~noise (12-15), row-major still 61; Z=101: triangle 36 (6 peaks >20), others <=21. Z=400: NOT a clean null (power ratio 0.64, S ~ primes): peaks reappear (150-190) in structured layouts but not in the random control - these are composites with two factors in (400, 632) lying on lines (sieve structure), so the prediction 'collapse to noise at Z=400' was ill-posed / wrong as stated.
- Takeaway: layout controls VISIBILITY only. Hex/spiral/triangle show different line sets of the same sieve structure; a layout with no coherent arithmetic lines (3D shells as built) hides structure that is there (same total power spread over many k).

## 2026-12-05 ~15:30 ET - fit on first 20 primes, score on primes 21..1000 (PREDICTION before run)
- Models: exact degree-19 interpolation; least-squares polynomials (deg 2,3,5) on the first 20; n ln n with one fitted scale; Cipolla n(ln n + ln ln n - 1); inverse logarithmic integral li^-1(n); AR(3) one-step from true previous primes; each also "snapped" to the nearest prime.
- Prediction: interpolation and polynomial fits: 0 exact hits, outputs prime only at the random 1/ln rate; n ln n / Cipolla: relative error 10% / 3%, exact hits ~0; li^-1(n) snapped: best, but exact hits well below 50%; the only models whose outputs are always prime are the snapped ones, and those need a primality test (a search), not a formula.
- RESULT (fit20_score.py, n=21..1000, 980 primes): interpolation deg 19: 0 exact, outputs blow up (>1e12) immediately; LSQ poly deg 2/3/5: 0/1/1 exact, median relative error 4.6x / 130x / 1e5x; n ln n x 1.194 (fit on 1..20): 3 exact (18 after snapping to nearest prime), median rel err 4%, median index error 17; Cipolla (no fit): 0 exact, rel err 1.4%, idx err 6 (best); li^-1(n): 0 exact, rel err 2.9%, idx err 14 (li overestimates pi(x); I predicted it best - wrong, Cipolla beat it); AR(3) from true previous primes: 3 exact, 14 after snapping. Prime-valued outputs appear only at ~1/ln rate (5-15%) except when snapped to the nearest prime (needs a primality test). Nothing beats approximating the density; exact prediction is ~0-2%.

## 2026-12-05 ~17:00 ET - ideas.md created; literature check of the next candidate directions
- New `research/ideas.md`: claim ledger (literature vs ours, status vocabulary PROVEN/CLAIMED/CONJ/EMPIRICAL/NULL/REFUTED/OPEN), idea grid with effort and novelty odds, Mermaid relationship graph, experiment ledger, literature notes, inbox. Update protocol is in section 0.
- Literature (one standard search per topic, not exhaustive): (1) closest prior art to the torus rigidity gap is Rudnick-Waxman number variance of Gaussian primes in sectors and the Kuperberg-Rodgers-Roditty-Gershon number-field short-interval variance proposal -> new idea I0 (read them first; may lower novelty of C1 or give a prediction). (2) Beurling + Cramer variance: nothing found directly. (3) Function fields: Entin proves large-q Bateman-Horn only. (4) Prime-rich polynomials: Rivin's experiments, Heegner constant ~3.3; known area. (5) Dedekind residue kappa: explicit bounds exist, none tied to prime-ideal variance.
- Observation (algebra, not a result): for narrow class number 1, ln(D/R^2) = -2 ln kappa + 2 ln 4 (class number formula), so the D/R^2 law is the same as a law in the zeta residue -> idea I1, prediction written in ideas.md before it is run.

## 2026-12-05 ~19:30 ET - mersenneforum.org SAMPLE (about a dozen threads of ~24,000; read-only) -> ideas.md section 7
- Browsed the forum through the maintainer's signed-in Chrome; nothing posted or changed. Threads read: RH-proof reaction (no GIMPS/prime-finding consequence), 2005 variance-of-prime-counts thread, Prime Gap Theory (exact gap counts from k-tuple densities), twin-count regularity data, Parity barrier, hex/Ulam and wheel-polynomial threads, a pre-sieved quadratic index-space search.
- Back-of-envelope check (not a run): 100 intervals near 1e9 holding ~5e5 primes had variance 95,661 vs Poisson 5e5; Montgomery-Soundararajan-type formula (H/ln N)(1 - ln H/ln N) gives ~1.10e5 (within 15%). So the integer-line variance deficit is the known cousin of our torus rigidity gap C1 -> strengthens I0 (read Rudnick-Waxman / KRR first).
- New literature claims L12 (Mertens: pre-sieved streams need a pre-sieved baseline), L13 (variance deficit); new inbox items (fair-baseline rule, BriK gap formula cross-check, hal1se twin-count data). Forum content treated as unvetted data.
- 2026-12-05 ~20:00 ET: user-supplied thread 'Can AI break L[1/3] factoring' skimmed (pages 1, 3, 4; page 2 unread); summarised in ideas.md section 7 with all factoring/crypto claims marked unverified. No primality result in it.

## 2026-12-05 ~21:00 ET - two local checks (desktop, single process, ~1 min) + NFS literature + forum second pass
- `research/check_forum_premises.py`. (a) Primes q = 2kp+1 (p ~ 1e8, k <= 2e5, N = 791,758): P(3|k)=0.5008, P(5|k)=0.2500, P(7|k)=0.1663, P(11|k)=0.0999 vs predicted 1/(r-1) = 0.5, 0.25, 0.1667, 0.1 (random-k would give 0.333, 0.2, 0.143, 0.091). Verifies the premise of a forum claim; nothing about PrimeNet data.
- (b) Euler's n^2+n+41, n in [1e6, 3e6): prime fraction 0.2295 vs 0.2323 for random integers of the same size coprime to primes <= 37; ratio 0.988 +- 0.004. So the polynomial's Bateman-Horn advantage over plain integers (6.6/ln V) equals what pre-sieving to 37 gives (6.72/ln V): no gain vs an equally pre-sieved baseline (L12, C11). Note: I first mis-normalised the constant (the quoted 3.32 is relative to 1/ln n, i.e. 6.64/ln f) and an in-head estimate of ratio ~0.5 was wrong; the run corrected it.
- Literature: NFS Murphy alpha / root optimisation / smooth-ideal density lambda_K (Dedekind residue) / Bernstein batch smoothness; added to ideas.md section 5 and I9. lambda_K connects to I1 (kappa).
- Forum second pass (newest first, back to June 2026; partial coverage listed in ideas.md section 7).

## 2026-12-05 ~21:30 ET - field 621 (D=621, R=5.400) at X=1e10 with EXACT norms (host2)
- Prediction (written before data, from the 7-cyclic-field ln(D/R^2) law): dy(K~30) = -3.03.
- Result: dy(K=30) = -1.81 +- 0.28 (6 rings); slope in [8,40] +1.42 +- 0.20. Shallower than predicted by 1.2 (~4 sigma), the largest miss so far: 8/8 out-of-sample fields are shallower than the cyclic-only law, confirming C3 (REFUTED as an extrapolating law).
- Exact build reported 111,099,083 float-vs-exact disagreements among 455,043,856 prime-norm points (24%): the float code would have been wrong for a large fraction of this field, so the exact rerun mattered. 621 is clean for the regression; float-warning fields (564, 404, 469, 785, 473) still need exact reruns (404 running on host2).
- Still running: 404 (host2, exact), 733 (queued host2), 568 (queued host1), 756 (host1, float, >5.5 h).

- 2026-12-05 ~21:45 ET: check of a possible explanation for the C3 miss. Hypothesis "fixed K compares fields at different N" is REFUTED: hist_primes is 455.04-455.06 M for every cubic field at X=1e10 (= pi(1e10)), so N is field-independent. Remaining explanations: the D/R^2 law had no derivation and was fitted on a thin strip (cyclic fields tie D and R); non-cyclic fields differ in Galois group / splitting. Next: fit full dy(K) curves on several invariants incl. kappa (I1) and test on held-out fields (621 exact is a fresh point).

## 2026-12-05 ~22:30 ET - I0: Rudnick-Waxman conjecture vs our torus statistic (PREDICTION before run)
- Reading result (see ideas.md): RW Conjecture 1.2 for Gaussian primes: Var(arc count) ~ (N/K) min(1, 2 ln K / ln N), K arcs, N ~ x/ln x. With our y = (Var/mean) ln X and ln N ~ ln X this is y ~ 2 ln(#cells) below the crossover at #cells ~ sqrt(N), i.e. y = 2 ln K on the circle (what our 1D work found).
- Naive rank-r generalisation (my guess, NOT from a paper): #cells = K^r, so for primes y ~ 2 r ln K - c for K^r << sqrt(N), flattening to ~ ln X at K^r ~ sqrt(N). Prediction: slope of y_primes vs ln K in K in [8,40] is about 4 for the rank-2 cubic torus (621 exact), well above the sieve null slope; crossover near K^2 ~ 3 sqrt(N) (we measured 3.3 earlier). If the measured primes slope is far from 4 (e.g. ~2), the rank-r generalisation fails.
- RESULT (ct_analyze.py, field 621 exact, X=1e10, ring-averaged): y_primes slope vs ln K = 2.174 +- 0.083 (K in [8,40]), 2.686 +- 0.040 ([30,150]), 2.761 +- 0.032 ([30,400]); y(K=30) = 7.28; sieve null z2154 slope 0.76 / 1.74 / 2.03; y at K=1024 is 17.2 for primes and all nulls (not yet at ln X_r = 22.7, so even the null is sub-Poisson). Prediction (slope ~4) FAILED: the primes slope per ln(cells) is about 1.1-1.4, roughly 55-70% of RW's coefficient 2. The gap closes where the cell count ~ 3 sqrt(N) (K ~ 265): consistent with RW's crossover scale.
- Reading notes: (1) the arXiv id 2211.08716 I had attached to Kuperberg et al. is actually Broucke-Debruyne (Beurling zeros); the right paper is 2001.09513. (2) KRR use norm balls in integral-basis coordinates, not the unit-log torus; its 'universal (1 - delta) factor' is for the variance ratio, ours is a gap against a sieve null, so they do not contradict each other. (3) Chen et al. say lower-order terms matter and derive them for Q(i) only: the field-dependent *constant* is the natural place for our (D, R) dependence, and nothing read treats it. (4) All fetches were of arXiv HTML; the PDFs came back as unreadable bytes, so about 60% of each paper is only model-summarised or unread.


## 2026-12-05 - Rudnick-Waxman read in full; conductor generalisation (I0a)

Read all of arXiv 1705.07498v2 (HTML to TeX to text). Sections 1.2-1.3, 2, 3, 4, 5 and the start of 6 read; 6.2 (function-field proofs) skimmed only.
- The cap in Conjecture 1.2 comes from Section 5: N = log(conductor)/pi eigenphases (zero density log|k|/pi of L(s, Xi_k)), Proposition 5.3: int |S_n(U)|^2 ~ min(n, N) int |w|^2 for U, USp, O. So Var/mean = min(1, 2 ln K / ln X) is a statement about the log-conductor of the Hecke characters. Only Q(i) is treated, so D is a constant there.
- My generalisation (not found in the paper): replace log|k| by log of the analytic conductor, which includes ln D for a general field. Predicts dy rising with ln D with slope ~2 in the saturated regime.
- Test with ct_conductor.py (CTDIR=ct10,ctg,ctgx, X=1e10, 17 rows; several fields are still float-norm, 621 appears twice): slope of dy on ln D = +0.26+-0.08 (K~20), +0.16+-0.06 (30), +0.11+-0.04 (50), +0.11+-0.02 (80). Sign agrees, size is 5-20x below 2. With ln R added: ln D +0.50/-0.56 ln R at K~20 (chi2 5.2/14 vs 12.5/15), so R carries information the simple conductor argument does not predict.
- Status: sign-consistent only; not a confirmation. Chen et al. Section 9 / Appendix A and KRR Sections 3-5 still to read before any novelty claim.

## 2026-12-05 - Chen et al. and KRR read in full; I0 closed (novelty still unconfirmed)

Chen et al. (1901.07386v3): Sections 5-9 and Appendix A read in full, Section 1 and the start of Section 2 verbatim. Conjecture 1.2: Var/(C_f X^(1-lambda)) = C_Phi ln X + Delta_Phi for 1/2 < lambda < 1 and 2 lambda C_Phi ln X - K_Phi for lambda < 1/2 (K = X^lambda); constants K_Phi involve zeta'/zeta, L'/L for chi_4 and an Euler product over inert primes p = 3 mod 4, i.e. they are Q(i)-specific. The Appendix is a Mathematica check at X=1e9, not a field study. So there is a worked-out lower-order structure only for the circle.
KRR (2001.09513v1): whole text. Short intervals are additive boxes {alpha: ||m(alpha)-x|| <= H} in Minkowski/integral-basis coordinates; Conjecture 5: V_K ~ (1-delta) E_K for every number field, from Gross-Smith plus Theorem 4. Numerics: quadratic fields only, X=1000, slow convergence; lower-order field-dependent terms explicitly not pursued. This is NOT our statistic (we use multiplicative sectors on the unit-log torus), so it is not prior art for dy(D,R) on cubic fields; my earlier one-line summary of it was right but I had overweighted it as a competitor.
Net: no paper read treats unit rank >= 1 tori or D/R dependence. Remaining before any novelty claim: citation search for papers citing RW/Chen/KRR, the Huang-Liu-Rudnick real-quadratic sketch, Parzanchevski-Sarnak.
New lead (I0a, hypothesis only): ln R enters through the archimedean spectral parameters ~ |k|/sqrt(R), predicting dy ~ ln D - 1.5 ln R; observed coefficient ratios -1.1 to -1.4 but magnitudes 4-8x too small.

## 2026-12-05 - Citation search for I0 novelty (3 web searches, standard mode, not exhaustive)

Queries: RW generalisation to number fields/units; variance of primes in sectors of real quadratic fields; Parzanchevski-Sarnak / HLR / angles of primes.
Found, none of which states a variance conjecture or data for rank >= 1 unit tori or D/R dependence:
- Baier, arXiv 2509.03657: Bombieri-Vinogradov for sectors in real quadratic fields (units are the main difficulty; small sectors would need zero-density estimates).
- Baier-Roy, arXiv 2307.03513: prime ideals in small regions of real quadratic fields via Hecke Groessencharaktere.
- Huang-Liu-Rudnick 1903.04005 (almost all narrow sectors; Section 4 real quadratic sketch), Gaussian almost primes 2303.05822, Discrepancies in the distribution of Gaussian primes 2105.02492 (not opened), Lester-Waxman-Yesha 2609.23214 (variance of lattice points in narrow sectors; not opened).
- Parzanchevski-Sarnak 1704.02106 is quantum-gate construction; the prime-angle result is cited via HLR, not a paper of its own.
Status: no direct prior art found for cubic/rank-2 unit tori. Unopened: 2105.02492, 2609.23214, 2307.03513, 2509.03657 (only snippets read). Search-engine absence is weak evidence.

## 2026-12-05 - Conductor law test (I0a): structure factor of primes on the cubic unit torus

Method (no new compute; existing histograms, FFT per ring): for each mode m of the M x M histogram, kappa in H (sum 0) with kappa.l1 = m1, kappa.l2 = m2; ln C(m) = ln D + sum_i [Re psi(1/4 + i t_i/2) - ln pi], t_i = 2 pi kappa_i. Prediction fixed before running: S_primes(m) = ln C(m) / ln X_r (Poisson = 1), ln X_r = ln 1e10 - (r + 1/2) ln 2. Correction of my earlier note: the RW cap is the log of the analytic conductor (their 2 ln K for Q(i) is ln k^2), so slope in ln D is 1, not 2.
Result (ct_hecke_summary.py): 17 fields (D = 49..9409, R = 0.53..5.4), rings 0, 1, 2: slope of binned S_p on prediction 0.93-1.12, intercept -0.06..+0.07, rms 0.022-0.063, mean(S/pred) 1.02-1.07. Field 621 ring 0: S_p = 0.464 at |m| in [50, 68) vs predicted 0.466; 0.601 vs 0.587 at [124, 168); 0.876 vs 0.827 at [758, 1024).
Variants (ct_hecke_variants.py, ring 0, pooled rms): full conductor 0.030; without ln D 0.297; without regulator dependence (ln D + 3 ln|m| + fitted const) 0.051; per-field free line a + b ln|m| 0.0225.
Box statistic (ct_hecke_yK.py, field 621): predicted y(K) = (1/K^2) sum_{m != 0} sinc^2 sinc^2 min(ln X_r, ln C) gives 5.56, 7.05, 8.53, 10.04, 11.40, 13.07, 14.46 at K = 22, 35.3, 56.9, 93.1, 146.3, 256, 409.6 vs measured 6.56, 7.59, 8.83, 10.21, 11.51, 13.17, 14.56. K = 13.7: 4.03 vs 5.61. So the model is within 0.1-0.3 for K >= 50 and short by 1-1.6 below K ~ 25.
Null: S_z2154 vs the same prediction has slope 0.66-0.94, intercept +0.07-0.25, i.e. the z-rough null is NOT Poisson and not described by this law; the primes-minus-null gap dy therefore needs a null model (next step).
Caveats: sign characters ignored; heuristic input; unexplained +3%; histogram-level (FFT of M x M counts), single X = 1e10.
Monitor b6rfgw2dl expired (30 min) with no events; hosts still show cubictorus processes running (404 on host2, 756 on host1); not re-armed yet.

## 2026-12-05 - Anatomy of the sieve null (ct_hecke_null.py, raw histograms ctraw)

Raw (unthinned) z-rough candidate histograms exist for fields 7, 148, 473 at X = 1e9 (z = 1000). P = primes (subset), R = all candidates, q = P/R = 0.603 (ring 0), 0.623-0.625 (ring 1). Per radial bin the thinned null equals (1-q) + q S_R to three decimals, as it must. Field 148 ring 0, |m| bins [8,12), [53,77), [351,512): pred 0.269, 0.550, 0.830; S_P 0.325, 0.553, 0.879; S_R 0.061, 0.261, 0.799; null 0.434, 0.555, 0.879. So the prime-minus-null gap is -0.11, 0.00, 0.00; it vanishes by |m| ~ 50-100 in this setting (z = 1000, X = 1e9, M = 1024) and for larger |m| primes are indistinguishable from random thinning of R. Rough numbers are much more rigid than primes at small |m|; the primes' own law (C13) is unchanged and still holds at X = 1e9 within 0.03-0.05 (S_P a few % above pred at the highest |m|).
Open: S_R law. Idea: Dirichlet series of rough ideals = L(s, Xi) * prod_{p<z}(1 - Xi(p) p^-s) is entire for nontrivial Xi, so no zero terms; expect S_R ~ mean square of L times a sieve polynomial over the dyadic window.

## 2026-12-05 - Pre-registered tests I11 (quartic) and I12 (S_R law)

Both predictions and pass/fail criteria were written into ideas.md and pushed (24b84b2) before any number was computed.
I11, Q(zeta16)+ (ct_hecke_quartic.py): slopes 1.013-1.184, intercepts within +-0.055, rms 0.060-0.067 over 9 runs (X = 1e8, 1e9, 1e10; rings 0-2). By the criteria set in advance (slope 1.0 +- 0.1, rms < 0.06) this is not a pass; 3 of 9 runs exceed the fail line (slope > 1.15). Shape/D dependence hold (no-ln D rms 0.40-0.52). Post-hoc: delta = <S ln X_r - ln C> = +1.0..+1.4 (quartic) vs +0.41 +- 0.09 (16 cubic fields), constant across X, ring, D, R. Reported as a partial pass with an unexplained rank-dependent offset, not as a confirmation.
I12 (ct_hecke_SR.py): S_R = a pred^b, b = 2.15-2.42, a = 1.15-1.23 over fields 7, 148, 473 and rings 0-1; two of six runs have b above the pre-registered band (2.42, 2.37 > 2.3), none near the fail line b < 1.5.
Reruns 404/733/568/756 still running (monitor re-armed, nothing yet).

## 2026-12-05 - Exact-norm rerun of field 404 (host2) vs the old float-norm run

Exact rerun of 404 (R = 3.76, X = 1e10, M = 2048) finished: 455,047,688 prime-norm points, exact-run 'float-round warnings' 327; the old float run logged 325,757,663 such warnings. The two histograms are **bit-identical** in every cell of ring 0 for all four sets (primes, z100, z1000, z2154: 0 differing cells; counts lists equal), and delta_404 agrees to 0.00 at all K (max |diff| 0.000). So the float warnings did not change a single bin for 404.
Consequence (inference, not verified for those fields): fields with regulator at or below about 4.1 and run on the same float code (473 R = 2.84, 469 R = 3.85, 785 R = 4.10, 316, 321, 148) probably need no exact rerun. Still unknown: 564 (R = 5.40, same size as 621) and 756 (float run still in progress on host1, > 5.5 h). The out/ctg copy of 621 is bit-identical to the exact ctgx copy, so it tells nothing about float vs exact there.
The prime-side conductor law (C13) never depended on this: prime histograms are exact in both runs.
Watcher still running for 733 (host2), 568 and 756 (host1).

## 2026-12-05 - Offset anatomy (ct_hecke_delta.py + inline checks)

delta = <S_p ln X_r - ln C>: cubic mean +0.39 +- 0.06 over 16 fields, no dependence on ln D (corr -0.03), weak on ln R (+0.33) and ln rho (+0.54, p ~ 0.03 uncorrected, three comparisons). Radial profile (fields 621, 404, 7): ~0.0-0.3 at |m| 16-128, +0.55-0.7 at 256-512, +0.9-1.0 at 512-1024: grows near the crossover n ~ N, so it is a cusp-rounding (finite-N) effect rather than a field constant. Parity classes agree within 0.1 (sign characters not the cause). Field 97 behaves differently (delta ~ 0 to +0.36 until |m| ~ 256, then -0.11, +1.28), so the profile is noisy per field.
The quartic offset (+1.0-1.4) appears at low pred, so it is a separate, still unexplained effect.

## 2026-12-05 - I12b: z-dependence of S_R (existing data, pre-registered)

Prediction registered in ideas.md (commit 92626f8) before the run: b(z) monotone decreasing in z, b(28000) = 1.0 +- 0.15, a(28000) = 1.0 +- 0.15. Result on out/ctraw_z (field 7, X = 1e9, rings 0 and 1): b = 4.34/4.04, 2.42/2.19, 1.56/1.54, 1.12/1.14, 0.96/1.08 for z = 100, 1000, 5000, 15000, 28000; a(28000) = 1.00/1.05. Passed. At X = 1e10, z = 2154 (out/ctraw10, fields 473 and 7, rings 0-2): b = 2.01-2.51, q = 0.60-0.64, matching X = 1e9, z = 1000 (same u = ln X / ln z = 3.0). So S_R is a function of u (or q).

## 2026-12-05 - Q2 development: second quartic (conductor 17)

quartictorus now takes --params (theta roots or a 4x4 integral-basis embedding matrix W, doubled log lattice, disc, label, split residues). Candidate fields via quartic_params.py (monogenic only): Q(zeta_15)^+ and Q(zeta_20)^+ FAIL --check (p = 1 mod 15 prime ideals have 2 totally positive generators per ideal in the domain, p = -1 mod 15 have none: totally positive units are not all squares, narrow class number 2); Q(zeta_24)^+ is biquadratic (not cyclic) and also fails. Z[theta] is never maximal for the other real cyclic quartics (only Q(zeta_16)^+ is monogenic), so quartic_params_period.py builds the Gauss-period integral basis (1, eta0, eta1, eta2). Conductor 17: D = 4913, regulator 3.4620, --check EXACT MATCH at X = 1e6, 1e7 (4 x split primes; the single ramified prime 17 has a Galois-symmetric generator that lands exactly on a cell boundary, so it is excluded, ram_roots = 0). Regression: Q(zeta_16)^+ via params_q_16.json gives the same 664348 points as the built-in field at X = 1e7. Prediction for the X = 1e10 run registered as I11b in ideas.md before it was started. Conductor 41 has regulator 13.5 (too expensive; not run).
- Q2 deployment: quartictorus built on the host2 Proxmox host from a minimal crate (lib.rs + kernel.wgsl + quartictorus.rs, no wgpu needed), pushed as /root/quartictorus2 in CT120; --check EXACT MATCH there at X = 1e6. queue3_h2.sh waits for cubictorus3 (733) and queue2_h2.sh (Q1), then runs X = 1e10, M = 128, z = 100,1000,2154, 28 threads into /root/qt17. Analysis once it lands: `python ct_hecke_quartic.py 1e10 17` against the I11b pre-registration.

## 2026-12-05 - Quartic offset profile (existing data)

ct_hecke_qdelta.py: delta(|m| bin) for Q(zeta_16)^+ at X = 1e8, 1e9, 1e10. The offset is not constant: about +0.5..+1.4 below |m| = 24, +1.2..+1.4 at [24,32), +1.5..+1.7 at [32,48), +1.6..+2.0 at [48,64) (1e9, 1e10), noise about +-0.3 per bin. It grows with X at fixed |m| in the top bins (1e8: 1.1-1.6; 1e10: 1.95-2.0) but does not collapse onto pred. C15 corrected; C17's cusp-rounding explanation doubted (smoothing lowers the min, data lie above it). Prediction (c) added to I11b before the conductor-17 data exist.
- ct_hecke_xdelta.py: cubic delta profile at 1e9 vs 1e10 (fields 7, 473): no growth with X at equal pred (1e10 equal or lower), so the quartic's growth with X at fixed |m| (C15 correction) is a quartic-specific feature. C17 addendum written.

## 2026-12-05 - b(u) is linear (existing data) and pre-registration for Q1

Fit of the 13 S_R exponents of C18 against u = ln X_r / ln z: b = 1 + 1.37 (u - 2), rms 0.08; free line slope 1.333, intercept at u = 2 equal to 1.057. Pre-registered (C20) for field 148 z = 100, 1000, 5000 before the Q1 z-scan runs: b = 4.35 +- 0.4, 2.3 +- 0.2, 1.55 +- 0.2. Naive convolution-power heuristic checked on paper and does not give b > 1; derivation open.

## 2026-12-05 - Q1 / C20 test on field 148 (desktop, 8 threads)

Ran field 148, X = 1e9, z = 100 and 5000 with --raw-last (38 s each), analysed with ct_hecke_SRz.py together with the existing z = 1000 run. First attempt used a stale cubictorus.exe (built 09:53, before --raw-last was added at 13:47): the flag was silently ignored and the stored set was the thinned null (b = 0.34 and 0.86, S ~ 0.5 at low pred, the thinning offset 1 - q). Caught by the implausible values; rebuilt, rerun. Result vs pre-registered C20: z = 100 b = 4.01 / 3.84 (band 3.95-4.75: ring 1 marginally below), z = 1000 2.37 / 2.15, z = 5000 1.56 / 1.49: passes. host2's queue2 (same job) was cancelled; queue3 (Q17 at 1e10) continues after 733. Lesson: rebuild local binaries before reuse (run_q1_local.sh).

## 2026-12-05 - I13: closed-form dy(K) (pre-registered, passed)

ct_hecke_dy.py (first run crashed with NaN: negative ln C at the smallest |m| raised to a non-integer power; fixed by clipping the S_R argument at 0, S_P left unclipped as in ct_hecke_yK.py; criteria untouched). Results, 17 fields, X = 1e10, 6 rings, vs measured delta_*.json: bias -0.46/-0.44/-0.35, rms 0.51/0.46/0.37, corr 0.88/0.92/0.93 at K = 20/30/50. Registered criteria met. Bias matches the cubic offset delta = +0.39 (post-hoc). C21.

## 2026-12-05 - Q17 exploratory runs (laptop, 12 threads, nice 10)

quartictorus built on j-laptop25 from the minimal crate; X = 1e8 (118 s) and 1e9 (1178 s) for conductor 17 (--check EXACT MATCH both). Analysis (data copied to out/qt/): slope 1.09-1.13 (1e8), 1.11-1.12 (1e9), rms 0.065-0.076, no-lnD rms 0.5; offset profile the same as Q(zeta_16)^+ (low bins +0.7..+1.4, top bins +1.7..+2.1). Recorded as C19 (exploratory; I11b is scored on the X = 1e10 run). Suggests a rank effect; a quintic or a quartic with a very different regulator would test further.

## 2026-12-05 - Second prior-art search (conductor law, thinning, closed-form dy)

Six searches (two extended): variance of prime ideals in sectors / unit lattice / unramified Hecke characters / analytic conductor; Rudnick-Waxman generalisations; totally positive generators + log-embedding torus + discriminant/regulator; structure factor + min(ln X, ln conductor) + Granville model; real quadratic sector variance; 2026 arXiv unit-rank fluctuations. **No paper found that treats the variance (structure factor) of prime ideals on the unit torus of a field of unit rank >= 1, a conductor-cap law, or a thinning/rough-set null.** Nearest items, all different statements: Baier-Roy (arXiv 2307.03513, a note summarising results on prime ideals in sectors of real quadratic fields, upper bounds); Bombieri-Vinogradov for sectors in real quadratic fields (arXiv 2509.03657, 2025: an average-error theorem for Hecke characters with infinite part, no variance conjecture or numerics); Devin, Discrepancies in the distribution of Gaussian primes (2105.02492, Chebyshev bias in Q(i)); Torquato et al., structure factor of primes (1801.01541, integers, not number fields); Bui-Keating-Smith (1506.03741, variance of arithmetic-function sums in short intervals and Selberg-class pair correlation, which is the general framework behind the RW conjecture); Huang-Liu-Rudnick and Chen et al. already read. Limits: web search only, no Google Scholar or MathSciNet, and I did not read Baier-Roy or 2509.03657 beyond their abstracts and snippets; a human expert or MathOverflow question would be the proper novelty check. Novelty remains 'plausible, unconfirmed'.

## 2026-12-05 - I14: rank 1 (real quadratic fields), pre-registered

realquad at X = 1e10 for d = 2, 5, 13, 29, 3, 7 on the desktop (8 threads, 220-330 s each; histograms deleted after analysis, jsons kept in out/rq10). ct_hecke_rq.py: slope 0.91-1.18, rms 0.09-0.17, delta(pred < 0.75) +0.17 mean over fields (sd 0.45). Criteria: offset band met, slope band met in 15/18, rms < 0.07 missed (bin noise), no-lnD > 0.2 not met (D in 5..29). Recorded honestly as partial (C22). Note: 3 of the six fields were run with 8 threads concurrently with nothing else heavy on the desktop; no stability issue observed.

## 2026-12-05 - I15: rank 0 (imaginary quadratic fields), pre-registered, passed

angles built on the laptop (sources synced, sanity run at 1e9 in 8.6 s), then D = -4, -3, -7, -11 at X = 1e10, bins 2^22, z = 100,1000,2154: 66-75 s each on the RTX 4070 (sieve 18 s + gpu 48 s). Results copied to out/iq10 (bins for D = -3, -7, -11 deleted, D = -4 kept for the Chen K_Phi comparison I16). ct_hecke_iq.py: slope 0.94-1.06, intercepts within 0.06, delta mean +0.07. Registered criteria met (C23). Offset ladder rank 0..3: +0.07, +0.17, +0.39, +1.1..1.4.

## 2026-12-05 - I16: Chen et al. K_Phi vs the Q(i) offset (pre-registered, passed)

Fetched the HTML of arXiv 1901.07386 (a first attempt at the /pdf/ URL triggered a browser download dialog on the user's screen: do not use /pdf/ URLs in the browser pane). Constants (9.25)-(9.27) coded without mpmath (Euler-Maclaurin Hurwitz zeta, numeric log-derivative, Euler sum over p = 3 mod 4 to 2e4); converged K_Phi/C_Phi = 4.279. Compared with the weighted Q(i) histogram (D = -4, X = 1e10): see C24. Chen's formula and the data agree to ~0.01 in R for 0.2 <= lambda <= 0.45; my digamma-only model is 0.02-0.03 too high; the difference is the arithmetic constants (about -0.5 in delta units). New hypothesis I17 (offset = Euler-Kronecker-type constants of K).

## 2026-12-05 - I17: offset vs L'/L(1,chi) on cyclic cubic fields (pre-registered, FAILED)

ct_hecke_ek.py: primitive cubic characters (f = 9 via generator 2 of (Z/9)*), L'/L(1) by central difference of Hurwitz-zeta sums (h = 1e-3); sanity |L(1,chi)|^2 = 0.3002 for f = 7 vs 0.3003 from the class number formula. corr(delta, a_K) = -0.34, fail line |corr| < 0.5: failed. Delta sd across the 7 fields (0.069) is comparable with the measurement noise so the test could only refute; recorded as C25 and a better test (I18, absolute prediction from a generalised K_Phi) added.

## 2026-12-06 - host check, field 733 collected

host2: 733 exact finished (13640 s, 76M float-round warnings of 455M, hist identical to the copy the watcher had already pulled into out/ctgx). Q17 at 1e10 running (started 01:15 UTC, 28 threads). host1: 756 (float) still running after 12 h, 568 queued. 733 added to ct_hecke_dy.py and ct_hecke_delta.py: out-of-sample dy prediction bias -0.48/-0.38/-0.29 (same as cohort); delta = +0.43; 17-field cubic delta 0.393 +- 0.062.

## 2026-12-06 - Write-up draft and a count correction

research/NOTE_conductor_law.md: 2-page working note (law, evidence by rank, null anatomy, Chen contact, limits, questions for an expert). While writing it I found that the dy pre-registration (I13/C21) was scored on 16 fields (7+8+621), not 17 as I had written; the 17th, field 733, was added afterwards as an out-of-sample check. Text in ideas.md and README.md corrected; numbers unchanged. The parity test (option 3) was dropped: the real-quadratic histogram sums over the sign of y, so it contains only the a = 0 characters and cannot separate psi(1/4) from psi(3/4).

## 2026-12-06 - megamath updated to feat/hugeint (af9777d)

gpu-angles builds unchanged against the new megamath (branch feat/hugeint, af9777d: HugeInt + GPU multiply, kernel::limb_ops, compute::Program); the only API we use, `executor::gpu::Gpu::from_parts`, is unchanged. Desktop (6700 XT) and laptop (RTX 4070) both rebuilt and `probe` passes (0 of 1e6 u64 norms wrong, theta error 4.4e-16). Laptop copy ~/pp/megamath-main re-synced from the desktop worktree (it is not a git checkout; replace the whole tree, not overlay, and touch the .rs files or cargo may not rebuild). host1/host2 builds use the minimal crate without megamath and are unaffected. No code changes beyond the Cargo.toml comment. Candidate uses of the new pieces (not started): `limb_ops` for exact 128-bit cubic/quartic norms on the GPU, and a Fermat-PRP primality path for X >= 1e11 instead of the sieve bitmap.

## 2026-12-06 - Q17 (conductor-17 quartic) at X = 1e10 scored (I11b)

Host2 finished in 10596 s, CHECK EXACT MATCH (455052036 prime-norm points). Pulled to out/qt/hist_QT17_1e10.*, scored with `ct_hecke_quartic.py 1e10 17` and `ct_hecke_qdelta.py 17`. (a) slope 1.258/1.143/1.189 (band [0.9,1.15]), rms 0.067/0.071/0.071 (band <0.07): FAILED on the strict bands, law fail line (slope outside [0.8,1.3]) not crossed; (b) delta ring avg +1.37/+1.50/+1.41 in [0.8,1.6] and no-lnD rms 0.44-0.47: PASSED (rank effect, not Q(zeta_16)^+-specific); (c) [8,24) bins +0.6..+1.2, [48,64) bins +2.37/+2.31/+2.11, rise > 0.9: PASSED. Observation not pre-registered: the slope and top-bin delta grow with X (ring 0 slope 0.97 -> 1.12 -> 1.26 at 1e8/1e9/1e10; top-bin delta +1.67 -> +2.09 -> +2.37), so at rank 3 the law has a finite-X drift, not just an offset. Recorded in C19, I11b, Q2, README and NOTE_conductor_law.md.

## 2026-12-06 - host check; 568 (exact) moved to host2

All hosts checked: host2 idle, laptop and desktop idle, host1 still on 756 (float, cubictorus2, 22.5 h, 7 threads, no pass-0 line yet). Field 568 (R = 6.09) was queued behind 756 on host1 (7 threads); instead started it on idle host2 CT120 (cubictorus3 exact, 28 threads, `/root/queue4_h2.sh`, log `/root/queue4_h2.log`, output `/root/ctgx/hist_CT568_1e10.*`, 08:35 EST); removed the waiting `queue_h1.sh` on host1 so 568 is not run twice. `watch3.sh` (copy of watch2.sh with items 568@host2 and 756@host1) pulls both and runs ct_delta when they finish. Expected duration for 568: a few hours (733 took 13640 s at R about 5-6).

## 2026-12-06 - I19 started: GPU enumerator for prime-only torus runs (pre-registered)

Scoped item 3 from the open list. Reading cubictorus.rs: the CPU cost is the full-bitmap sieve (about 6 GB at 1e11) plus ~5e10 lattice points with f64 logs. Key simplification found: the norm of a totally positive element is positive and below 2^64, so the determinant evaluated in wrapping u64 arithmetic is the exact norm; no HugeInt/limb_ops is needed up to X about 2e15 (the earlier "128-bit exact norms" worry applies to the CPU i128 route only). Primality on the GPU by trial division + deterministic Miller-Rabin with an f64-quotient mulmod. Design, acceptance criteria and the speed target are written in ideas.md I19 before any code runs.

## 2026-12-06 - I19 results so far, CPU speedup, 568/756 exact, megamath cross-checks

GPU enumerator `ctgpu` (cubic.wgsl): acceptance (1)-(3) hold. Field 7 at 1e10: 455050645 points = 3 x split + 1 exactly, histogram identical to the CPU set-0 layer (0 differing cells), 191 s on the 6700 XT. Field 733 at 1e10: identical to the CPU exact run (0 differing cells), 326 s vs 13640 s on 28 CPU threads. Wrapped-u64 norm equals i128 on 5e6 points of both fields. The 1e11 run on 733 is still running (criterion 4 scaling: see below when it ends; it had passed 73% of the c range after 2850 s and per-c cost is not falling yet, so the 8-14x band may be missed).
Side finding: the CPU enumerator's box holds 2e13 a-candidates at 733/1e10 of which only 7.8e9 have N <= X. Applying the same upper bound on a (root of the monotone cubic N(a_lo + t) = X) to `cubictorus.rs` keeps exactly the same accepted points: 568 at 3e8 bit-identical, 733 at 1e10 byte-identical (same sha256 incl. nulls), 304 s instead of 13640 s. `cubictorus4` built on host2 (qbuild); 568 (280 s) and 756 (490 s) exact then ran on host2 (28 threads). The earlier "Q3 about 10 h at 28 threads" estimate was dominated by this waste.
New in conductor regression (19 fields, 404 de-duplicated: ct_conductor.py now lets a later CTDIR win): dy regressions with ln D, ln R keep chi2 3.3-5.3 on 16 dof, ln D alone 16-29 on 17 dof (K = 20..80); the ln(D/R^2) one-parameter law has chi2 8.6-12.2 on 17. Same pattern as before 568 and 756 were added.
mmcheck (megamath): HugeInt-product norms agree with i128 on all 6004985 points of field 7 at 2e7; HugeInt and GPU HugeMul agree with num-bigint on norms of elements with up to 2^24-bit coefficients; megamath Fermat (CPU and GPU) agrees with exact primality on 855342 odd norms up to base-2 pseudoprimes (144, expected). GPU HugeMul was about 3 s per call even at 2^16 bits, and GPU Fermat+tuner took 1090 s for 855k numbers, both while the GPU was busy with the 1e11 run, so not reliable timings.

## 2026-12-06 - I19: 733 at X = 1e11 on the GPU; Q3 answered (C26)

ctgpu finished field 733 at X = 1e11 in 6696 s (6700 XT, 11211 dispatches): 4118047789 prime-norm points (pi(1e11) = 4118054813), per ring [1998409171, 1027666449, 528898047, 272435965, 140466509, 72491106, 77680542]. Scaling from 1e10 (326 s) is 20.5x, outside the registered 8-14x, so acceptance criterion (4) failed; the other three held. Likely cause: per-c cost is highest around c = 0 (about 1 s per c value there) and the number of rows grows faster than I assumed, plus the middle of the run (about 1200-2800 s) overlapped with mmcheck's GPU tests; not profiled.
ct_hecke_q3.py (new, prime layer only): field 733 delta +0.429 at 1e10 (identical for the CPU and GPU histograms) and +0.430 at 1e11; slopes 1.02-1.09 and rms 0.025-0.033 at both. Recorded as C26 (exploratory; no numeric prediction was registered for Q3). 756 at 1e10 started on the laptop's RTX 4070 with ctgpu to compare against host1's 24 h float run.

## 2026-12-06 - I19b: GPU null models, two-pass (pre-registered; correct, but slower than predicted)

ctgpu now has the Granville null models: pass 0 counts primes and z-rough primitive points per (ring, model), the host forms the CPU's acceptance thresholds, pass 1 bins with the CPU's 64-bit hash. Trial division by the odd primes up to 2153 gives all rough flags and the small-factor part of the primality test; Miller-Rabin runs only on survivors.
Result (acceptance (1)): the GPU .bin is byte-identical to the CPU histograms (sha256) for field 7 at 1e10 (12929bc4...), field 733 at 1e10 (0be26b23..., which is also the old CPU exact result), and field 756 at 1e10 run on the laptop's RTX 4070 against the host2 CPU result (7f195059...); field 7 at 1e8 also on both GPUs. Pass-0 counts equal the CPU's (e.g. 756: 455042165 primes, rough [1199274533, 807451787, 736041015]). Acceptance (2) failed: 733 1e10 took 1451 s (pass 0 721 s, pass 1 729 s) against the 900 s target; field 7 583 s; laptop 756 1783 s, slower than the 28-thread CPU with the new a-range bound (490 s), so GPUs only pay off here for X >= 1e11 where the CPU needs big bitmaps. (3) not run (estimated 8.3 h at 1e11 with nulls). Ideas to cut the time: divisibility by the multiplicative-inverse test (one u64 multiply and compare per prime instead of three mods), keeping the pass-0 flags instead of redoing trial division in pass 1, or a one-pass raw-histogram variant with binomial thinning on the CPU (not byte-identical).

## 2026-12-06 - I1 closed (ln kappa regression)

With 568 and 756 exact in, ct_conductor.py (19 fields) already contains the regression on ln kappa: for h = 1, ln kappa = ln 4 + ln R - (1/2) ln D, so dy = a + s ln(D/R^2) is the ln-kappa-only fit. s = +0.35/+0.33/+0.28/+0.23 at K = 20/30/50/80, chi2 12.2/8.6/9.9/12.0 on 17 dof; free (ln D, ln R) fit chi2 5.3/3.9/3.3/3.6 on 16 dof with the ln R coefficient about -2x the ln D one within 1-2 sigma. Kappa alone is not rejected, but it is marginally worse (delta chi2 3-7). Exploratory: I1 never had a numeric prediction under its row.


## 2026-12-06 - Buchstab check of q(u) (C27); I20 registered

Question from the user: does q (the prime fraction of the thinning null) need an n-dependent integral or derivative? Computed the Buchstab function numerically (delay equation (u omega)' = omega(u-1)) and compared 1/(u omega(u)) with the measured q = primes/rough candidates: field 7 z scan at 1e9 agrees to 0.004 for u = 2-3 and 0.013 at u = 4.4; the z = 2154 layers at 1e10 of cubic 7, cubic 733, Q16 and Q17 agree to 0.003 in rings 0-2; Q(zeta_11)^+ (n = 5) and Q(sqrt 5) (n = 2) at 1e8 agree to 0.009. So q has no n-dependence at leading order (zeta_K has a simple pole: a dimension-1 sieve); n enters only through the conductor and constants (kappa, ln D, ln R). That leaves b(u) as the object that could still hide an integral; registered I20 (derive b(u) from the number-of-prime-factors decomposition of R, with the weights from Buchstab-type integrals) before computing anything. Recorded as C27 (exploratory).


## 2026-12-06 - I19c (3): rank-3 drift test at X = 1e11 (pre-registered; H1 passed)

First attempt (tgpu, prime-only, conductor-17 quartic) lost the device after 578 s at d 1127/4705: the scheduler grew c windows while rows were sparse and only shrank after a window ran long. Fix: remember the measured cost per row from the previous d slab, cap the next window at a predicted 0.4 s, thresholds 0.1/0.4 s (Q17 at 1e9 unchanged: 79.5 s, byte-identical). Retry: 1737 s on the 6700 XT (7323 dispatches), 4118043292 prime-norm points, CHECK 4 x split primes = 4118043292 EXACT MATCH. Work per d slab peaks at d about 0 (the plane through the apex of the cone of totally positive elements), not in the middle of the d range.

Scored with ct_hecke_quartic.py 1e11 17 and ct_hecke_qdelta.py 17 (QTDIR=tgpu): ring-0 slope 1.162 (H1 <= 1.32 passes, H2 >= 1.36 fails), [48,64) delta +2.49 (H1 <= +2.55 passes, H2 >= +2.60 fails) => H1. Top-bin delta by decade: +1.67, +2.09, +2.37, +2.49. Ring slopes at 1e11: 1.162 / 1.159 / 1.237, rms 0.067-0.070, ring-averaged delta +1.62 / +1.62 / +1.47 (1e10: +1.37 / +1.50 / +1.41). Caveats: the slope is not monotone in X (0.97, 1.12, 1.26, 1.16), so the C19 phrase 'slope drifts up with X' is withdrawn; the offset has not shrunk; the strict slope band of the I11b registration is still missed. One field, one X above 1e10.

## 2026-12-06 - Cell-window correction (I21, exploratory) and the quintic prediction (I22, pre-registered)

While writing the rank-4 prediction I noticed that the rank-3 excess S/pred rises with |m| like sinc^-2 of the cell size, so I modelled the histogram as nearest-grid-point sampling of the structure factor: S_cell(m) = sum_{k in {-1,0,1}^r} prod_j sinc^2(m_j/M + k_j) pred(m + M k), remainder weight 1. No free parameter. ct_hecke_torus.py (new, degree-generic; reproduces ct_hecke_quartic.py exactly in plain mode: Q17 1e10 slope 1.258/1.143/1.189, delta +1.37/+1.50/+1.41) scores it with MODEL=ngp. Q17 1e10: rms 0.067-0.071 -> 0.013-0.026, slope -> 0.90-0.98, delta -> +0.26/+0.44/+0.39, top-bin delta +2.1..+2.4 -> +0.1..+0.2. Q16 1e10: delta +1.37/+1.35/+1.18 -> +0.39/+0.41/+0.28. Cubic 733 1e10: delta +0.45/+0.39/+0.40 -> +0.19/+0.14/+0.17, rms 0.024-0.029 -> 0.011-0.020. So the 'rank offset' (+0.39 at rank 2, +1.4 at rank 3) is mostly the cell window; the intrinsic remainder is about +0.17 and +0.36. In-sample for the idea (found by looking at rank-3 and rank-2 residuals); recorded as I21 with a pre-registered re-score of the 16 cubics (not yet run).

I22: rank-4 prediction for Q(zeta_11)+ at 1e10 registered in ideas.md before any run (the 1e8 quintic histogram was not analysed). Model-only numbers from `ct_hecke_torus.py --model-only`: the window alone adds +1.8 to a plain delta at M = 32. Criteria A-D in the I22 row. Run is queued as Q6; Q5 (756 with null sets, tgpu, 1e10) started on the laptop at 13:41 after the old ctgpu run was killed on purpose for a rebuild.

## 2026-12-06 - I21 rank-2 re-score (pre-registered, PASSED) and Q5 (756 on the laptop GPU)

ct_hecke_ngp_cubic.py: the 16 cubic fields of C17 at 1e10, same binning as ct_hecke_delta.py. Plain reproduces +0.390 (sd 0.063). Nearest-grid-point model: mean delta +0.154 (sd 0.058, range +0.04..+0.24), ngp rms below plain rms in 16/16 fields, corr(delta, ln R) +0.35 (plain +0.33). All three registered criteria passed; with 733, 568, 756: mean +0.157, 19/19. Rank 1 and rank 0 not re-scored yet. The quintic (I22, Q6) is still the out-of-sample test of the rank dependence.

Q5: tgpu on the laptop RTX 4070, field 756 at 1e10 with the null sets: 2776 s, 455042165 prime-norm points, pass-0 counts match, histogram byte-identical (sha256 7f19505928...) to the CPU exact result out/ctgx/hist_CT756_1e10.bin. (The earlier attempt with the old ctgpu was killed on purpose to rebuild.)

rank 0 check of I21: ct_hecke_ngp_1d.py on out/iq10/hist_D4_1e10: ngp == plain (deltas -0.162/-0.155/+0.362), as registered. Corrected offset ladder by rank: +0.07, +0.17, +0.15 (16 cubics), +0.36; rank 2 is not above rank 1 within the rank-1 spread. Histograms for the other rank-0 fields and all rank-1 fields no longer exist on disk (only D4's .bin survived); regenerate after the quintic.

## 2026-12-06 - I21 ranks 0 and 1: regenerated and re-scored (registered; no change)

Regenerated the missing histograms at X = 1e10 on the desktop: angles (GPU, RX 6700 XT) for D = -3, -7, -11 (68, 85, 73 s) and realquad (8 CPU threads) for d = 2, 5, 13, 29, 3, 7 (234, 219, 303, 297, 275, 340 s); every run's prime counts match; output in out/iq10_re and out/rq10_re (about 4 GB of .bin, untracked). ct_hecke_ngp_1d.py: ngp == plain to three decimals in all 9 fields. Rank 0 mean +0.089 (sd 0.142) = C23; rank 1 mean +0.174 (sd 0.447) = C22. Corrected ladder +0.07, +0.17, +0.15, +0.36. Fixed the I21 pointers on C22/C23, which had wrongly said the window explains their offsets.

## 2026-12-06 - Second literature pass for C1 (nothing found; novelty unchanged)

Eight searches and three subagent page reads. New items: Lester-Waxman-Yesha 2609.23214 (lattice points in narrow sectors of Z^2, proves the Chen et al. lower-order term for lattice points, no primes or units), Holm 2309.10018 (one-level density, imaginary quadratic class number 1, constant has log sqrt|D| - log 2 pi but no digamma/conductor term), Baier 2307.03513 and Baier-Molla 2509.03657 (counts, not variance), and a snippet-level hit on arXiv 1211.3256 (prime ideals equidistributed on the (n-1)-torus, first order only). No variance result for unit rank >= 1 and no D or regulator dependence found. Limits: PDFs unreadable, HTML truncated near 40k characters, 2105.02492 unresolved. See section 5 of ideas.md.

## 2026-12-06 - I22 quintic Q(zeta_11)^+ at 1e10: scored against the registered criteria

tgpu on the laptop RTX 4070, prime set only, M = 32: 455052411 prime-norm points in 2483 s; 5 x 91010482 + 1 = 455052411 exactly (split-prime count by a sieve to 1e10), so the run is valid. Scoring with ct_hecke_torus.py, window [4,16), 8 bins, rings 0-2: ngp rms 0.045/0.046/0.047, slope 0.797/0.815/0.804, delta +0.84/+0.85/+0.79, top-bin delta -0.06/+0.01/+0.23, S/pred 1.10; plain rms 0.118, slope 1.10/1.11/1.08, delta +2.65/+2.61/+2.48, S/pred 1.32. Criteria: A strict band missed (rms > 0.04, ring-0 slope 0.797), fail line not crossed; B passed (+0.83 in [0.15, 1.1], above the +0.55 point); C passed; D delta passed, slope missed. Offset ladder +0.07, +0.17, +0.15, +0.36, +0.83. delta falls with |m| (+1.6 at |m| 4-6, about 0 at 13-16): unexplained low-|m| excess, also present at rank 3. The K = 1 aliasing truncation is the likely source of the slope mismatch (to test: K = 2).

## 2026-12-06 - Quintic K = 2 check; Baier-Molla read

ct_hecke_torus.py now takes K from the environment. Quintic with K = 2 aliasing shifts (post-hoc, exploratory): slope 0.825/0.839/0.823, rms 0.050, delta +1.02/+1.01/+0.92, top-bin +0.29..+0.47; K = 3 stopped (about 40 min). Rank 3 at K = 2: Q17 +0.28/+0.44/+0.38, Q16 +0.45/+0.46/+0.31 (K = 1: +0.26/+0.44/+0.39, +0.39/+0.41/+0.28). The truncation fixes the slope, not the rms; rank-4 offset +0.83 (K = 1) to +0.98 (K = 2).

Baier-Molla 2509.03657 (subagent read of the arXiv HTML, partly summarised): fixed-width sectors on the same hyperbolic coordinate, Hecke characters |s1/s2|^(iv) with v = pi (n + rho)/ln eps = our t; Bombieri-Vinogradov at level 1/5 (v1) or 1/4 (v2), a mean-square large sieve over the family, no variance, small sectors left to zero-density estimates. Added to section 5 of ideas.md.

Parity check of the low-|m| excess (ct_parity_ngp.py): the excess is present in all 16 parity classes at rank 4 and all 8 at rank 3, with a modest class spread (0.1-0.3), so the neglected sign characters are not its source. Open suspects: the remainder-weight = 1 assumption, and a genuine lower-order term (I18).

Remainder-weight test (registered in ideas.md before the run): REM=local and REM=alias in ct_hecke_torus.py make the quintic fit worse (lowest-bin delta +1.63 -> +2.06 / +2.05, ring-averaged delta +0.83 -> +1.99 / +1.91, rms 0.045 -> 0.088 / 0.084), so the leftover-weight = 1 assumption is not the cause of the low-|m| excess; my registered magnitudes (changes under 0.3 / 0.2) were too small because the leftover weight is about 8% at |m| 4-7 for M = 32. Remaining candidate: a genuine lower-order term (I18); untried: carry the offset inside the aliasing convolution.

Offset inside the aliasing sum (ct_hecke_offalias.py, registered beforehand): fitted constant d0 +0.93 (quintic), +0.40 (Q17, Q16), +0.17 (733); rms halves at every rank (quintic 0.046 -> 0.024). Quintic lowest-bin residual +1.6..+2.2 -> +0.7..+1.3 (ring 2 above the registered +1.0 line) and top-bin -0.8..-0.5 (rings 0-1 outside +-0.5): the offset is a decreasing function of |m|, not a constant. Ladder of constant offsets by rank 0-4: +0.07, +0.17, +0.17, +0.40, +0.93.

## 2026-12-06 - I18 started: the gamma-factor part of the offset

Diagonal of the explicit formula for a single character: sum_rho 1/|rho|^2 = 2 sum Re(1/rho) = 2 Re Lambda'/Lambda(1, chi) = ln D + sum_i [Re psi(1/2 + i t_i/2) - ln pi] + 2 Re L'/L(1, chi), i.e. the digamma at s = 1, not at s = 1/2 as in the law. ct_gamma_shift.py: the difference G(m) is +0.04 (rank 2), +0.09..+0.12 (rank 3), +0.31 (rank 4), falling with |m|, about 25-35% of the fitted constants d0 (+0.17, +0.40, +0.93). Right sign, trend and growth with rank; not the whole offset. Remaining: the L'/L(1, chi_m) term (small-angle ideals) and the ring factor |1 - 2^-rho|^2.

Ring-factor step (registered in 37aba13 before computing). Sanity check of the formula on the zeros of the odd character mod 3 (out/_ring_sanity.py): numeric 0.123 vs formula 0.120 (tolerance 0.05); I had written the even character mod 5 in the registration, the odd mod 3 was used instead, same tolerance. ct_ring_conductor.py: bin-averaged Delta_ring = ln C_ring - ln C_law is +0.12 (733), +0.35 (Q17), +0.28 (Q16), +0.94 (quintic) against fitted d0 +0.17, +0.40, +0.40, +0.93 and G +0.04, +0.12, +0.09, +0.31. Registered rule (within 0.3 at every field, above G at every field): passed. It falls with |m| at every field (quintic 1.60 -> 0.49). Caveats: d0 depends on the K=1 aliasing treatment; per-bin profile not scored yet (quintic top bin +0.49 vs measured residual about 0 to -0.5). Next: put ln C_ring into the scorer and compare per bin.

## 2026-12-06 - I20: layered Buchstab model of S_R, registered test FAILED

ct_i20_layers.py. The layer weights are correct (sum g_k(1)/k! = u omega(u) to three decimals; w_1 = q), but S_R = sum w_k pred^k / k! gives b_eff 1.0-1.3 against the measured 0.96-4.34 (C18) at u = 1.99-4.42. Implied |A_R|^2/|A_1|^2 = a pred^(b-1)/q = 0.36 (u = 2.95) and 0.06 (u = 4.42): layers k >= 2 cancel most of the prime layer, so mean-square additivity is the wrong assumption. Next: A_R = sum_d mu(d) chi(d) A_all(ring/d).

## 2026-12-06 - I20 cross-spectrum of prime and composite layers (registered, PARTIAL)

ct_i20_cross.py (out/i20_cross.log), fields 7 and 148, X = 1e9. Bin-averaged coherence kappa = -0.6..-0.7 (z = 100), -0.4..-0.5 (z = 1000), -0.26..-0.35 (z = 5000): partial against the registered -0.7 / -0.7 / -0.5, nothing past the fail line. In the lowest |m| bin (pred about 0.3) the composite layer is almost exactly minus the prime layer (kappa = beta = -0.96 at z = 100); the opposition fades as pred rises and at pred 0.85 the layers add (|A_R|^2/|A_1|^2 about 2). My registered 'more negative at larger |m|' was wrong, pred rises with |m|; read against pred it holds.

## 2026-12-06 - I18 per-bin scoring of the ring-factor conductor: PASSED

CONDUCTOR=ring in ct_hecke_torus.py (NGP, K = 1, leftover weight 1, no free parameter). rms: quintic 0.045-0.047 -> 0.009-0.014, Q17 0.013-0.026 -> 0.008-0.009, 733 0.011-0.020 -> 0.006-0.015 (9 of 9 lower). Mean offset: quintic +0.8 -> +0.01, Q17 +0.26..+0.44 -> -0.06..+0.11, 733 +0.14..+0.19 -> +0.02..+0.07. Quintic low bin +1.63 -> +0.11, top bin -0.06 -> -0.40 (inside +-0.7). All three registered criteria met at all fields. Misses: quintic top bin, 733 ring 2 low bin +0.83, quintic slope 0.92-0.95. Not done: family average (Ratios), ranks 0 and 1, the 16-cubic cohort. (Two copies of ring_perbin.sh ran at once by mistake and wrote to the same log; the content is intact because the runs are deterministic, and Q17 / 733 were rerun on their own logs.)

## 2026-12-06 - I23 large-prime cost model (kn_yield.py): P1, P2 passed, P3 missed by 0.009

N = k 2^n + 1, 300 odd k, n in [1000, 3000), sieve to 1e5, base-3 Fermat on 59932 survivors (931 probable primes, 290 s on 4 processes). P(prime | survives z) matches e^gamma ln z / ln N to 0.96-0.97 at z = 1e2..1e5 (+-0.033). Terciles by predicted k-weight: 2.39x survivors per candidate (predicted 2.64) but primes per test 0.94 of the bottom tercile: k choice saves sieve work, not tests. Spearman 0.791 (registered > 0.8). So at record sizes tests per prime = ln N / (e^gamma ln z); only the sieve depth helps, logarithmically.

## 2026-12-06 - Literature screen: parity / Liouville sums over ideals with Hecke characters

Three searches (Liouville/Moebius over ideals with Hecke characters; Moebius cancellation on the unit torus; parity problem and Type I/II for number fields). Found classical partial sums of mu and lambda over ideals (Landau, Fujisawa-Minamide 1212.4348, Fujisawa 1305.6015) and the parity problem for Z and F_q[t]; found nothing on the variance of Moebius/Liouville Hecke-character sums over torus cells. Recorded in ideas.md section 5. Next (not yet registered): a Liouville-weighted histogram of the same enumeration and a comparison of its variance with the prime law.

## 2026-12-06 - I24 Liouville parity probe: the sign layer is exactly random (S = 1.00)

cubictorus --liouville (smallest-factor table, signed i32 histogram, Omega checked against trial division for odd n <= 2e6: 0 mismatches), cubic fields 7 and 148 at X = 1e9, rings 0-2, 15 bins of |m| in [8, 512). S_lam = |sum lambda(N a) e(m.theta)|^2 / N = 1.00 +- 0.05 in every bin, slope against pred about 0, ring 0 and ring 2 within 3%, while the prime sum is S_p = pred (0.26-0.93). P1, P3 passed; P2 (S_all < 0.05) failed above |m| of about 70-170 (S_all rises to 0.3-1.2 near the Nyquist frequency; lattice discrepancy, not tested further). The sign layer carries no angular rigidity: consistent with the parity barrier. Side note: zero-mode sum of lambda is negative (up to 9 sigma at field 148).

## 2026-12-06 - I25 diagonal model of the rough-set sum: exponent passes, amplitude fails

Exploratory fit: variance of the plain sum over all odd-norm ideals S_all = c (C/N)^alpha, alpha 0.45-0.48, c 0.35-0.48 (scatter factor 1.4-1.9). Registered model (c = 0.5, alpha = 0.5, independent d-terms, A_R = sum_d mu(d) chi(d) A_all(x/Nd)): b_model = 3.90, 2.27, 1.74, 1.53, 1.43 against measured 4.34, 2.42, 1.56, 1.12, 0.96 at z = 100 ... 28000 (inside 0.7 each), but S_R is 4-40x too large (0 of 15 bins within a factor 2 at every z; exceeds 1 for z >= 1000, pred >= 0.55). The d-terms add coherently, not as random phases. Post-hoc: (meas/model) ln^2 z is roughly constant (4.4-6.2); to be registered and tested on field 148 next.

## 2026-12-06 - I26 one-constant amplitude, tested on field 148: PASSED

S_R = (5.4/ln^2 z) (1/P_z) sum_d Nd^-1 min(1, 0.5 sqrt(C/N_all(x/Nd))); constant fitted on field 7 only. Field 148, ring 0, X = 1e9: 15/15 bins within a factor 2 at z = 100, 1000, 5000; model/measured 0.91-1.19; b_model 3.93, 2.25, 1.74 vs 4.01, 2.37, 1.56. Replaces the fitted a(u), b(u) of C20 by a computable formula. No derivation of the 5.4/ln^2 z; the S_all constants were fitted on both fields' I24 data; two cubic fields, X = 1e9, ring 0 only.

## 2026-12-06 - I27 confirmation of the I26 formula at X = 1e9: shape passes, amplitude fails

22 cases (ring 1 of fields 7 and 148; fresh fields 321, 404, 473; z = 100, 1000, 5000; rings 0-1). b_model within 0.7 of the measured b in 22 of 22. Amplitude: 14 of 22 cases with >= 12/15 bins within a factor 2 (registered 90%), 8 cases below 8/15, median model/measured 1.71. Fields 7 and 148 ratio about 1.0; 404 about 1.7; 321 and 473 about 2.5. The overshoot tracks the ideal density rho = kappa_odd (0.26-0.27 vs 0.37-0.50), about (rho/0.268)^1.6, collinear with R/sqrt(D) so not separable with 5 fields (exploratory). The sqrt(C/N) law for all ideals transfers (alpha 0.445-0.498 on the three new fields). The I26 amplitude 5.4/ln^2 z is therefore field-dependent; I26's pass was two fields at one rho.

## 2026-12-06 - I28 rho-dependent amplitude rule: PASSED on three fresh fields

Rule registered before any data (af8f292): amplitude = 5.4 (0.268 / rho)^1.6 / ln^2 z in the I26 formula (exponent and pivot fitted afterwards on fields 7, 148, 321, 404, 473). Fresh fields 316 (rho 0.220), 785 (rho 0.512), 568 (rho 0.255), X = 1e9, z = 100, 1000, 5000, rings 0-1, 18 cases. Result: 18 of 18 cases with >= 12/15 bins within a factor 2 (criterion 90%), none below 8/15, median model/measured 0.95 (10-90%: 0.76-1.08); b_model within 0.7 of measured in 18 of 18 (model high by 0.0-0.4). Control without the rho factor: 12 of 18, six cases below 8/15 (all of field 785, overshoot x2.5-3.0), median 0.88 with 10-90% range 0.64-2.99. In-sample reference on 321/404/473: 14 of 14, median 0.99. Caveats: rho is collinear with R/sqrt(D) across the 11 fields, so this shows rho or a collinear quantity carries the amplitude; the exponent 1.6 and pivot are empirical (two fitted numbers plus the 5.4 from I26), with no derivation of rho^-1.6 / ln^2 z; X = 1e9 and cubic fields only; fresh fields cover rho 0.22-0.51. Also this session: the ledger and claims tables in ideas.md and NOTE_conductor_law.md were mangled by bare `|m|` pipes and drifted columns; repaired (d925ed4) and check_ideas.py now checks column counts.

## 2026-12-06 - Checkpoint and pivot

Documented the state of the prime-pattern work (README summary and status list, ideas.md section 0b): a measured, partly derived description of how primes and sieve survivors sit on the unit-log tori, and no speed-up for sieving or prime finding. Pivot, at the user's request: look for where new math could find factors faster; registered as I29 onwards with literature checks first.

## 2026-12-06 - I29 factoring screen (a): small factors of special-form numbers

Three standard searches (sr2sieve / srsieve, mfaktc / mfakto, GPU sieves and GPU ECM): the area is mature and GPU-optimised (BSGS discrete-log sieves for k 2^n + 1, 2kp + 1 candidate sieves with q = 1, 7 mod 8 for Mersenne, ECM on graphics cards since 2009). Our one new-math idea, power-residue pre-filters beyond q = +-1 mod 8, is killed by cost: the test needs an exponent about (q-1)/l, about 78 squarings at q about 2^80, against 27 for 2^p mod q at p about 1e8. No run made. Remaining options: (c) smooth-norm regularity per torus cell (our data, long shot) or (b) wgpu ECM (engineering).

## 2026-12-06 - I30 smooth-norm points vs random thinning: P1 passed, P2 failed, new claim C28

Added `--smooth` and `--hash-control` to `cubictorus` (y-smooth counts per torus cell from the spf table; a hash-of-norm thinning as control). Fields 7, 148, 316, X = 1e9, rings 0 and 1, y = 1e6, 31623, 1000, 178 (u = 1.5, 2, 3, 4). S_sm - S_thin over the four lowest |m| bins: -0.29..-0.39 (u = 1.5), -0.59..-0.69 (u = 2), -0.58..-0.69 (u = 3), -0.16..-0.36 (u = 4); P1 12/12 passed; P2 (gap closes at u >= 3) failed 0/12, the gap is largest at u = 3. Highest four bins: within +-0.05 at u <= 3, S_sm above S_thin by +0.22..+0.36 at u = 4. Hash-thinning control matches S_thin (rms 0.014-0.065). Smooth-norm points are therefore much flatter over the torus than Poisson, so there is no angular region to favour in an NFS sieve; no yield or speed-up follows. Mechanism not derived. Data `out/i30`, `out/i30hc`; logs `out/i30_smooth.log`, `out/i30_control.log`.

## 2026-12-12 - I31 step 0: the zero-mode Liouville lead is the Polya main term; sweep registered

The I24 side note (zero-mode sum of lambda negative, 9 sigma on field 148) is explained: F(x) = sum of lambda(N) over odd-norm points scales as -c sqrt(x) in all eight fields with data (field 7 cumulative F/sqrt(x) -2.90, -2.93, -2.57, -2.80; field 148 -10.4 ... -9.2), and for field 7 the parameter-free prediction kappa^(2) sqrt(x) / zeta_K^(2)(1/2) = -2.744 matches the fitted -2.80; the predicted odd-norm ideal density 0.26275 matches the count 0.26272. Not a lead. Registered the wide low-volume sweep (I31): about 60 cubic fields, X = 1e7 and 1e8, many sets, discovery/hold-out split, fixed flag rule, three bets (Omega layers flatter than thinning, residue classes null, squarefree flatter), hash-thinning control.

## 2026-12-12 - I31 sweep: Omega layers flatter than thinning, congruence sets lattice-rigid, no lead

36 validated cubic fields (18 discovery / 18 hold-out; 54 of 90 candidates failed the exact count check), X = 1e7 and 1e8, 27 sets per run from one factorisation per point. Results: lambda = +-1 sets are exactly thinning (D within 0.007); Omega = 2..5 layers are flatter than thinning by 0.2-0.3 (B1 passed, same direction as C28); residue classes mod 3, 4, 5, 8 are lattice-rigid (S = 0.01-0.04 vs S_all 0.005-0.012 vs thinning 0.5-0.8) because the norm form is periodic mod q, so my null bet B2 failed in all 12 classes; squarefree is likewise lattice-rigid (B3 passed with a far-too-weak threshold). New claim C29. Only the mod-3 sets correlate with a covariate (ideal density rho, -0.63..-0.74), expected from how 3 splits. No lead for faster prime or factor finding. Suggested follow-ups: the sublattice-coset model for rigidity of small-index congruence sets, and whether it extends to the z-rough set at small z.

## 2026-12-12 - I32 independent-coset model of the congruence sets: FAILED

Model: S_set / S_all = A (1 - d) q^b with b = 3 alpha about 1.4, A = 1 (cosets of q Lambda with independent phases). Fit on 18 discovery fields at X = 1e8: A = 2.36, b = 0.41; hold-out 56% of 432 cases within a factor 1.5 (need 90%), X-dependent exponent (0.84 at 1e7, 0.47 at 1e8). Measured S_set / S_all = 2.0, 2.2, 3.6, 4.3 for q = 3, 4, 5, 8, far below the independent-phase prediction, so the cosets are strongly correlated (translates of one lattice). C29 stays descriptive; the coset route for S_R gets no support.
