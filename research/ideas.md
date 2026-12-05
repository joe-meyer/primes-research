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
| L8 | Number-variance conjecture for Gaussian primes in sectors (angular distribution of prime ideals). Proposed analogue in number fields: universal deviation factor, independent of the field. | CONJ | Rudnick-Waxman; Kuperberg-Rodgers-Roditty-Gershon (as summarised by a search, not yet read). **Closest prior art to our torus work.** |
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
| C3 | The one-parameter law dy = a + s ln(D/R^2) *extrapolates*: s fitted on cyclic fields only (0.76) is biased high; refit s = 0.38 +- 0.10. | REFUTED | All 7 out-of-sample fields shallower than predicted by 0.5-0.9 | 12:25, 13:20 |
| C4 | Neighbour-conditional dependence: corr(prime, neighbours' excess) about -1e-3 at X=1e9, about -3e-4 at 1e10 (R^2 ~ 1e-6 -> 1e-7); hit-rate gain <= 0.3% and needs the neighbours already tested. Not usable for search. | NULL (for search); EMPIRICAL (as a weak repulsion) | 4-23 sigma vs redraw null | 12:05, 13:20 |
| C5 | No XOR bitmask of the binary representation correlates with primality beyond residues mod small primes and the smooth 1/ln n density. | NULL | 6.7e7 masks, max z 5.5 at Z=400 | 14:20 entry |
| C6 | Ulam-type layouts (square/hex spiral, triangle, 3D shells) only redistribute the same power; they change visibility, not information. | NULL | Parseval check, random-permutation control | 14:45 entry |
| C7 | A formula fitted to the first 20 primes predicts none of primes 21-1000 exactly (0-3 hits of 980); smooth models track the density only (Cipolla best, ~6 index error). | NULL | 8 models | 15:30 entry |
| C8 | Base study: base 34 scored best, but digits only carry divisibility (no base-specific structure beyond it). | NULL / KNOWN | See REPORT section 1 for the exact statistic | REPORT |
| C9 | Float-norm artefact: float products lose integer accuracy for large regulators near X = 1e10, so fields 564, 404, 469, 785 (and 473 slightly) are unconfirmed until exact-norm reruns finish. | CAVEAT | Exact reruns running on host1/host2 | pending |

---

## 2. Idea grid

Effort: **Low** < 1 h on existing data; **Medium** ~ a day of code + hours of compute; **High** multi-day or new infrastructure.
Novelty odds are our honest guess *after* the literature check in section 5. All compute on host1/host2.

| ID | Idea | Branch | Prior art | Novelty | Effort | State | Next action |
|---|---|---|---|---|---|---|---|
| I0 | **Read Rudnick-Waxman and Kuperberg-Rodgers-Roditty-Gershon, and compare their statistic to our dy.** Our rank-2 torus box variance may be the real-cubic analogue of their sector variance. | Number fields | Found: overlaps | - | **Low** | PRIOR-ART | Do first; may lower the novelty of C1 or give us a theory prediction. |
| I1 | Regress dy on ln(kappa) (zeta residue) using the 13 fields; then test whether kappa alone explains the field dependence. | Number fields | No direct paper found; kappa bounds (Garcia-Lee etc.) exist, none linked to prime-ideal variance | Medium | **Low** | PLANNED | After exact reruns land; prediction below. |
| I2 | Beurling lab: synthetic prime systems with the same density but controlled multiplicative structure; see which of dy, Walsh, neighbour statistics respond. | Beurling | No Cramer-variance-for-Beurling paper found (one search, not exhaustive) | Medium | **Medium** | PRIOR-ART | Build generator; reuse the dy pipeline at 1e9. |
| I3 | Function-field calibration: run the torus/neighbour tests for irreducibles in F_q[t], where large-q Bateman-Horn is a theorem. | Function fields | Entin proves the large-q limit only | Medium | **Medium** | PRIOR-ART | Small-q regime is where numerics can say something new. |
| I4 | Prime-rich polynomial search: rank quadratic/cubic forms by Bateman-Horn constant, verify by sieve. | Bateman-Horn | Rivin's experiments; Euler/Heegner (constant ~3.3); records exist; active hobbyist work on mersenneforum (section 7) | Low-Medium | **Low-Medium** | PRIOR-ART | Constant-factor gain only. **Rule:** always compare against an equally pre-sieved random baseline (L12). Forum precedent: predict each polynomial's multiplier from its modular roots *before* counting fresh windows. |
| I5 | Gowers U^k norms of the W-tricked prime indicator. | Additive combinatorics | Heavy | Low | **Low-Medium** | INBOX | U^2 is covered by C5. |
| I6 | Compare dy variance to GUE/RMT predictions. | RMT | Heavy | Low | **Medium** | INBOX | Hard part is deriving the prediction. |
| I7 | Scan simple dynamical sequences for Mobius/prime correlation. | Ergodic | Heavy, L10 conjectures none exist | Low | **Medium** | INBOX | Open-ended. |
| I8 | Structured families (Mersenne-like, elliptic-curve Lucas-Lehmer) with a fast deterministic test. | Prime hunting | Known, active | Medium | **High** | INBOX | Only idea aimed at real search speed. |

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
  class C1,C2,C3,C4,C5,C6,C7,C8,C9 ours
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
| E7 | Exact-norm reruns (621, 404, 733, 568, 756) | **Running** on host1/host2 | C9, C2, C3 | pending |

---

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
  possibly related; exact paper not confirmed). Nothing found on boxes on the unit-log torus of a totally real cubic field.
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
