# Overnight research plan (started 2026-12-05 00:07 ET, stop 07:00 ET)

Goal (user): find unexplored connections between primes and other branches of mathematics, patterns
(graphical or otherwise) that bear on prime gap ranges or on finding primes / improving sieves, and
answer the base question (are primes only prime in base 10?). Check prior art first; do not go down a
path that is already done unless it connects to something unexplored.

Rules I am following
- Every claim is tested against a null model (Cramer, Granville sieve model at the same z) before it is
  called a pattern; a result is "interesting" only if primes differ from the null.
- Prior art is searched before a path is run; the result is logged here.
- Desktop (RX 6700 XT): CPU work capped (<= 6 threads, below-normal priority), GPU work in short slices;
  it hard-reset on 2026-12-04 (WHEA machine check) under all-core load. Heavy jobs go to the laptop (RTX 4070).
- Results are committed as they land; README.md carries the findings, research/LOG.md the timeline.

## Prior-art summary (searched 2026-12-05 00:07 ET)
| Topic | What is known | Consequence |
|---|---|---|
| Base dependence | Primality is base-independent. Digit-based theorems: sum of digits of primes equidistributed (Mauduit-Rivat, 2010); primes with a missing digit exist for large bases (Maynard); binary digits can be prescribed for a positive proportion (Bourgain); base 2 missing digit reduces to Mersenne-type problems. | Answer the base question with theory + a measurement; no digit "pattern" expected beyond divisibility by factors of b, b-1, b+1. |
| ML on primes | Several papers; most report accuracy without a baseline; 2024 XGBoost study finds location prediction unreliable. No paper found that uses a sieve-model null as the ceiling. | A null-ceiling framing is the only novel angle; Dirichlet's theorem already implies single-number features carry no information beyond the wheel, so use it for gaps, not primality. |
| Gap entropy / compressibility | Theory (Kolmogorov, incompressibility preprints), residue-gap dynamics (positive KS entropy, forbidden patterns). No direct empirical conditional entropy of gaps given the wheel residue against a null found. | Run it: bits of information about the next gap available from p mod M, real vs Granville. |
| Visibility graphs | Done for d-primes (Mayer-Monteiro 2020); ordinary primes not found. | Low value (degree distribution depends only on marginal + weak correlations, which the sieve model reproduces); only if time. |
| Arithmetic topology | Primes as knots, Legendre symbol = linking number, Rédei symbol = triple linking (Mazur, Morishita). No computational work found. | Conceptual, no route to sieving found; log as a lead. |
| Sieves | primesieve (wheel 210, segmented, bucket for large primes) is the practical limit; no practical sublinear sieve. | No sieve speed-up expected from pattern-finding; engineering only. |
| Primes in other number systems | Hecke/RMT picture (Rudnick-Waxman, Chen et al.) for Z[i]; our own work extends it to nine imaginary quadratic fields (2 ln K + ln Q law). | The one live thread; finish class number > 1, then consider quaternions / real quadratic fields. |

## Workstreams
- W0  finish the class-number > 1 test (running on laptop + desktop) -> README, commit.
- W1  base study: information about primality in the last k digits of base b; digit-sum / alternating-sum tests;
      which bases give the most free sieving; leading-digit effect. (numpy, one thread)
- W2  gap-range predictability: entropy of the next gap given p mod M (M up to 510510) and previous gaps,
      real vs Granville null at 1e9..1e13; plus a residue-class heat map of the next gap. (numpy)
- W3  (stretch) other number systems: quaternion (Hurwitz) prime directions on S^3, or real quadratic fields.
- W4  leads that were checked but not run, with reasons.
