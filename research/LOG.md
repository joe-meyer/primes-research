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
