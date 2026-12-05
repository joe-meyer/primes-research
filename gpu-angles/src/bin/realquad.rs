//! Hyperbolic angles of prime ideals in real quadratic fields Q(sqrt d) of class number 1.
//!
//! Ring of integers O = Z[w], w = sqrt(d) (d = 2, 3 mod 4) or (1 + sqrt d)/2 (d = 1 mod 4). For alpha = a + b w let x = s1(alpha) = a + b w1,
//! y = s2(alpha) = a + b w2 (w1 > w2). A prime ideal of norm p corresponds to exactly one generator alpha with x > 0 and 1 <= |x/y| < eps^2
//! (eps = the fundamental unit > 1; multiplication by eps rescales x/y by eps^2, and -1 fixes the sign of x). The "angle" is
//! u = ln(x/|y|) in [0, 2 ln eps), mapped to phi = pi u / ln eps in [0, 2 pi) (the Hecke characters are e^{i k phi}).
//! Conjugation swaps x and y and maps u -> 2 ln eps - u (the mirror symmetry, as for imaginary quadratic fields).
//! Per row b > 0 the admissible a form (up to) two intervals, from the exact inequalities
//!    y > 0:  s k < x <= (s + sqrt(s^2 + 4X)) / 2,                      k = eps^2/(eps^2 - 1), s = b sqrt d
//!    y < 0:  max(s/2, (s + sqrt(s^2 - 4X))/2 if s^2 > 4X) <= x < s eps^2/(1 + eps^2).
//!
//! Same output format as `angles` (hist_*.bin as [ring][set][bin] u32 + .json), so `arcvar` works on it. Sets: 0 = primes, 1.. = Granville models.
//!
//! Usage: realquad --d 2 --x 1e10 [--bins-log2 22] [--rings 6] [--z 100,1000,2154] [--threads 16] [--seed 1] [--out ../out/rq] [--check]

use std::sync::atomic::{AtomicU32, AtomicU64, Ordering};
use std::thread;
use std::time::Instant;

use gpu_angles::{primes_up_to, sieve_band};

fn arg(args: &[String], k: &str, d: &str) -> String {
    args.iter().position(|a| a == k).and_then(|i| args.get(i + 1)).cloned().unwrap_or(d.to_string())
}

fn isqrt_u128(n: u128) -> u128 {
    let mut r = (n as f64).sqrt() as u128;
    while r * r > n {
        r -= 1;
    }
    while (r + 1) * (r + 1) <= n {
        r += 1;
    }
    r
}

/// (a, b) of the fundamental unit > 1 and its norm sign, by searching b = 1, 2, ...
fn fundamental_unit(d: i64) -> (i64, i64, f64) {
    let sd = (d as f64).sqrt();
    let (w1, _w2) = if d % 4 == 1 { ((1.0 + sd) / 2.0, (1.0 - sd) / 2.0) } else { (sd, -sd) };
    let mut best: Option<(i64, i64, f64)> = None;
    for b in 1..4_000_000i64 {
        for sign in [1i128, -1i128] {
            let cand: Option<i128> = if d % 4 == 1 {
                // a^2 + a b + c b^2 = sign, c = (1-d)/4  ->  a = (-b + sqrt(b^2 d + 4 sign)) / 2
                let disc = (b as i128) * (b as i128) * (d as i128) + 4 * sign;
                if disc < 0 { None } else {
                    let r = isqrt_u128(disc as u128) as i128;
                    if r * r == disc && (r - b as i128) % 2 == 0 { Some((-(b as i128) + r) / 2) } else { None }
                }
            } else {
                // a^2 = d b^2 + sign
                let v = (d as i128) * (b as i128) * (b as i128) + sign;
                if v < 0 { None } else {
                    let r = isqrt_u128(v as u128) as i128;
                    if r * r == v { Some(r) } else { None }
                }
            };
            if let Some(a) = cand {
                let eps = a as f64 + b as f64 * w1;
                if eps > 1.0 + 1e-9 && best.map_or(true, |bb| eps < bb.2) {
                    best = Some((a as i64, b, eps));
                }
            }
        }
        if best.is_some() {
            break;
        }
    }
    best.expect("no fundamental unit found")
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let d: i64 = arg(&args, "--d", "2").parse().unwrap();
    let x: u64 = arg(&args, "--x", "1e10").parse::<f64>().unwrap() as u64;
    let bins_log2: u32 = arg(&args, "--bins-log2", "22").parse().unwrap();
    let rings: usize = arg(&args, "--rings", "6").parse().unwrap();
    let zs: Vec<u32> = arg(&args, "--z", "100,1000,2154").split(',').filter(|s| !s.is_empty()).map(|s| s.parse().unwrap()).collect();
    let seed: u64 = arg(&args, "--seed", "1").parse().unwrap();
    let out_dir = arg(&args, "--out", "../out/rq");
    let check = args.iter().any(|a| a == "--check");
    let threads: usize = arg(&args, "--threads", "0").parse().unwrap();
    let threads = if threads == 0 { thread::available_parallelism().map(|n| n.get()).unwrap_or(8) } else { threads };
    let t0 = Instant::now();

    let sd = (d as f64).sqrt();
    let one_mod_4 = d % 4 == 1;
    let (w1, w2) = if one_mod_4 { ((1.0 + sd) / 2.0, (1.0 - sd) / 2.0) } else { (sd, -sd) };
    let disc = if one_mod_4 { d } else { 4 * d };
    let c_form = (1 - d) / 4;
    let norm = move |a: i64, b: i64| -> i64 { if one_mod_4 { a * a + a * b + c_form * b * b } else { a * a - d * b * b } };
    let (ua, ub, eps) = fundamental_unit(d);
    let ln_eps = eps.ln();
    let e2 = eps * eps;
    let kk = e2 / (e2 - 1.0);
    let mm = e2 / (1.0 + e2);
    let regulator = ln_eps;
    eprintln!("d = {d}, disc = {disc}, fundamental unit {ua} + {ub} w = {eps:.6} (regulator {regulator:.4}), X = {x:.3e}, {} threads", threads);

    // bitmaps over odd numbers n = 2i + 1 <= X
    let l_odds = (x + 1) / 2;
    let base = primes_up_to(((x as f64).sqrt() as u64) + 2);
    let pbits = sieve_band(0, l_odds, &base, true, threads);
    let small: Vec<Vec<u32>> = zs.iter().map(|&z| primes_up_to(z as u64)).collect();
    let rbits: Vec<Vec<u32>> = small.iter().map(|sp| sieve_band(0, l_odds, sp, false, threads)).collect();
    eprintln!("[{:.0}s] sieves ready ({} bitmaps of {:.0} MB)", t0.elapsed().as_secs_f64(), 1 + zs.len(), (l_odds / 8) as f64 / 1e6);
    let bit = |v: &Vec<u32>, n: u64| -> bool { let i = (n - 1) / 2; (v[(i / 32) as usize] >> (i % 32)) & 1 == 1 };

    let nz = zs.len();
    let sets = 1 + nz;
    let rings1 = rings + 1;
    let bins: usize = 1usize << bins_log2;
    let sdiff = w1 - w2; // x - y = b (w1 - w2): sqrt d if d = 1 mod 4, 2 sqrt d otherwise
    let b_max = (((x as f64).sqrt() * (eps + 1.0 / eps) / sdiff).ceil() as i64) + 2;
    let ring_of = move |n: u64| -> usize {
        let mut r = 0usize;
        let mut thr = x / 2;
        while r < rings && n <= thr {
            r += 1;
            thr /= 2;
        }
        r
    };
    fn gcd(mut a: i64, mut b: i64) -> i64 {
        a = a.abs();
        b = b.abs();
        while b != 0 {
            let t = a % b;
            a = b;
            b = t;
        }
        a
    }
    let hash = move |a: i64, b: i64, j: usize| -> u64 {
        let mut z = (a as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ (b as u64).wrapping_add(0xD1B5_4A32_D192_ED03).wrapping_mul(0xC2B2_AE3D_27D4_EB4F) ^ seed.wrapping_add(j as u64 * 0x632B_E5AB);
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    };

    // Visit every fundamental-domain lattice point (x > 0, 1 <= |x/y| < eps^2, |N| <= X) of odd norm >= 3 not dividing disc:
    // f(a, b, n, u) with u = ln(x/|y|).
    let visit = |row_lo: i64, row_hi: i64, f: &mut dyn FnMut(i64, i64, u64, f64)| {
        for b in row_lo..row_hi {
            let bf = b as f64;
            let s = bf * sdiff;
            let bw1 = bf * w1;
            let bw2 = bf * w2;
            // two intervals in x
            let mut spans: [(f64, f64); 2] = [(0.0, -1.0), (0.0, -1.0)];
            let xa_lo = s * kk;
            let xa_hi = (s + (s * s + 4.0 * x as f64).sqrt()) / 2.0;
            spans[0] = (xa_lo, xa_hi); // y > 0, x in (lo, hi]
            let xb_hi = s * mm;
            let mut xb_lo = s / 2.0;
            if s * s > 4.0 * x as f64 {
                xb_lo = xb_lo.max((s + (s * s - 4.0 * x as f64).sqrt()) / 2.0);
            }
            spans[1] = (xb_lo, xb_hi); // y < 0, x in [lo, hi)
            for (case, &(lo, hi)) in spans.iter().enumerate() {
                if hi <= lo {
                    continue;
                }
                let a_lo = (lo - bw1).floor() as i64;
                let a_hi = (hi - bw1).ceil() as i64;
                for a in a_lo..=a_hi {
                    let xx = a as f64 + bw1;
                    let yy = a as f64 + bw2;
                    // exact region test (the float bounds are only used to bracket)
                    if case == 0 {
                        if !(yy > 0.0 && xx > yy && xx / yy < e2) {
                            continue;
                        }
                    } else if !(yy < 0.0 && xx > 0.0 && xx >= -yy && xx < -e2 * yy) {
                        continue;
                    }
                    let nn = norm(a, b).unsigned_abs();
                    if nn < 3 || nn > x || nn % 2 == 0 {
                        continue;
                    }
                    if (disc as u64) % nn == 0 {
                        continue;
                    }
                    f(a, b, nn, (xx / yy.abs()).ln());
                }
            }
        }
    };

    // pass 0: counts per ring: [ring][0 = primes, 1.. = z-rough visible candidates]
    let next = AtomicU64::new(1);
    let chunk: i64 = 64;
    let counts: Vec<Vec<u64>> = thread::scope(|sc| {
        let hs: Vec<_> = (0..threads)
            .map(|_| {
                sc.spawn(|| {
                    let mut c = vec![0u64; rings1 * sets];
                    loop {
                        let lo = next.fetch_add(chunk as u64, Ordering::Relaxed) as i64;
                        if lo > b_max {
                            break;
                        }
                        visit(lo, (lo + chunk).min(b_max + 1), &mut |a, b, n, _u| {
                            let r = ring_of(n);
                            if bit(&pbits, n) {
                                c[r * sets] += 1;
                            }
                            for j in 0..nz {
                                if bit(&rbits[j], n) && gcd(a, b) == 1 {
                                    c[r * sets + 1 + j] += 1;
                                }
                            }
                        });
                    }
                    c
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let mut cnt = vec![0u64; rings1 * sets];
    for c in &counts {
        for (a, b) in cnt.iter_mut().zip(c) {
            *a += b;
        }
    }
    let total_primes: u64 = (0..rings1).map(|r| cnt[r * sets]).sum();
    eprintln!("[{:.0}s] pass 0: {} prime-ideal points; rough candidates (z={:?}): {:?}", t0.elapsed().as_secs_f64(), total_primes, zs,
        (0..nz).map(|j| (0..rings1).map(|r| cnt[r * sets + 1 + j]).sum::<u64>()).collect::<Vec<_>>());

    if check {
        // expected: 2 * #{odd primes p <= X, p does not divide disc, (disc/p) = 1}
        let mut split = 0u64;
        let pr = primes_up_to(x);
        for &p in &pr {
            let p = p as u64;
            if p == 2 || (disc as u64) % p == 0 {
                continue;
            }
            // Euler criterion for disc mod p
            let mut base_ = (disc as u64) % p;
            let mut e = (p - 1) / 2;
            let mut acc = 1u64;
            while e > 0 {
                if e & 1 == 1 {
                    acc = (acc as u128 * base_ as u128 % p as u128) as u64;
                }
                base_ = (base_ as u128 * base_ as u128 % p as u128) as u64;
                e >>= 1;
            }
            if acc == 1 {
                split += 1;
            }
        }
        eprintln!("CHECK: prime-ideal points {} vs 2 x split odd primes {} -> {}", total_primes, 2 * split, if total_primes == 2 * split { "EXACT MATCH" } else { "MISMATCH" });
    }

    // acceptance probability per (ring, model)
    let mut thr = vec![0u64; rings1 * nz];
    let mut floors = vec![f64::NAN; rings1 * nz];
    for r in 0..rings1 {
        for j in 0..nz {
            let cand = cnt[r * sets + 1 + j] as f64;
            let p = if cand > 0.0 { (cnt[r * sets] as f64 / cand).min(1.0) } else { 0.0 };
            thr[r * nz + j] = if p >= 1.0 { u64::MAX } else { (p * 18446744073709551616.0) as u64 };
            floors[r * nz + j] = 1.0 - p;
        }
    }

    // pass 1: histograms [ring][set][bin]
    let hist: Vec<AtomicU32> = (0..rings1 * sets * bins).map(|_| AtomicU32::new(0)).collect();
    let next = AtomicU64::new(1);
    let bins_f = bins as f64;
    thread::scope(|sc| {
        for _ in 0..threads {
            sc.spawn(|| loop {
                let lo = next.fetch_add(chunk as u64, Ordering::Relaxed) as i64;
                if lo > b_max {
                    break;
                }
                visit(lo, (lo + chunk).min(b_max + 1), &mut |a, b, n, u| {
                    let r = ring_of(n);
                    let mut bi = (u / (2.0 * ln_eps) * bins_f) as usize;
                    if bi >= bins {
                        bi = bins - 1;
                    }
                    if bit(&pbits, n) {
                        hist[(r * sets) * bins + bi].fetch_add(1, Ordering::Relaxed);
                    }
                    for j in 0..nz {
                        if bit(&rbits[j], n) && gcd(a, b) == 1 && hash(a, b, j) <= thr[r * nz + j] {
                            hist[(r * sets + 1 + j) * bins + bi].fetch_add(1, Ordering::Relaxed);
                        }
                    }
                });
            });
        }
    });
    eprintln!("[{:.0}s] pass 1 done", t0.elapsed().as_secs_f64());

    std::fs::create_dir_all(&out_dir).unwrap();
    let stem = format!("{out_dir}/hist_RQ{d}_{:.0e}", x as f64).replace("e+", "e");
    let raw: Vec<u8> = hist.iter().flat_map(|a| a.load(Ordering::Relaxed).to_le_bytes()).collect();
    std::fs::write(format!("{stem}.bin"), raw).unwrap();
    let hsum_primes: u64 = (0..rings1).map(|r| (0..bins).map(|i| hist[(r * sets) * bins + i].load(Ordering::Relaxed) as u64).sum::<u64>()).sum();
    let json = format!(
        "{{\"D\": {d}, \"kind\": \"real quadratic\", \"disc\": {disc}, \"eps\": {eps}, \"regulator\": {regulator}, \"X\": {x}, \"bins\": {bins}, \"rings\": {rings}, \"z\": {zs:?}, \"seed\": {seed}, \
         \"counts\": {cnt:?}, \"hist_primes\": {hsum_primes}, \"floors_ring_major\": [{}], \"seconds\": {{\"total\": {:.1}}}}}",
        floors.iter().map(|f| if f.is_nan() { "null".to_string() } else { format!("{f:.6}") }).collect::<Vec<_>>().join(", "),
        t0.elapsed().as_secs_f64()
    );
    std::fs::write(format!("{stem}.json"), json).unwrap();
    eprintln!("done: {total_primes} prime-ideal angles counted, {hsum_primes} binned ({}); total {:.0}s -> {stem}.bin",
        if total_primes == hsum_primes { "match" } else { "MISMATCH" }, t0.elapsed().as_secs_f64());
}
