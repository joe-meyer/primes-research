//! Independent checks of the cubic-torus tools with megamath (I19):
//!   1. exact norms: the 3x3 norm determinant with its products formed by `megamath::arith::hugeint` (and sums by
//!      num-bigint) against the i128 route, on every enumerated point of a field, and against a pure num-bigint
//!      evaluation on elements with up to 2^20-bit coefficients (the sizes where HugeInt switches algorithm);
//!   2. primality: megamath's Fermat test (CPU and GPU) on all odd norms in the cell against exact primality, where
//!      the only allowed disagreements are base-2 Fermat pseudoprimes.
//! Usage: mmcheck (--field 7|9 | --params file) [--x 2e7] [--gpu] [--huge-bits 64,2048,65536,1048576]

use std::collections::BTreeSet;
use std::time::Instant;

use gpu_angles::torus::{arg, geom, Setup};
use megamath::arith::hugeint::HugeInt;
use megamath::executor::gpu::hugemul::HugeMul;
use megamath::prelude::*;
use num_bigint::{BigInt, BigUint};
use num_traits::Zero;

fn hmul(x: &BigInt, y: &BigInt) -> BigInt {
    BigInt::from(HugeInt::from(x) * HugeInt::from(y))
}

/// Norm of a + b theta + c theta^2 (f = x^3 + p x^2 + q x + r), products by `mul`, sums by BigInt.
fn norm_with(a: &BigInt, b: &BigInt, c: &BigInt, f: [i64; 3], mul: &dyn Fn(&BigInt, &BigInt) -> BigInt) -> BigInt {
    let (p, q, r) = (BigInt::from(f[0]), BigInt::from(f[1]), BigInt::from(f[2]));
    let bp = b - mul(&p, c);
    let aq = a - mul(&q, c);
    let m01 = -mul(&r, c);
    let m02 = -mul(&r, &bp);
    let m12 = -mul(&r, c) - mul(&q, &bp);
    let m22 = &aq - mul(&p, &bp);
    let t1 = mul(a, &(mul(&aq, &m22) - mul(&m12, &bp)));
    let t2 = mul(&m01, &(mul(b, &m22) - mul(&m12, c)));
    let t3 = mul(&m02, &(mul(b, &bp) - mul(&aq, c)));
    t1 - t2 + t3
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn big(&mut self, bits: u64) -> BigInt {
        let words = bits.div_ceil(32) as usize;
        let mut v: Vec<u32> = (0..words).map(|_| self.next() as u32).collect();
        if bits % 32 != 0 {
            *v.last_mut().unwrap() &= (1u32 << (bits % 32)) - 1;
        }
        let m = BigInt::from(BigUint::new(v));
        if self.next() & 1 == 1 { -m } else { m }
    }
}

fn mulmod(a: u64, b: u64, n: u64) -> u64 {
    ((a as u128 * b as u128) % n as u128) as u64
}
fn powmod(mut b: u64, mut e: u64, n: u64) -> u64 {
    let mut r = 1u64;
    b %= n;
    while e > 0 {
        if e & 1 == 1 { r = mulmod(r, b, n); }
        b = mulmod(b, b, n);
        e >>= 1;
    }
    r
}
fn is_prime_exact(n: u64) -> bool {
    if n < 2 { return false; }
    let mut d = 2u64;
    while d * d <= n {
        if n % d == 0 { return false; }
        d += 1;
    }
    true
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let x: u64 = arg(&args, "--x", "2e7").parse::<f64>().unwrap() as u64;
    let s = Setup::load(&args);
    let g = geom(&s, x);
    println!("field {} X={:.1e}", s.field, x as f64);

    // enumerate every point in the cell with N <= X (CPU, i128 norm)
    let t0 = Instant::now();
    let th = s.th;
    let det = s.l1[0] * s.l2[1] - s.l1[1] * s.l2[0];
    let inv = [[s.l2[1] / det, -s.l2[0] / det], [-s.l1[1] / det, s.l1[0] / det]];
    let (pp, qq, rr) = (s.poly[0] as i128, s.poly[1] as i128, s.poly[2] as i128);
    let mut pts: Vec<(i64, i64, i64, u64)> = Vec::new();
    for c in g.c_lo..=g.c_hi {
        let cf = c as f64;
        for b in g.b_lo..=g.b_hi {
            let bf = b as f64;
            let (mut a_lo, mut a_hi) = (f64::NEG_INFINITY, f64::INFINITY);
            for i in 0..3 {
                let off = bf * th[i] + cf * th[i] * th[i];
                a_lo = a_lo.max(-off);
                a_hi = a_hi.min(g.bmax[i] - off);
            }
            if a_hi <= a_lo { continue; }
            // same tight a-range as the GPU kernel
            let (d0, d1, d2) = (a_lo + bf * th[0] + cf * th[0] * th[0], a_lo + bf * th[1] + cf * th[1] * th[1], a_lo + bf * th[2] + cf * th[2] * th[2]);
            let xf = x as f64;
            let mut t_hi = (xf.cbrt() + 1.0).min(a_hi - a_lo + 1.0);
            if (t_hi + d0) * (t_hi + d1) * (t_hi + d2) > xf {
                let mut t_lo = 0.0f64;
                for _ in 0..52 {
                    let mid = 0.5 * (t_lo + t_hi);
                    if (mid + d0) * (mid + d1) * (mid + d2) > xf { t_hi = mid } else { t_lo = mid }
                }
            }
            for a in (a_lo.floor() as i64)..=((a_lo + t_hi).ceil() as i64 + 1) {
                let e = [a as f64 + bf * th[0] + cf * th[0] * th[0], a as f64 + bf * th[1] + cf * th[1] * th[1], a as f64 + bf * th[2] + cf * th[2] * th[2]];
                if !(e[0] > 0.0 && e[1] > 0.0 && e[2] > 0.0) { continue; }
                let nf = e[0] * e[1] * e[2];
                if nf > xf * 1.000001 + 5.0 || nf < 1.0 { continue; }
                let lm = nf.ln() / 3.0;
                let la = [e[0].ln() - lm, e[1].ln() - lm];
                let u = inv[0][0] * la[0] + inv[0][1] * la[1];
                let v = inv[1][0] * la[0] + inv[1][1] * la[1];
                if !(-0.5..0.5).contains(&u) || !(-0.5..0.5).contains(&v) { continue; }
                let (ai, bi, ci) = (a as i128, b as i128, c as i128);
                let m01 = -rr * ci; let m02 = -rr * (bi - pp * ci);
                let m11 = ai - qq * ci; let m12 = -rr * ci - qq * (bi - pp * ci);
                let m21 = bi - pp * ci; let m22 = (ai - qq * ci) - pp * (bi - pp * ci);
                let ne = ai * (m11 * m22 - m12 * m21) - m01 * (bi * m22 - m12 * ci) + m02 * (bi * m21 - m11 * ci);
                if ne < 3 || ne > x as i128 { continue; }
                pts.push((a, b, c, ne as u64));
            }
        }
    }
    println!("enumerated {} points in the cell with 3 <= N <= X ({:.1}s)", pts.len(), t0.elapsed().as_secs_f64());

    // 1a. HugeInt-product norm on every point
    let t1 = Instant::now();
    let mut bad = 0u64;
    for &(a, b, c, n) in &pts {
        let h = norm_with(&BigInt::from(a), &BigInt::from(b), &BigInt::from(c), s.poly, &hmul);
        if h != BigInt::from(n) { bad += 1; }
    }
    println!("[1a] HugeInt-product norm vs i128 norm: {} points, {bad} mismatches ({:.1}s) -> {}", pts.len(), t1.elapsed().as_secs_f64(), if bad == 0 { "OK" } else { "FAIL" });

    // 1b. huge elements: HugeInt products vs num-bigint products (different algorithms at these sizes)
    let bits_list: Vec<u64> = arg(&args, "--huge-bits", "64,2048,65536,1048576").split(',').map(|v| v.parse().unwrap()).collect();
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    let bigmul = |x: &BigInt, y: &BigInt| x * y;
    for &bits in &bits_list {
        let reps = if bits >= 1_000_000 { 1 } else if bits >= 60_000 { 3 } else { 20 };
        let mut badh = 0;
        let t = Instant::now();
        for _ in 0..reps {
            let (a, b, c) = (rng.big(bits), rng.big(bits), rng.big(bits));
            let h = norm_with(&a, &b, &c, s.poly, &hmul);
            let r = norm_with(&a, &b, &c, s.poly, &bigmul);
            if h != r { badh += 1; }
            assert!(!h.is_zero());
        }
        println!("[1b] {bits}-bit coefficients, {reps} norms (about {}-bit results): HugeInt vs num-bigint {badh} mismatches ({:.1}s) -> {}", bits * 3, t.elapsed().as_secs_f64(), if badh == 0 { "OK" } else { "FAIL" });
    }

    // 2. Fermat on the odd norms
    let odd: BTreeSet<u64> = pts.iter().map(|p| p.3).filter(|n| n % 2 == 1).collect();
    let nums: Vec<BigUint> = odd.iter().map(|&n| BigUint::from(n)).collect();
    println!("[2] {} distinct odd norms (largest {})", nums.len(), odd.iter().next_back().unwrap());
    let report = |name: &str, verdicts: &[Verdict], secs: f64| {
        let (mut false_neg, mut psp, mut false_pos) = (0u64, 0u64, 0u64);
        let mut examples = Vec::new();
        for (&n, v) in odd.iter().zip(verdicts) {
            let prime = is_prime_exact(n);
            if prime && !v.passes() { false_neg += 1; if examples.len() < 5 { examples.push(format!("prime {n} -> {v:?}")); } }
            if !prime && v.passes() {
                if powmod(2, n - 1, n) == 1 { psp += 1; } else { false_pos += 1; if examples.len() < 5 { examples.push(format!("composite {n} -> {v:?} (not a base-2 psp)")); } }
            }
        }
        println!("[2] {name}: primes failed {false_neg}, base-2 Fermat pseudoprimes passed {psp}, other composites passed {false_pos} ({secs:.1}s) -> {} {:?}", if false_neg == 0 && false_pos == 0 { "OK" } else { "FAIL" }, examples);
    };
    pollster::block_on(async {
        let t = Instant::now();
        let mut cpu = Fermat::cpu(0);
        match cpu.verdicts(&nums).await {
            Ok(v) => report("Fermat::cpu", &v, t.elapsed().as_secs_f64()),
            Err(e) => println!("[2] Fermat::cpu error: {e:?}"),
        }
        if args.iter().any(|a| a == "--gpu") {
            let t = Instant::now();
            match Gpu::open(&AdapterSelector::default()) {
                Err(e) => println!("[2] no GPU: {e}"),
                Ok(gpu) => {
                    println!("[2] {}", gpu.describe());
                    // 1c. the norm of elements whose products run on the GPU (HugeMul), against num-bigint
                    match HugeMul::new_async(&gpu).await {
                        Err(e) => println!("[1c] HugeMul unavailable: {e}"),
                        Ok(hm) => {
                            for &bits in &[65_536u64, 1 << 20, 1 << 24] {
                                let (a, b, c) = (rng.big(bits), rng.big(bits), rng.big(bits));
                                let t = Instant::now();
                                let gm = |x: &BigInt, y: &BigInt| BigInt::from(pollster::block_on(hm.mul_async(&gpu, x, y)).expect("gpu multiply"));
                                let g_norm = norm_with(&a, &b, &c, s.poly, &gm);
                                let tg = t.elapsed().as_secs_f64();
                                let r_norm = norm_with(&a, &b, &c, s.poly, &bigmul);
                                println!("[1c] {bits}-bit coefficients, GPU HugeMul products: {} (gpu {tg:.2}s, num-bigint {:.2}s)", if g_norm == r_norm { "OK" } else { "FAIL" }, t.elapsed().as_secs_f64() - tg);
                            }
                        }
                    }
                    let gpu = std::sync::Arc::new(gpu);
                    match Fermat::tuned(gpu, 64, None).await {
                        Err(e) => println!("[2] Fermat::tuned error: {e:?}"),
                        Ok(mut f) => match f.verdicts(&nums).await {
                            Ok(v) => report("Fermat::gpu (tuned for 64 bits)", &v, t.elapsed().as_secs_f64()),
                            Err(e) => println!("[2] Fermat::gpu error: {e:?}"),
                        },
                    }
                }
            }
        }
    });
}
