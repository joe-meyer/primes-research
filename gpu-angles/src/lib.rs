//! Streaming GPU histograms of prime-ideal angles in class-number-1 imaginary quadratic fields.
//!
//! The ring of integers has Z-basis 1, tau with norm form n(a, b) = a^2 + B a b + C b^2,
//! 4C - B^2 = |D|, and embedding a + b tau -> (a + B b / 2) + i b sqrt|D| / 2.
//! With w units, prime-ideal angles live mod 2 pi / w and phi = w theta lies on the full circle.
//!   * w = 4 (D = -4, B = 0, C = 1) and w = 6 (D = -3, B = 1, C = 1): enumerate the unit sector
//!     a >= 1, b >= 1 (between 1 and tau), which holds exactly one generator of each ideal and
//!     contains both conjugates of every split prime.
//!   * w = 2: enumerate the upper half plane b >= 1, any a.
//! Norms are processed in bands of odd numbers; the CPU sieves each band (primes, and "z-rough"
//! numbers for the Granville models), the GPU walks every lattice row crossing the band.

use std::thread;

pub mod torus;
pub mod torusn;

/// A class-number-1 imaginary quadratic field.
#[derive(Clone, Copy, Debug)]
pub struct Field {
    pub d: i64,
    pub w: u32,
    pub b: i64,
    pub c: i64,
    /// true: unit sector a >= 1, b >= 1 (w = 4, 6); false: upper half plane (w = 2).
    pub sector: bool,
}

impl Field {
    /// Any imaginary quadratic field of fundamental discriminant `d` (any class number). For class
    /// number above 1 the lattice points of prime norm are the principal prime ideals only.
    pub fn from_disc(d: i64) -> Result<Field, String> {
        fn squarefree(mut n: u64) -> bool {
            let mut p = 2;
            while p * p <= n {
                if n % (p * p) == 0 {
                    return false;
                }
                if n % p == 0 {
                    n /= p;
                }
                p += 1;
            }
            true
        }
        match d {
            -4 => Ok(Field { d, w: 4, b: 0, c: 1, sector: true }),
            -3 => Ok(Field { d, w: 6, b: 1, c: 1, sector: true }),
            _ if d < -4 && d.rem_euclid(4) == 1 && squarefree(d.unsigned_abs()) => {
                Ok(Field { d, w: 2, b: 1, c: (1 - d) / 4, sector: false })
            }
            _ if d < -4 && d.rem_euclid(4) == 0 && (-d / 4) % 4 != 3 && squarefree((-d / 4) as u64) => {
                Ok(Field { d, w: 2, b: 0, c: -d / 4, sector: false })
            }
            _ => Err(format!("D = {d} is not a fundamental discriminant of an imaginary quadratic field")),
        }
    }
    pub fn abs_d(&self) -> u64 {
        self.d.unsigned_abs()
    }
    /// Largest b with a lattice point of norm < hi: |D| b^2 <= 4 (hi - 1).
    pub fn rows(&self, hi: u64) -> u64 {
        let lim = 4 * (hi - 1) / self.abs_d();
        let mut b = (lim as f64).sqrt() as u64;
        while b * b > lim {
            b -= 1;
        }
        while (b + 1) * (b + 1) <= lim {
            b += 1;
        }
        b
    }
}

impl Field {
    /// Cuts the lattice rows b = 1..=rows(hi) of the band [lo, hi) into slices [r0, r1) (0-based row
    /// index, row = b - 1) of about `target` lattice points each, from the same bounds the kernel uses.
    /// Windows' GPU watchdog (TDR) resets any single dispatch of more than about 2 s, so a band is run
    /// as many short dispatches.
    pub fn slices(&self, lo: u64, hi: u64, target: u64) -> Vec<(u32, u32)> {
        let rows = self.rows(hi);
        let sides = if self.sector { 1 } else { 2 };
        let top = 4 * (hi - 1);
        let mut out = Vec::new();
        let (mut r0, mut acc) = (0u64, 0u64);
        for r in 0..rows {
            let b = r + 1;
            let q = self.abs_d() * b * b;
            if q <= top {
                let smax = isqrt(top - q);
                let smin = if 4 * lo > q { isqrt(4 * lo - q - 1) + 1 } else { 0 };
                if smax >= smin {
                    acc += (smax - smin + 1) * sides;
                }
            }
            acc += 64;
            if acc >= target {
                out.push((r0 as u32, (r + 1) as u32));
                r0 = r + 1;
                acc = 0;
            }
        }
        if r0 < rows {
            out.push((r0 as u32, rows as u32));
        }
        out
    }
}

/// Odd primes and 2 up to `limit` (simple sieve).
pub fn primes_up_to(limit: u64) -> Vec<u32> {
    let n = limit as usize + 1;
    let mut s = vec![true; n.max(2)];
    s[0] = false;
    if n > 1 {
        s[1] = false;
    }
    let mut i = 2;
    while i * i < n {
        if s[i] {
            let mut j = i * i;
            while j < n {
                s[j] = false;
                j += i;
            }
        }
        i += 1;
    }
    (0..n).filter(|&i| s[i]).map(|i| i as u32).collect()
}

/// Bitmap over the odd numbers o_i = lo + 1 + 2 i, i < l_odds (lo even). Bit set means:
///   full = true : o_i is prime (sieved by the odd primes in `base`, which must reach sqrt(hi));
///   full = false: o_i has no prime factor in `base` (z-rough; `base` = odd primes <= z).
/// Multithreaded over word ranges.
pub fn sieve_band(lo: u64, l_odds: u64, base: &[u32], full: bool, threads: usize) -> Vec<u32> {
    assert!(lo % 2 == 0);
    let words = l_odds.div_ceil(32) as usize;
    let mut bits = vec![u32::MAX; words];
    let tail = (l_odds % 32) as u32;
    if tail != 0 {
        bits[words - 1] = (1u32 << tail) - 1;
    }
    let chunk_words = words.div_ceil(threads).max(1024);
    thread::scope(|s| {
        for (ci, chunk) in bits.chunks_mut(chunk_words).enumerate() {
            s.spawn(move || {
                let i0 = (ci * chunk_words) as u64 * 32; // first odd index in this chunk
                let i1 = i0 + chunk.len() as u64 * 32;
                let n0 = lo + 1 + 2 * i0; // first number covered
                let n1 = lo + 1 + 2 * i1; // one past (odd grid)
                for &p in base {
                    let p = p as u64;
                    if p == 2 {
                        continue;
                    }
                    let mut m = if full { (p * p).max(n0.div_ceil(p) * p) } else { n0.div_ceil(p) * p };
                    if m % 2 == 0 {
                        m += p;
                    }
                    if full && p * p >= n1 {
                        break;
                    }
                    while m < n1 {
                        let idx = (m - n0) / 2;
                        chunk[(idx / 32) as usize] &= !(1u32 << (idx % 32));
                        m += 2 * p;
                    }
                }
            });
        }
    });
    if full && lo == 0 && l_odds > 0 {
        bits[0] &= !1; // 1 is not prime
    }
    bits
}

/// Small, well-mixed 32-bit hash used as the models' random source (must match the WGSL `mix3`).
pub fn mix3(a: u32, b: u32, c: u32) -> u32 {
    let mut h = a.wrapping_mul(0x9E37_79B1) ^ b.wrapping_add(0x7F4A_7C15).wrapping_mul(0x85EB_CA77) ^ c.wrapping_mul(0xC2B2_AE3D);
    h ^= h >> 16;
    h = h.wrapping_mul(0x7FEB_352D);
    h ^= h >> 15;
    h = h.wrapping_mul(0x846C_A68B);
    h ^= h >> 16;
    h
}

pub const KERNEL: &str = include_str!("kernel.wgsl");

pub fn isqrt(v: u64) -> u64 {
    if v == 0 {
        return 0;
    }
    let mut r = (v as f64).sqrt() as u64;
    while r * r > v {
        r -= 1;
    }
    while (r + 1) * (r + 1) <= v {
        r += 1;
    }
    r
}

/// CPU reference for the primes' histogram: same lattice domain, rings and binning as the GPU
/// kernel, but with `f64::atan2`. Returns counts laid out [ring slot][bin] (rings + 1 slots).
/// Uses a full odd prime bitmap up to `x`, so it is meant for x up to a few times 1e9.
pub fn cpu_prime_hist(field: &Field, x: u64, rings: u32, bins: u64, threads: usize) -> Vec<u64> {
    let base = primes_up_to(((x as f64).sqrt() as u64) + 2);
    let l_odds = (x + 1) / 2; // odd numbers 1, 3, ..., <= x
    let bits = sieve_band(0, l_odds, &base, true, threads);
    let rings1 = rings as usize + 1;
    let rows = field.rows(x + 1);
    let sqrt_d = (field.abs_d() as f64).sqrt();
    let per = rows.div_ceil(threads as u64).max(1);
    let parts: Vec<Vec<u64>> = thread::scope(|s| {
        let handles: Vec<_> = (0..threads as u64)
            .map(|t| {
                let bits = &bits;
                s.spawn(move || {
                    let mut h = vec![0u64; rings1 * bins as usize];
                    let b0 = t * per + 1;
                    let b1 = ((t + 1) * per).min(rows);
                    for b in b0..=b1 {
                        let q = field.abs_d() * b * b;
                        if q > 4 * x {
                            continue;
                        }
                        let smax = isqrt(4 * x - q) as i64;
                        let lo_s = if field.sector { 1 } else { -smax };
                        for s in lo_s..=smax {
                            let tmp = s - field.b * b as i64;
                            if tmp & 1 != 0 {
                                continue;
                            }
                            let a = tmp / 2;
                            if field.sector && a < 1 {
                                continue;
                            }
                            let bi = b as i64;
                            let n = a * a + field.b * a * bi + field.c * bi * bi;
                            if n <= 1 || n as u64 > x || n % 2 == 0 {
                                continue;
                            }
                            let n = n as u64;
                            if field.abs_d() % n == 0 {
                                continue;
                            }
                            let idx = (n - 1) / 2;
                            if (bits[(idx / 32) as usize] >> (idx % 32)) & 1 == 0 {
                                continue;
                            }
                            let mut ring = 0usize;
                            let mut thr = x / 2;
                            while ring < rings1 - 1 && n <= thr {
                                ring += 1;
                                thr /= 2;
                            }
                            let theta = (b as f64 * sqrt_d).atan2(s as f64);
                            let phi = field.w as f64 * theta;
                            let mut bin = (phi / (2.0 * std::f64::consts::PI) * bins as f64) as u64;
                            if bin >= bins {
                                bin = bins - 1;
                            }
                            h[ring * bins as usize + bin as usize] += 1;
                        }
                    }
                    h
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let mut out = vec![0u64; rings1 * bins as usize];
    for p in parts {
        for (o, v) in out.iter_mut().zip(p) {
            *o += v;
        }
    }
    out
}
