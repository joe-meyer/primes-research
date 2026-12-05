//! Rigidity of quaternion-prime directions on the 3-sphere.
//!
//! Points: integer 4-vectors (a, b, c, d) of odd prime norm n <= X (the Lipschitz quaternions; the Hurwitz primes of the same
//! norms differ by the unit group), as unit vectors x = v / sqrt(n) on S^3. The point set is invariant under the 384 signed
//! permutations G, so only the fundamental domain a >= b >= c >= d >= 0 is stored, each point weighted by 1/|Stab|.
//!
//! Statistic (degree l): S(l) = E_c |sum_i U_l(<x_i, c>)|^2 / N, c uniform on S^3, U_l the Chebyshev polynomial of the second
//! kind; by the addition theorem S(l) = (1/(N (l+1))) sum_{i,j} U_l(<x_i, x_j>) = sum_m |sum_i Y_lm(x_i)|^2 (2 pi^2/(l+1)^2) / N,
//! equal to 1 for Poisson points. Estimated by Monte Carlo over Q random centers (common to every set), summing over the images
//! of each center under G (only half are needed: G contains -1, so odd l vanish and even l double).
//!
//! Sets: primes; Granville models (odd numbers with no prime factor <= z, kept with the measured prime density per norm bin);
//! Poisson (uniform random points folded into the fundamental domain, same number of points).
//!
//! Usage: quat --x 30000 --q 400 --lmax 64 [--z 100,1000] [--seed 1] [--threads 16] [--out ../out/quat] [--check]

use std::f64::consts::PI;
use std::thread;
use std::time::Instant;

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn unif(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn gauss(&mut self) -> f64 {
        let u1 = self.unif().max(1e-300);
        let u2 = self.unif();
        (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
    }
}

fn hash64(a: u64, b: u64) -> u64 {
    let mut z = a.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ b.wrapping_add(0xD1B5_4A32_D192_ED03);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

fn prime_sieve(n: usize) -> Vec<bool> {
    let mut s = vec![true; n + 1];
    s[0] = false;
    if n >= 1 {
        s[1] = false;
    }
    let mut i = 2;
    while i * i <= n {
        if s[i] {
            let mut j = i * i;
            while j <= n {
                s[j] = false;
                j += i;
            }
        }
        i += 1;
    }
    s
}

/// All fundamental-domain points with selected norm: returns (unit vectors, weights 1/stab).
fn domain_points(x: u32, sel: &[bool]) -> (Vec<[f64; 4]>, Vec<f64>) {
    let mut pts = Vec::new();
    let mut ws = Vec::new();
    let r = (x as f64).sqrt() as u32 + 1;
    for a in 0..=r {
        let a2 = a * a;
        if a2 > x {
            break;
        }
        for b in 0..=a {
            let ab = a2 + b * b;
            if ab > x {
                break;
            }
            for c in 0..=b {
                let abc = ab + c * c;
                if abc > x {
                    break;
                }
                for d in 0..=c {
                    let n = abc + d * d;
                    if n > x {
                        break;
                    }
                    if n < 3 || !sel[n as usize] {
                        continue;
                    }
                    let v = [a, b, c, d];
                    // stabilizer: permutations among equal values (zeros too) and free signs on zeros
                    let mut stab = 1.0f64;
                    let mut i = 0;
                    while i < 4 {
                        let mut j = i;
                        while j < 4 && v[j] == v[i] {
                            j += 1;
                        }
                        let m = (j - i) as u32;
                        stab *= (1..=m).product::<u32>() as f64;
                        if v[i] == 0 {
                            stab *= 2f64.powi(m as i32);
                        }
                        i = j;
                    }
                    let s = (n as f64).sqrt();
                    pts.push([a as f64 / s, b as f64 / s, c as f64 / s, d as f64 / s]);
                    ws.push(1.0 / stab);
                }
            }
        }
    }
    (pts, ws)
}

const PERMS: [[usize; 4]; 24] = {
    let mut out = [[0usize; 4]; 24];
    let mut k = 0;
    let mut a = 0;
    while a < 4 {
        let mut b = 0;
        while b < 4 {
            let mut c = 0;
            while c < 4 {
                let mut d = 0;
                while d < 4 {
                    if a != b && a != c && a != d && b != c && b != d && c != d {
                        out[k] = [a, b, c, d];
                        k += 1;
                    }
                    d += 1;
                }
                c += 1;
            }
            b += 1;
        }
        a += 1;
    }
    out
};

/// 192 images (half of the 384, those with a positive first coordinate) of a generic center under the signed permutations.
fn center_images(c: &[f64; 4]) -> Vec<[f64; 4]> {
    let mut out = Vec::with_capacity(192);
    for p in PERMS.iter() {
        for s in 0..16u32 {
            let mut v = [0.0; 4];
            for i in 0..4 {
                let sign = if (s >> i) & 1 == 1 { -1.0 } else { 1.0 };
                v[i] = sign * c[p[i]];
            }
            if v[0] > 0.0 {
                out.push(v);
            }
        }
    }
    out
}

/// acc[q][l] = sum_i w_i * sum_{g in G/±} U_l(<x_i, g c_q>) for l = 1..=lmax, accumulated over the points of one thread.
fn accumulate(pts: &[[f64; 4]], ws: &[f64], imgs: &[Vec<[f64; 4]>], lmax: usize, acc: &mut [f64]) {
    let nq = imgs.len();
    let ni = imgs[0].len();
    let mut t = vec![0f64; ni];
    let mut up = vec![0f64; ni];
    let mut u = vec![0f64; ni];
    for (x, &w) in pts.iter().zip(ws) {
        for q in 0..nq {
            let im = &imgs[q];
            for k in 0..ni {
                let v = &im[k];
                t[k] = x[0] * v[0] + x[1] * v[1] + x[2] * v[2] + x[3] * v[3];
            }
            for k in 0..ni {
                up[k] = 1.0;
                u[k] = 2.0 * t[k];
            }
            let base = q * (lmax + 1);
            acc[base + 1] += w * u.iter().sum::<f64>();
            for l in 2..=lmax {
                let mut s = 0.0;
                for k in 0..ni {
                    let nx = 2.0 * t[k] * u[k] - up[k];
                    up[k] = u[k];
                    u[k] = nx;
                    s += nx;
                }
                acc[base + l] += w * s;
            }
        }
    }
}

fn run_set(pts: &[[f64; 4]], ws: &[f64], imgs: &[Vec<[f64; 4]>], lmax: usize, threads: usize) -> Vec<f64> {
    let nq = imgs.len();
    let chunk = pts.len().div_ceil(threads).max(1);
    let parts: Vec<Vec<f64>> = thread::scope(|s| {
        let hs: Vec<_> = pts
            .chunks(chunk)
            .zip(ws.chunks(chunk))
            .map(|(p, w)| {
                s.spawn(move || {
                    let mut acc = vec![0f64; nq * (lmax + 1)];
                    accumulate(p, w, imgs, lmax, &mut acc);
                    acc
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let mut tot = vec![0f64; nq * (lmax + 1)];
    for p in parts {
        for (a, b) in tot.iter_mut().zip(p) {
            *a += b;
        }
    }
    tot
}

/// Summary per degree: (mean over centers of f^2) / N_full, with its standard error over centers. Even l only (odd vanish).
fn summarize(acc: &[f64], nq: usize, lmax: usize, n_full: f64) -> Vec<(usize, f64, f64)> {
    let mut out = Vec::new();
    for l in (2..=lmax).step_by(2) {
        // f_q(l) = 2 * (sum over half images) for even l (images g and -g contribute equally)
        let vals: Vec<f64> = (0..nq).map(|q| (2.0 * acc[q * (lmax + 1) + l]).powi(2) / n_full).collect();
        let m = vals.iter().sum::<f64>() / nq as f64;
        let var = vals.iter().map(|v| (v - m).powi(2)).sum::<f64>() / (nq as f64 - 1.0);
        out.push((l, m, (var / nq as f64).sqrt()));
    }
    out
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let get = |k: &str, d: &str| -> String {
        args.iter().position(|a| a == k).and_then(|i| args.get(i + 1)).cloned().unwrap_or(d.to_string())
    };
    let x: u32 = get("--x", "30000").parse::<f64>().unwrap() as u32;
    let nq: usize = get("--q", "400").parse().unwrap();
    let lmax: usize = get("--lmax", "64").parse().unwrap();
    let zs: Vec<u32> = get("--z", "100,1000").split(',').filter(|s| !s.is_empty()).map(|s| s.parse().unwrap()).collect();
    let seed: u64 = get("--seed", "1").parse().unwrap();
    let threads: usize = get("--threads", "0").parse().unwrap();
    let threads = if threads == 0 { thread::available_parallelism().map(|n| n.get()).unwrap_or(8) } else { threads };
    let out_dir = get("--out", "../out/quat");
    let check = args.iter().any(|a| a == "--check");
    let t0 = Instant::now();

    let is_prime = prime_sieve(x as usize);
    let mut sel_primes = is_prime.clone();
    sel_primes[2] = false; // odd norms only
    let mut rng = Rng(seed);
    // centers: common random numbers across all sets
    let centers: Vec<[f64; 4]> = (0..nq)
        .map(|_| {
            let g = [rng.gauss(), rng.gauss(), rng.gauss(), rng.gauss()];
            let n = (g[0] * g[0] + g[1] * g[1] + g[2] * g[2] + g[3] * g[3]).sqrt();
            [g[0] / n, g[1] / n, g[2] / n, g[3] / n]
        })
        .collect();
    let imgs: Vec<Vec<[f64; 4]>> = centers.iter().map(center_images).collect();

    // sets
    let mut sets: Vec<(String, Vec<bool>)> = vec![("primes".into(), sel_primes.clone())];
    for &z in &zs {
        let mut rough = vec![true; x as usize + 1];
        for p in 2..=z.min(x) as usize {
            if is_prime[p] {
                let mut j = p;
                while j <= x as usize {
                    rough[j] = false;
                    j += p;
                }
            }
        }
        // acceptance per norm bin: (#odd primes) / (#odd z-rough numbers) in 64 equal bins of n
        let nb = 64usize;
        let w = (x as usize + nb) / nb;
        let mut pc = vec![0f64; nb];
        let mut rc = vec![0f64; nb];
        for n in 3..=x as usize {
            if n % 2 == 1 && rough[n] {
                rc[n / w] += 1.0;
                if is_prime[n] {
                    pc[n / w] += 1.0;
                }
            }
        }
        let mut sel = vec![false; x as usize + 1];
        for n in 3..=x as usize {
            if n % 2 == 1 && rough[n] {
                let p = if rc[n / w] > 0.0 { (pc[n / w] / rc[n / w]).min(1.0) } else { 0.0 };
                // numbers <= z that are prime are kept (they are their own sieve survivors); the rest thinned at random
                if n as u32 <= z && is_prime[n] {
                    sel[n] = true;
                } else if (hash64(n as u64, seed ^ (z as u64) << 20) >> 11) as f64 / (1u64 << 53) as f64 <= p {
                    sel[n] = true;
                }
            }
        }
        sets.push((format!("granville_z{z}"), sel));
    }

    let mut results = serde_lite::Json::new();
    let mut summary = String::from("{\"x\": ");
    summary.push_str(&format!("{x}, \"q\": {nq}, \"lmax\": {lmax}, \"sets\": {{"));
    let mut first = true;
    let mut n_poisson_target = 0usize;
    let mut n_full_primes = 0f64;
    let mut set_summaries: Vec<(String, Vec<(usize, f64, f64)>, f64, usize)> = Vec::new();
    for (name, sel) in &sets {
        let (pts, ws) = domain_points(x, sel);
        let n_full: f64 = ws.iter().map(|w| 384.0 * w).sum();
        if name == "primes" {
            n_poisson_target = pts.len();
            n_full_primes = n_full;
        }
        eprintln!("[{:.0}s] {name}: {} fundamental-domain points, N_full = {:.0}", t0.elapsed().as_secs_f64(), pts.len(), n_full);
        let acc = run_set(&pts, &ws, &imgs, lmax, threads);
        let sm = summarize(&acc, nq, lmax, n_full);
        eprintln!("[{:.0}s]   S(2..) = {}", t0.elapsed().as_secs_f64(),
            sm.iter().take(6).map(|(l, m, e)| format!("{l}:{m:.3}±{e:.3}")).collect::<Vec<_>>().join(" "));
        set_summaries.push((name.clone(), sm, n_full, pts.len()));
    }
    // Poisson null: uniform on S^3 folded into the domain, generic weights 1. S_pois = E|f|^2 / N_full does not depend on the
    // number of points, so --null-m can be smaller than the prime set (it only controls the Monte Carlo noise).
    {
        let null_m: usize = get("--null-m", "0").parse().unwrap();
        let n_poisson_target = if null_m > 0 { null_m } else { n_poisson_target };
        let mut prng = Rng(seed ^ 0xABCDEF);
        let mut pts = Vec::with_capacity(n_poisson_target);
        let ws = vec![1.0; n_poisson_target];
        for _ in 0..n_poisson_target {
            let g = [prng.gauss().abs(), prng.gauss().abs(), prng.gauss().abs(), prng.gauss().abs()];
            let mut v = g;
            v.sort_by(|a, b| b.partial_cmp(a).unwrap());
            let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2] + v[3] * v[3]).sqrt();
            pts.push([v[0] / n, v[1] / n, v[2] / n, v[3] / n]);
        }
        let n_full = 384.0 * n_poisson_target as f64;
        let acc = run_set(&pts, &ws, &imgs, lmax, threads);
        let sm = summarize(&acc, nq, lmax, n_full);
        eprintln!("[{:.0}s] poisson: S(2..) = {}", t0.elapsed().as_secs_f64(),
            sm.iter().take(6).map(|(l, m, e)| format!("{l}:{m:.3}±{e:.3}")).collect::<Vec<_>>().join(" "));
        set_summaries.push(("poisson".into(), sm, n_full, n_poisson_target));
    }
    let _ = (&mut results, n_full_primes);
    for (name, sm, n_full, np) in &set_summaries {
        if !first {
            summary.push_str(", ");
        }
        first = false;
        summary.push_str(&format!(
            "\"{name}\": {{\"n_domain\": {np}, \"n_full\": {n_full}, \"l\": {:?}, \"S\": [{}], \"se\": [{}]}}",
            sm.iter().map(|s| s.0).collect::<Vec<_>>(),
            sm.iter().map(|s| format!("{:.6}", s.1)).collect::<Vec<_>>().join(", "),
            sm.iter().map(|s| format!("{:.6}", s.2)).collect::<Vec<_>>().join(", ")
        ));
    }
    summary.push_str("}}");
    std::fs::create_dir_all(&out_dir).unwrap();
    std::fs::write(format!("{out_dir}/quat_x{x}_q{nq}.json"), summary).unwrap();

    if check {
        // exact pair-sum check on the primes set (only meant for small x): S(l) = (1/(N (l+1))) sum_ij U_l(<x_i, x_j>) over the FULL set
        let (pts, ws) = domain_points(x, &sets[0].1);
        let n_full: f64 = ws.iter().map(|w| 384.0 * w).sum();
        // expand to the full set
        let mut full: Vec<[f64; 4]> = Vec::new();
        for (p, &w) in pts.iter().zip(&ws) {
            let mut seen: Vec<[i64; 4]> = Vec::new();
            for perm in PERMS.iter() {
                for s in 0..16u32 {
                    let mut v = [0.0; 4];
                    for i in 0..4 {
                        let sign = if (s >> i) & 1 == 1 { -1.0 } else { 1.0 };
                        v[i] = sign * p[perm[i]];
                    }
                    let key = [(v[0] * 1e9).round() as i64, (v[1] * 1e9).round() as i64, (v[2] * 1e9).round() as i64, (v[3] * 1e9).round() as i64];
                    if !seen.contains(&key) {
                        seen.push(key);
                        full.push(v);
                    }
                }
            }
            let _ = w;
        }
        eprintln!("check: full set {} points (N_full predicted {:.0})", full.len(), n_full);
        let n = full.len();
        let ls: Vec<usize> = (2..=lmax.min(12)).step_by(2).collect();
        let chunk = n.div_ceil(threads);
        let parts: Vec<Vec<f64>> = thread::scope(|s| {
            let hs: Vec<_> = full
                .chunks(chunk)
                .map(|ch| {
                    let full = &full;
                    let ls = &ls;
                    s.spawn(move || {
                        let mut sums = vec![0f64; ls.len()];
                        for xi in ch {
                            for xj in full.iter() {
                                let t = xi[0] * xj[0] + xi[1] * xj[1] + xi[2] * xj[2] + xi[3] * xj[3];
                                let (mut up, mut u) = (1.0, 2.0 * t);
                                for l in 2..=*ls.last().unwrap() {
                                    let nx = 2.0 * t * u - up;
                                    up = u;
                                    u = nx;
                                    if l % 2 == 0 {
                                        sums[l / 2 - 1] += u;
                                    }
                                }
                            }
                        }
                        sums
                    })
                })
                .collect();
            hs.into_iter().map(|h| h.join().unwrap()).collect()
        });
        let mut tot = vec![0f64; ls.len()];
        for p in parts {
            for (a, b) in tot.iter_mut().zip(p) {
                *a += b;
            }
        }
        for (i, &l) in ls.iter().enumerate() {
            let exact = tot[i] / (n as f64 * (l as f64 + 1.0));
            let mc = set_summaries[0].1.iter().find(|s| s.0 == l).map(|s| (s.1, s.2)).unwrap();
            eprintln!("check l={l}: exact {exact:.4}   Monte Carlo {:.4} ± {:.4}", mc.0, mc.1);
        }
    }
    eprintln!("done in {:.0}s -> {out_dir}/quat_x{x}_q{nq}.json", t0.elapsed().as_secs_f64());
}

mod serde_lite {
    pub struct Json;
    impl Json {
        pub fn new() -> Json {
            Json
        }
    }
}
