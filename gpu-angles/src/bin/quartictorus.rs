//! Prime ideals of the totally real cyclic quartic field Q(zeta_16)^+ (class number 1, narrow class number 1) on the 3-torus of its unit lattice.
//!
//! theta = 2 cos(2 pi/16) = sqrt(2 + sqrt 2), f = x^4 - 4x^2 + 2, O = Z[theta], embeddings theta_j = 2 cos(2 pi j/16), j = 1, 3, 5, 7.
//! Units: cyclotomic units xi_a with |xi_a|_j = sin(pi a j/16)/sin(pi j/16), a = 3, 5, 7 (index h+ = 1 in the full unit group).
//! Every prime ideal has exactly one totally positive generator; its log vector l_i = ln x_i - ln(N)/4 reduced modulo the lattice of totally
//! positive units (2 * log lattice) gives a point (u, v, w) of the 3-torus; cell [-1/2, 1/2)^3.
//! Check (--check): #prime-norm points == 4 * #{odd primes p <= X, p = +-1 mod 16} (primes of residue degree 1; ramified prime 2 excluded).
//!
//! Output: hist_QT16_<X>.bin as [ring][set][M^3] u32 + .json (same conventions as cubictorus).
//! Usage: quartictorus --x 1e9 [--m-log2 7] [--rings 6] [--z 100,1000,2154] [--threads N] [--seed 1] [--out ../out/qt] [--check]

use std::sync::atomic::{AtomicU32, AtomicU64, Ordering};
use std::thread;
use std::time::Instant;

use gpu_angles::{primes_up_to, sieve_band};

fn arg(args: &[String], k: &str, d: &str) -> String {
    args.iter().position(|a| a == k).and_then(|i| args.get(i + 1)).cloned().unwrap_or(d.to_string())
}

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

/// inverse of a 4x4 matrix by Gauss-Jordan (partial pivoting)
fn inv4(m: [[f64; 4]; 4]) -> [[f64; 4]; 4] {
    let mut a = [[0.0f64; 8]; 4];
    for i in 0..4 {
        for j in 0..4 {
            a[i][j] = m[i][j];
        }
        a[i][4 + i] = 1.0;
    }
    for col in 0..4 {
        let mut piv = col;
        for r in col + 1..4 {
            if a[r][col].abs() > a[piv][col].abs() {
                piv = r;
            }
        }
        a.swap(col, piv);
        let d = a[col][col];
        for j in 0..8 {
            a[col][j] /= d;
        }
        for r in 0..4 {
            if r != col {
                let f = a[r][col];
                for j in 0..8 {
                    a[r][j] -= f * a[col][j];
                }
            }
        }
    }
    let mut out = [[0.0; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            out[i][j] = a[i][4 + j];
        }
    }
    out
}

fn inv3(m: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let d = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    let mut o = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let (r1, r2) = ((j + 1) % 3, (j + 2) % 3);
            let (c1, c2) = ((i + 1) % 3, (i + 2) % 3);
            o[i][j] = (m[r1][c1] * m[r2][c2] - m[r1][c2] * m[r2][c1]) / d;
        }
    }
    o
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let x: u64 = arg(&args, "--x", "1e9").parse::<f64>().unwrap() as u64;
    let m_log2: u32 = arg(&args, "--m-log2", "7").parse().unwrap();
    let rings: usize = arg(&args, "--rings", "6").parse().unwrap();
    let zs: Vec<u32> = arg(&args, "--z", "100,1000,2154").split(',').filter(|s| !s.is_empty()).map(|s| s.parse().unwrap()).collect();
    let seed: u64 = arg(&args, "--seed", "1").parse().unwrap();
    let out_dir = arg(&args, "--out", "../out/qt");
    let check = args.iter().any(|a| a == "--check");
    let threads: usize = arg(&args, "--threads", "0").parse().unwrap();
    let threads = if threads == 0 { thread::available_parallelism().map(|n| n.get()).unwrap_or(8) } else { threads };
    let t0 = Instant::now();

    let pi = std::f64::consts::PI;
    let js = [1.0f64, 3.0, 5.0, 7.0];
    // optional --params <json from quartic_params.py>: theta roots, doubled log vectors l1..l3, disc, label, split residues (for --check)
    let params_path = arg(&args, "--params", "");
    let jarr = |js: &str, key: &str| -> Vec<f64> {
        let k = format!("\"{key}\": [");
        let i = js.find(&k).unwrap_or_else(|| panic!("missing {key}")) + k.len();
        let rest = &js[i..];
        rest[..rest.find(']').unwrap()].split(',').map(|t| t.trim().parse::<f64>().unwrap()).collect()
    };
    let jnum = |js: &str, key: &str| -> f64 {
        let k = format!("\"{key}\": ");
        let i = js.find(&k).unwrap_or_else(|| panic!("missing {key}")) + k.len();
        let rest = &js[i..];
        let end = rest.find(|c: char| c == ',' || c == '}').unwrap();
        rest[..end].trim().trim_matches('"').parse::<f64>().unwrap()
    };
    let pjs = if params_path.is_empty() { String::new() } else { std::fs::read_to_string(&params_path).expect("params file") };
    let general = !pjs.is_empty();
    let (label, disc_val, conductor, split_res, ram_roots): (String, u64, u64, Vec<u64>, u64) = if general {
        let lab = { let k = "\"label\": \""; let i = pjs.find(k).unwrap() + k.len(); pjs[i..i + pjs[i..].find('"').unwrap()].to_string() };
        (lab, jnum(&pjs, "disc") as u64, jnum(&pjs, "conductor") as u64, jarr(&pjs, "split_residues").iter().map(|v| *v as u64).collect(), jnum(&pjs, "ram_roots") as u64)
    } else {
        ("16".to_string(), 2048, 16, vec![1, 15], 0)
    };
    let th: [f64; 4] = if general && pjs.contains("\"th\": [") {
        let v = jarr(&pjs, "th");
        [v[0], v[1], v[2], v[3]]
    } else if general {
        [0.0; 4]
    } else {
        [2.0 * (2.0 * pi * js[0] / 16.0).cos(), 2.0 * (2.0 * pi * js[1] / 16.0).cos(), 2.0 * (2.0 * pi * js[2] / 16.0).cos(), 2.0 * (2.0 * pi * js[3] / 16.0).cos()]
    };
    // basis embeddings w[i][k] = k-th basis element at embedding i (powers of theta, or "W" from --params for fields where Z[theta] is not maximal; w[i][0] must be 1)
    let mut w = [[0.0f64; 4]; 4];
    if general && pjs.contains("\"W\": [") {
        let v = jarr(&pjs, "W");
        for i in 0..4 { for k in 0..4 { w[i][k] = v[4 * i + k]; } }
    } else {
        for i in 0..4 { for k in 0..4 { w[i][k] = th[i].powi(k as i32); } }
    }
    let emb = |a: i64, b: i64, c: i64, d: i64| -> [f64; 4] {
        let (a, b, c, d) = (a as f64, b as f64, c as f64, d as f64);
        let mut e = [0.0; 4];
        for i in 0..4 {
            e[i] = a * w[i][0] + b * w[i][1] + c * w[i][2] + d * w[i][3];
        }
        e
    };
    // doubled log vectors of the unit lattice (cyclotomic units a = 3, 5, 7 for Q(zeta16)+, or l1..l3 from --params)
    let mut lv = [[0.0f64; 4]; 3];
    if general {
        for (k, key) in ["l1", "l2", "l3"].iter().enumerate() {
            let v = jarr(&pjs, key);
            for i in 0..4 {
                lv[k][i] = v[i];
            }
        }
    } else {
        for (k, &aa) in [3.0f64, 5.0, 7.0].iter().enumerate() {
            for i in 0..4 {
                lv[k][i] = 2.0 * ((pi * aa * js[i] / 16.0).sin() / (pi * js[i] / 16.0).sin()).abs().ln();
            }
        }
    }
    // coordinates: l (first 3 components) = u lv0 + v lv1 + w lv2
    let mat = [[lv[0][0], lv[1][0], lv[2][0]], [lv[0][1], lv[1][1], lv[2][1]], [lv[0][2], lv[1][2], lv[2][2]]];
    let det3 = mat[0][0] * (mat[1][1] * mat[2][2] - mat[1][2] * mat[2][1]) - mat[0][1] * (mat[1][0] * mat[2][2] - mat[1][2] * mat[2][0]) + mat[0][2] * (mat[1][0] * mat[2][1] - mat[1][1] * mat[2][0]);
    let regulator = det3.abs() / 8.0;
    let inv = inv3(mat);
    eprintln!("Q{label}: regulator {regulator:.4}, X = {x:.3e}, {threads} threads");

    let x4 = (x as f64).powf(0.25);
    let mut bmax = [0.0f64; 4];
    for sgn in 0..8u32 {
        let su = if sgn & 1 == 0 { -0.5 } else { 0.5 };
        let sv = if sgn & 2 == 0 { -0.5 } else { 0.5 };
        let sw = if sgn & 4 == 0 { -0.5 } else { 0.5 };
        for i in 0..4 {
            let li = su * lv[0][i] + sv * lv[1][i] + sw * lv[2][i];
            bmax[i] = bmax[i].max(x4 * li.exp());
        }
    }
    // coefficient extraction: (a, b, c, d) = V^{-1} x, V[i][k] = theta_i^k
    let vm = w;
    let vinv = inv4(vm); // coef[k] = sum_i vinv[k][i] x_i
    let range = |k: usize| -> (f64, f64) {
        let mut lo = 0.0;
        let mut hi = 0.0;
        for i in 0..4 {
            let t = vinv[k][i] * bmax[i];
            if t < 0.0 { lo += t } else { hi += t }
        }
        (lo.floor() - 1.0, hi.ceil() + 1.0)
    };
    let (d_lo, d_hi) = range(3);
    let (c_lo, c_hi) = range(2);
    let (b_lo, b_hi) = range(1);
    let (d_lo, d_hi, c_lo, c_hi, b_lo, b_hi) = (d_lo as i64, d_hi as i64, c_lo as i64, c_hi as i64, b_lo as i64, b_hi as i64);

    let l_odds = (x + 1) / 2;
    let base = primes_up_to(((x as f64).sqrt() as u64) + 2);
    let pbits = sieve_band(0, l_odds, &base, true, threads);
    let small: Vec<Vec<u32>> = zs.iter().map(|&z| primes_up_to(z as u64)).collect();
    let rbits: Vec<Vec<u32>> = small.iter().map(|sp| sieve_band(0, l_odds, sp, false, threads)).collect();
    eprintln!("[{:.0}s] sieves ready", t0.elapsed().as_secs_f64());
    let bit = |v: &Vec<u32>, n: u64| -> bool { let i = (n - 1) / 2; (v[(i / 32) as usize] >> (i % 32)) & 1 == 1 };

    let nz = zs.len();
    let sets = 1 + nz;
    let rings1 = rings + 1;
    let m: usize = 1usize << m_log2;
    let cells = m * m * m;
    let ring_of = move |n: u64| -> usize {
        let mut r = 0usize;
        let mut thr = x / 2;
        while r < rings && n <= thr {
            r += 1;
            thr /= 2;
        }
        r
    };
    let hash = move |a: i64, b: i64, c: i64, d: i64, j: usize| -> u64 {
        let mut z = (a as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ (b as u64).wrapping_add(0xD1B5_4A32_D192_ED03).wrapping_mul(0xC2B2_AE3D_27D4_EB4F)
            ^ (c as u64).wrapping_mul(0x1656_67B1_9E37_79F9) ^ (d as u64).wrapping_mul(0x27D4_EB2F_1656_67C5) ^ seed.wrapping_add(j as u64 * 0x632B_E5AB);
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    };
    let bad_round = AtomicU64::new(0);
    let xf = x as f64;

    let visit = |d_from: i64, d_to: i64, f: &mut dyn FnMut(i64, i64, i64, i64, u64, f64, f64, f64)| {
        for d in d_from..d_to {
            for c in c_lo..=c_hi {
                for b in b_lo..=b_hi {
                    let mut a_lo = f64::NEG_INFINITY;
                    let mut a_hi = f64::INFINITY;
                    for i in 0..4 {
                        let off = w[i][1] * b as f64 + w[i][2] * c as f64 + w[i][3] * d as f64;
                        a_lo = a_lo.max(-off);
                        a_hi = a_hi.min(bmax[i] - off);
                    }
                    if a_hi <= a_lo {
                        continue;
                    }
                    for a in (a_lo.floor() as i64)..=(a_hi.ceil() as i64) {
                        let e = emb(a, b, c, d);
                        if !(e[0] > 0.0 && e[1] > 0.0 && e[2] > 0.0 && e[3] > 0.0) {
                            continue;
                        }
                        let nf = e[0] * e[1] * e[2] * e[3];
                        if nf > xf + 0.5 || nf < 2.5 {
                            continue;
                        }
                        let nn = nf.round() as u64;
                        if (nf - nn as f64).abs() > 0.05 {
                            bad_round.fetch_add(1, Ordering::Relaxed);
                        }
                        if nn < 3 || nn > x || nn % 2 == 0 {
                            continue;
                        }
                        let lm = nf.ln() / 4.0;
                        let la = [e[0].ln() - lm, e[1].ln() - lm, e[2].ln() - lm];
                        let u = inv[0][0] * la[0] + inv[0][1] * la[1] + inv[0][2] * la[2];
                        let v = inv[1][0] * la[0] + inv[1][1] * la[1] + inv[1][2] * la[2];
                        let w = inv[2][0] * la[0] + inv[2][1] * la[1] + inv[2][2] * la[2];
                        if !(u >= -0.5 && u < 0.5 && v >= -0.5 && v < 0.5 && w >= -0.5 && w < 0.5) {
                            continue;
                        }
                        f(a, b, c, d, nn, u, v, w);
                    }
                }
            }
        }
    };

    let next = AtomicU64::new(0);
    let chunk: i64 = 2;
    let nds = d_hi - d_lo + 1;
    let counts: Vec<Vec<u64>> = thread::scope(|sc| {
        let hs: Vec<_> = (0..threads)
            .map(|_| {
                sc.spawn(|| {
                    let mut cn = vec![0u64; rings1 * sets];
                    loop {
                        let lo = next.fetch_add(chunk as u64, Ordering::Relaxed) as i64;
                        if lo >= nds {
                            break;
                        }
                        visit(d_lo + lo, d_lo + (lo + chunk).min(nds), &mut |a, b, c, d, n, _u, _v, _w| {
                            let r = ring_of(n);
                            if bit(&pbits, n) {
                                cn[r * sets] += 1;
                            }
                            for j in 0..nz {
                                if bit(&rbits[j], n) && gcd(gcd(a, b), gcd(c, d)) == 1 {
                                    cn[r * sets + 1 + j] += 1;
                                }
                            }
                        });
                    }
                    cn
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let mut cnt = vec![0u64; rings1 * sets];
    for cs in &counts {
        for (a, b) in cnt.iter_mut().zip(cs) {
            *a += b;
        }
    }
    let total_primes: u64 = (0..rings1).map(|r| cnt[r * sets]).sum();
    eprintln!("[{:.0}s] pass 0: {} prime-norm points; rough candidates (z={:?}): {:?}; float-round warnings {}", t0.elapsed().as_secs_f64(), total_primes, zs,
        (0..nz).map(|j| (0..rings1).map(|r| cnt[r * sets + 1 + j]).sum::<u64>()).collect::<Vec<_>>(), bad_round.load(Ordering::Relaxed));

    if check {
        let mut split = 0u64;
        let mut n = 3u64;
        while n <= x {
            let r = n % conductor;
            if split_res.contains(&r) && bit(&pbits, n) {
                split += 1;
            }
            n += 2;
        }
        let expect = 4 * split + ram_roots;
        eprintln!("CHECK: prime-norm points {} vs 4 x split primes + ramified roots = {} -> {}", total_primes, expect, if total_primes == expect { "EXACT MATCH" } else { "MISMATCH" });
    }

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

    let hist: Vec<AtomicU32> = (0..rings1 * sets * cells).map(|_| AtomicU32::new(0)).collect();
    let next = AtomicU64::new(0);
    let mf = m as f64;
    thread::scope(|sc| {
        for _ in 0..threads {
            sc.spawn(|| loop {
                let lo = next.fetch_add(chunk as u64, Ordering::Relaxed) as i64;
                if lo >= nds {
                    break;
                }
                visit(d_lo + lo, d_lo + (lo + chunk).min(nds), &mut |a, b, c, d, n, u, v, w| {
                    let r = ring_of(n);
                    let iu = (((u + 0.5) * mf) as usize).min(m - 1);
                    let iv = (((v + 0.5) * mf) as usize).min(m - 1);
                    let iw = (((w + 0.5) * mf) as usize).min(m - 1);
                    let cell = (iu * m + iv) * m + iw;
                    if bit(&pbits, n) {
                        hist[(r * sets) * cells + cell].fetch_add(1, Ordering::Relaxed);
                    }
                    for j in 0..nz {
                        if bit(&rbits[j], n) && gcd(gcd(a, b), gcd(c, d)) == 1 && hash(a, b, c, d, j) <= thr[r * nz + j] {
                            hist[(r * sets + 1 + j) * cells + cell].fetch_add(1, Ordering::Relaxed);
                        }
                    }
                });
            });
        }
    });
    eprintln!("[{:.0}s] pass 1 done", t0.elapsed().as_secs_f64());

    std::fs::create_dir_all(&out_dir).unwrap();
    let stem = format!("{out_dir}/hist_QT{label}_{:.0e}", x as f64).replace("e+", "e");
    let raw: Vec<u8> = hist.iter().flat_map(|a| a.load(Ordering::Relaxed).to_le_bytes()).collect();
    std::fs::write(format!("{stem}.bin"), raw).unwrap();
    let hsum: u64 = (0..rings1).map(|r| (0..cells).map(|i| hist[(r * sets) * cells + i].load(Ordering::Relaxed) as u64).sum::<u64>()).sum();
    let json = format!(
        "{{\"field\": {label}, \"kind\": \"quartic torus\", \"disc\": {disc_val}, \"regulator\": {regulator}, \"X\": {x}, \"m\": {m}, \"rings\": {rings}, \"z\": {zs:?}, \"seed\": {seed}, \
         \"counts\": {cnt:?}, \"hist_primes\": {hsum}, \"floors_ring_major\": [{}], \"seconds\": {{\"total\": {:.1}}}}}",
        floors.iter().map(|f| if f.is_nan() { "null".to_string() } else { format!("{f:.6}") }).collect::<Vec<_>>().join(", "),
        t0.elapsed().as_secs_f64()
    );
    std::fs::write(format!("{stem}.json"), json).unwrap();
    eprintln!("done: {total_primes} prime-norm points counted, {hsum} binned ({}); total {:.0}s -> {stem}.bin", if total_primes == hsum { "match" } else { "MISMATCH" }, t0.elapsed().as_secs_f64());
}
