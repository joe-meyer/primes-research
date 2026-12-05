//! Statistics of omega(n) (distinct prime factors) and Omega(n) (with multiplicity) on a window [A, A + W) of the number line:
//!   - mean and variance of omega, Omega over n in the window;
//!   - lag covariances Cov(f(n), f(n+h)) for h = 1..=64;
//!   - variance of the interval sums S_H(s) = sum_{n=s}^{s+H-1} f(n) over every start s in the window, for a list of H.
//! The independent-prime model (Kubilius, CRT) predicts Cov(h) = sum_{p | h} (1/p - 1/p^2) for omega and the interval variances follow from it;
//! the residual measures structure beyond that model (see omega_analyze.py).
//!
//! Method: segmented sieve over prime powers q^k <= sqrt(hi) accumulating ln q (smooth part), counts of q (omega) and of prime powers (Omega).
//! The leftover ln n - smooth part is either ~0 or ln of one prime > sqrt(hi) (at most one).
//!
//! Usage: omegastats --a 1e9 --w 4e8 [--threads N] [--out ../out/om]

use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Mutex;
use std::thread;
use std::time::Instant;

use gpu_angles::primes_up_to;

fn arg(args: &[String], k: &str, d: &str) -> String {
    args.iter().position(|a| a == k).and_then(|i| args.get(i + 1)).cloned().unwrap_or(d.to_string())
}

const HS: [usize; 30] = [2, 3, 4, 5, 6, 7, 8, 10, 12, 16, 24, 30, 32, 48, 64, 100, 128, 210, 256, 500, 512, 1000, 1024, 2048, 4096, 8192, 16384, 32768, 65536, 1];
const HL: usize = 64;

#[derive(Clone)]
struct Acc {
    n: f64,
    sum: [f64; 2],
    sum2: [f64; 2],
    lag: [[f64; HL + 1]; 2], // sum f(n) f(n+h), h = 0..=HL
    win_n: [f64; HS.len()],
    win_sum: [[f64; HS.len()]; 2],
    win_sum2: [[f64; HS.len()]; 2],
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let a: u64 = arg(&args, "--a", "1e9").parse::<f64>().unwrap() as u64;
    let w: u64 = arg(&args, "--w", "4e8").parse::<f64>().unwrap() as u64;
    let out_dir = arg(&args, "--out", "../out/om");
    let threads: usize = arg(&args, "--threads", "0").parse().unwrap();
    let threads = if threads == 0 { thread::available_parallelism().map(|n| n.get()).unwrap_or(8) } else { threads };
    let t0 = Instant::now();
    let hmax = *HS.iter().max().unwrap();
    let seg: u64 = 1 << 22;
    let hi_total = a + w + hmax as u64 + 8;
    let pr = primes_up_to(((hi_total as f64).sqrt() as u64) + 2);
    let nseg = (w + seg - 1) / seg;
    let next = AtomicU64::new(0);
    let total = Mutex::new(Acc { n: 0.0, sum: [0.0; 2], sum2: [0.0; 2], lag: [[0.0; HL + 1]; 2], win_n: [0.0; HS.len()], win_sum: [[0.0; HS.len()]; 2], win_sum2: [[0.0; HS.len()]; 2] });
    let guess = (a as f64).ln().ln() + 0.26; // for numerically stable second moments
    let gs: Vec<f64> = HS.iter().map(|&h| h as f64 * guess).collect();
    thread::scope(|sc| {
        for _ in 0..threads {
            sc.spawn(|| {
                let l = seg as usize + hmax + HL + 2;
                let mut om = vec![0u8; l];
                let mut bo = vec![0u8; l];
                let mut ls = vec![0f32; l];
                let mut pf: [Vec<u32>; 2] = [vec![0u32; l + 1], vec![0u32; l + 1]];
                let mut acc = Acc { n: 0.0, sum: [0.0; 2], sum2: [0.0; 2], lag: [[0.0; HL + 1]; 2], win_n: [0.0; HS.len()], win_sum: [[0.0; HS.len()]; 2], win_sum2: [[0.0; HS.len()]; 2] };
                loop {
                    let si = next.fetch_add(1, Ordering::Relaxed);
                    if si >= nseg {
                        break;
                    }
                    let lo = a + si * seg;
                    let hi = lo + l as u64; // exclusive
                    om.iter_mut().for_each(|v| *v = 0);
                    bo.iter_mut().for_each(|v| *v = 0);
                    ls.iter_mut().for_each(|v| *v = 0.0);
                    let sq = ((hi as f64).sqrt() as u64) + 1;
                    for &q in &pr {
                        let q = q as u64;
                        if q > sq {
                            break;
                        }
                        let lnq = (q as f64).ln() as f32;
                        let mut pk = q;
                        let mut k = 1;
                        while pk < hi {
                            let mut m = ((lo + pk - 1) / pk) * pk;
                            while m < hi {
                                let i = (m - lo) as usize;
                                if k == 1 {
                                    om[i] += 1;
                                }
                                bo[i] += 1;
                                ls[i] += lnq;
                                m += pk;
                            }
                            pk *= q;
                            k += 1;
                        }
                    }
                    // finalize omega, Omega with leftover prime; prefix sums
                    let mut f0 = vec![0u8; l];
                    let mut f1 = vec![0u8; l];
                    for i in 0..l {
                        let n = lo + i as u64;
                        let left = ((n as f64).ln() as f32 - ls[i]) > 0.5;
                        f0[i] = om[i] + left as u8;
                        f1[i] = bo[i] + left as u8;
                    }
                    for (j, f) in [&f0, &f1].iter().enumerate() {
                        pf[j][0] = 0;
                        for i in 0..l {
                            pf[j][i + 1] = pf[j][i] + f[i] as u32;
                        }
                    }
                    let s = seg as usize;
                    // moments and lags over starts n in [0, seg)
                    for (j, f) in [&f0, &f1].iter().enumerate() {
                        for i in 0..s {
                            let x = f[i] as f64;
                            acc.sum[j] += x;
                            acc.sum2[j] += x * x;
                            for h in 0..=HL {
                                acc.lag[j][h] += x * f[i + h] as f64;
                            }
                        }
                        for (hi_, &h) in HS.iter().enumerate() {
                            let g = gs[hi_];
                            let mut sm = 0.0f64;
                            let mut sm2 = 0.0f64;
                            for st in 0..s {
                                let d = (pf[j][st + h] - pf[j][st]) as f64 - g;
                                sm += d;
                                sm2 += d * d;
                            }
                            acc.win_sum[j][hi_] += sm;
                            acc.win_sum2[j][hi_] += sm2;
                        }
                    }
                    acc.n += s as f64;
                    for hi_ in 0..HS.len() {
                        acc.win_n[hi_] += s as f64;
                    }
                }
                let mut t = total.lock().unwrap();
                t.n += acc.n;
                for j in 0..2 {
                    t.sum[j] += acc.sum[j];
                    t.sum2[j] += acc.sum2[j];
                    for h in 0..=HL {
                        t.lag[j][h] += acc.lag[j][h];
                    }
                    for k in 0..HS.len() {
                        t.win_sum[j][k] += acc.win_sum[j][k];
                        t.win_sum2[j][k] += acc.win_sum2[j][k];
                    }
                }
                for k in 0..HS.len() {
                    t.win_n[k] += acc.win_n[k];
                }
            });
        }
    });
    let t = total.lock().unwrap();
    std::fs::create_dir_all(&out_dir).unwrap();
    let mut js = String::new();
    js += &format!("{{\"A\": {a}, \"W\": {w}, \"N\": {}, \"guess\": {guess}, \"hs\": {:?}, ", t.n, HS);
    for (j, nm) in ["omega", "Omega"].iter().enumerate() {
        js += &format!("\"{nm}\": {{\"sum\": {}, \"sum2\": {}, \"lag\": {:?}, \"win_sum\": {:?}, \"win_sum2\": {:?}, \"win_n\": {:?}}}, ", t.sum[j], t.sum2[j], t.lag[j].to_vec(), t.win_sum[j].to_vec(), t.win_sum2[j].to_vec(), t.win_n.to_vec());
    }
    js += &format!("\"seconds\": {:.1}}}", t0.elapsed().as_secs_f64());
    let stem = format!("{out_dir}/om_{:.0e}_{:.0e}", a as f64, w as f64).replace("e+", "e");
    std::fs::write(format!("{stem}.json"), js).unwrap();
    eprintln!("done A={a:.2e} W={w:.2e} in {:.1}s -> {stem}.json (mean omega {:.4}, Omega {:.4})", t0.elapsed().as_secs_f64(), t.sum[0] / t.n, t.sum[1] / t.n);
}
