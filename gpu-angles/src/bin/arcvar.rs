//! Arc-count variance from an angle histogram written by `angles`.
//!
//! Usage: arcvar <stem>   (reads <stem>.bin and <stem>.json; writes <stem>.arcvar.json)
//! For every ring slot, the full disk (sum of all slots), and every set (primes, Granville models):
//! for arcs of L whole bins, L on a geometric ladder, the count in the arc starting at every one of
//! the M bin positions (circular), and its mean and variance. Arcs made of whole bins have exactly
//! equal angular length, so there is no boundary jitter.

use std::fmt::Write as _;
use std::thread;

fn field(json: &str, key: &str) -> String {
    let k = format!("\"{key}\": ");
    let i = json.find(&k).unwrap_or_else(|| panic!("missing {key}")) + k.len();
    let rest = &json[i..];
    let end = if rest.starts_with('[') { rest.find(']').unwrap() + 1 } else { rest.find([',', '}']).unwrap() };
    rest[..end].trim().to_string()
}

fn main() {
    let stem = std::env::args().nth(1).expect("usage: arcvar <stem>");
    let json = std::fs::read_to_string(format!("{stem}.json")).expect("json");
    let bins: usize = field(&json, "bins").parse().unwrap();
    let rings: usize = field(&json, "rings").parse().unwrap();
    let z = field(&json, "z");
    let nz = z.trim_matches(['[', ']']).split(',').filter(|s| !s.trim().is_empty()).count();
    let sets = 1 + nz;
    let rings1 = rings + 1;
    let raw = std::fs::read(format!("{stem}.bin")).expect("bin");
    let hist: Vec<u32> = raw.chunks_exact(4).map(|c| u32::from_le_bytes([c[0], c[1], c[2], c[3]])).collect();
    assert_eq!(hist.len(), rings1 * sets * bins);

    // arc lengths in bins: geometric ladder from 1 to bins/20, about 8 per decade
    let mut ls: Vec<usize> = Vec::new();
    let mut l = 1.0f64;
    while (l as usize) <= bins / 20 {
        let li = l.round() as usize;
        if ls.last() != Some(&li) {
            ls.push(li);
        }
        l *= 10f64.powf(1.0 / 8.0);
    }

    // jobs: (slot, set) where slot in 0..rings1 is a ring and slot rings1 is the full disk
    let jobs: Vec<(usize, usize)> = (0..=rings1).flat_map(|r| (0..sets).map(move |s| (r, s))).collect();
    let threads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(8);
    let results: Vec<(usize, usize, u64, Vec<(usize, f64, f64)>)> = thread::scope(|sc| {
        let chunks: Vec<Vec<(usize, usize)>> = (0..threads).map(|t| jobs.iter().copied().skip(t).step_by(threads).collect()).collect();
        let hs: Vec<_> = chunks
            .into_iter()
            .map(|chunk| {
                let hist = &hist;
                let ls = &ls;
                sc.spawn(move || {
                    let mut out = Vec::new();
                    for (r, s) in chunk {
                        let mut h = vec![0u64; bins];
                        if r < rings1 {
                            let off = (r * sets + s) * bins;
                            for i in 0..bins {
                                h[i] = hist[off + i] as u64;
                            }
                        } else {
                            for rr in 0..rings1 {
                                let off = (rr * sets + s) * bins;
                                for i in 0..bins {
                                    h[i] += hist[off + i] as u64;
                                }
                            }
                        }
                        let total: u64 = h.iter().sum();
                        // circular prefix sums
                        let mut pre = vec![0u64; 2 * bins + 1];
                        for i in 0..2 * bins {
                            pre[i + 1] = pre[i] + h[i % bins];
                        }
                        let mut row = Vec::new();
                        for &l in ls {
                            let (mut s1, mut s2) = (0f64, 0f64);
                            for i in 0..bins {
                                let c = (pre[i + l] - pre[i]) as f64;
                                s1 += c;
                                s2 += c * c;
                            }
                            let mean = s1 / bins as f64;
                            let var = s2 / bins as f64 - mean * mean;
                            row.push((l, mean, var));
                        }
                        out.push((r, s, total, row));
                    }
                    out
                })
            })
            .collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });

    let mut j = String::new();
    write!(j, "{{\"source\": \"{stem}\", \"bins\": {bins}, \"rings\": {rings}, \"sets\": {sets}, \"slots\": [").unwrap();
    let mut first = true;
    let mut sorted = results;
    sorted.sort_by_key(|(r, s, _, _)| (*r, *s));
    for (r, s, total, row) in sorted {
        if !first {
            j.push_str(", ");
        }
        first = false;
        let slot = if r < rings1 { r.to_string() } else { "\"all\"".to_string() };
        write!(j, "{{\"slot\": {slot}, \"set\": {s}, \"N\": {total}, \"L\": {:?}, \"mean\": [{}], \"var\": [{}]}}",
            row.iter().map(|x| x.0).collect::<Vec<_>>(),
            row.iter().map(|x| format!("{:.6}", x.1)).collect::<Vec<_>>().join(", "),
            row.iter().map(|x| format!("{:.6}", x.2)).collect::<Vec<_>>().join(", ")).unwrap();
    }
    j.push_str("]}");
    std::fs::write(format!("{stem}.arcvar.json"), j).expect("write");
    println!("wrote {stem}.arcvar.json ({} arc lengths)", ls.len());
}
