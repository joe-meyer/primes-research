//! GPU prime-only histograms on the unit-log 2-torus of a totally real cubic field (I19).
//!
//! Same object as `cubictorus` (see there for the definitions) but no CPU sieve: the kernel enumerates the
//! lattice (a, b, c) of Z[theta], computes the exact norm in wrapping u64 arithmetic, tests it with trial
//! division + deterministic Miller-Rabin, and bins the prime-norm points on the torus.
//!
//! Usage: ctgpu (--field 7|9 | --params out/params_gen_733.json) --x 1e10 [--m-log2 11] [--rings 6]
//!              [--out ../out/ctgpu] [--stats] [--cpu-check]

use std::time::Instant;

use gpu_angles::torus::{arg, geom, Geom, Setup};

const KERNEL: &str = include_str!("../cubic.wgsl");

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let x: u64 = arg(&args, "--x", "1e9").parse::<f64>().unwrap() as u64;
    let m_log2: u32 = arg(&args, "--m-log2", "11").parse().unwrap();
    let rings: u32 = arg(&args, "--rings", "6").parse().unwrap();
    let out_dir = arg(&args, "--out", "../out/ctgpu");
    let s = Setup::load(&args);
    let g = geom(&s, x);
    eprintln!("field {}: regulator {:.4}, X = {x:.3e}", s.field, s.regulator);
    eprintln!("bmax {:?}  c in [{}, {}]  b in [{}, {}]", g.bmax, g.c_lo, g.c_hi, g.b_lo, g.b_hi);
    if args.iter().any(|a| a == "--stats") {
        stats(&s, &g, x, arg(&args, "--stride", "97").parse().unwrap());
        return;
    }
    if args.iter().any(|a| a == "--norm-check") {
        norm_check(&s, &g, x, arg(&args, "--norm-check", "10000000").parse::<f64>().unwrap() as u64);
        return;
    }
    assert!(x < 340_000_000_000_000, "Miller-Rabin bases and the f64 mulmod are valid below 3.4e14");
    run_gpu(&s, &g, x, m_log2, rings, &out_dir, &args);
}

fn run_gpu(s: &Setup, g: &Geom, x: u64, m_log2: u32, rings: u32, out_dir: &str, args: &[String]) {
    use wgpu::util::DeviceExt;
    let t0 = Instant::now();
    let zs: Vec<u32> = arg(args, "--z", "100,1000,2154").split(',').filter(|v| !v.is_empty()).map(|v| v.parse().unwrap()).collect();
    let seed: u64 = arg(args, "--seed", "1").parse().unwrap();
    let nz = zs.len() as u32;
    let sets = 1 + nz as u64;
    let m: u64 = 1 << m_log2;
    let cells = m * m;
    let rings1 = rings as u64 + 1;
    let hist_words = rings1 * sets * cells;
    let rs = (rings1 * sets) as usize;
    // odd primes for trial division: up to max(z, 199), at least the 45 odd primes below 200
    let zmax = zs.iter().copied().max().unwrap_or(0).max(199);
    let odd_primes: Vec<u32> = gpu_angles::primes_up_to(zmax as u64).into_iter().filter(|&p| p > 2).collect();
    let ks: Vec<u32> = zs.iter().map(|&z| odd_primes.iter().filter(|&&p| p <= z).count() as u32).collect();
    let ktd = (*ks.last().unwrap_or(&0)).max(45);
    let instance = wgpu::Instance::new(wgpu::InstanceDescriptor { backends: wgpu::Backends::PRIMARY, ..wgpu::InstanceDescriptor::new_without_display_handle() });
    let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions { power_preference: wgpu::PowerPreference::HighPerformance, ..Default::default() })).expect("adapter");
    let info = adapter.get_info();
    let need = wgpu::Features::SHADER_INT64 | wgpu::Features::SHADER_F64;
    assert!(adapter.features().contains(need), "adapter lacks SHADER_INT64/SHADER_F64");
    let limits = adapter.limits();
    assert!(hist_words * 4 <= limits.max_buffer_size, "histogram too large");
    let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor { label: Some("ctgpu"), required_features: need, required_limits: limits.clone(), ..Default::default() })).expect("device");
    let gpu = megamath::executor::gpu::Gpu::from_parts(info.clone(), false, device, queue);
    let dev = &gpu.device;
    println!("{} | field {} X={:.3e} M=2^{} rings={} z={:?} seed={}", gpu.describe(), s.field, x as f64, m_log2, rings, zs, seed);

    let src = KERNEL
        .replace("__RINGS__", &rings.to_string())
        .replace("__M__", &m.to_string())
        .replace("__BASES7__", &((x >= 2_152_302_898_747) as u32).to_string())
        .replace("__NZMAX__", &nz.max(1).to_string())
        .replace("__NZ__", &nz.to_string())
        .replace("__KS__", &if ks.is_empty() { "0u".to_string() } else { ks.iter().map(|k| format!("{k}u")).collect::<Vec<_>>().join(", ") })
        .replace("__KTD__", &ktd.to_string());
    let module = dev.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("ctgpu"), source: wgpu::ShaderSource::Wgsl(src.into()) });
    for mm in &pollster::block_on(module.get_compilation_info()).messages {
        println!("shader {:?}: {} at {:?}", mm.message_type, mm.message, mm.location);
    }
    let pipeline = dev.create_compute_pipeline(&wgpu::ComputePipelineDescriptor { label: Some("ctgpu"), layout: None, module: &module, entry_point: Some("main"), compilation_options: Default::default(), cache: None });
    let det = s.l1[0] * s.l2[1] - s.l1[1] * s.l2[0];
    let inv = [s.l2[1] / det, -s.l2[0] / det, -s.l1[1] / det, s.l1[0] / det];
    let fvals: [f64; 16] = [s.th[0], s.th[1], s.th[2], g.bmax[0], g.bmax[1], g.bmax[2], inv[0], inv[1], inv[2], inv[3], x as f64, m as f64, (x as f64).cbrt(), 0.0, 0.0, 0.0];
    let fbuf = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: None, contents: bytemuck::cast_slice(&fvals), usage: wgpu::BufferUsages::STORAGE });
    let pbuf = dev.create_buffer(&wgpu::BufferDescriptor { label: None, size: 64 * 4, usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
    let hist_buf = dev.create_buffer(&wgpu::BufferDescriptor { label: None, size: hist_words * 4, usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC, mapped_at_creation: false });
    let stats_buf = dev.create_buffer(&wgpu::BufferDescriptor { label: None, size: 16 * 4, usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
    let pr_buf = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: None, contents: bytemuck::cast_slice(&odd_primes), usage: wgpu::BufferUsages::STORAGE });
    let thr_buf = dev.create_buffer(&wgpu::BufferDescriptor { label: None, size: ((rings1 * nz.max(1) as u64) * 8).max(16), usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
    let cnt_buf = dev.create_buffer(&wgpu::BufferDescriptor { label: None, size: (rs as u64) * 4, usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
    let cnt_stage = dev.create_buffer(&wgpu::BufferDescriptor { label: None, size: (rs as u64) * 4, usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
    let bg = dev.create_bind_group(&wgpu::BindGroupDescriptor {
        label: None,
        layout: &pipeline.get_bind_group_layout(0),
        entries: &[
            wgpu::BindGroupEntry { binding: 0, resource: pbuf.as_entire_binding() },
            wgpu::BindGroupEntry { binding: 1, resource: fbuf.as_entire_binding() },
            wgpu::BindGroupEntry { binding: 2, resource: hist_buf.as_entire_binding() },
            wgpu::BindGroupEntry { binding: 3, resource: stats_buf.as_entire_binding() },
            wgpu::BindGroupEntry { binding: 4, resource: pr_buf.as_entire_binding() },
            wgpu::BindGroupEntry { binding: 5, resource: thr_buf.as_entire_binding() },
            wgpu::BindGroupEntry { binding: 6, resource: cnt_buf.as_entire_binding() },
        ],
    });
    let nb = (g.b_hi - g.b_lo + 1) as u32;
    let gx = nb.div_ceil(256);
    assert!(gx <= 65535, "b range too large for one dispatch row");
    let mut params = [0u32; 64];
    params[0] = x as u32;
    params[1] = (x >> 32) as u32;
    params[5] = g.b_lo as i32 as u32;
    params[6] = nb;
    params[7] = s.poly[0] as i32 as u32;
    params[8] = s.poly[1] as i32 as u32;
    params[9] = s.poly[2] as i32 as u32;
    params[11] = seed as u32;
    params[12] = (seed >> 32) as u32;
    let ncs = g.c_hi - g.c_lo + 1;
    let mut cnt = vec![0u64; rs];
    let mut t_pass = [0f64; 2];
    let first_pass = if nz == 0 { 1 } else { 0 };
    for pass in first_pass..2u32 {
        if pass == 1 && nz > 0 {
            // acceptance thresholds exactly as cubictorus: p = primes / candidates per (ring, model)
            let mut thr = vec![0u32; (rings1 as usize) * nz as usize * 2];
            for r in 0..rings1 as usize {
                for j in 0..nz as usize {
                    let cand = cnt[r * sets as usize + 1 + j] as f64;
                    let p = if cand > 0.0 { (cnt[r * sets as usize] as f64 / cand).min(1.0) } else { 0.0 };
                    let t: u64 = if p >= 1.0 { u64::MAX } else { (p * 18446744073709551616.0) as u64 };
                    thr[(r * nz as usize + j) * 2] = t as u32;
                    thr[(r * nz as usize + j) * 2 + 1] = (t >> 32) as u32;
                }
            }
            gpu.queue.write_buffer(&thr_buf, 0, bytemuck::cast_slice(&thr));
        }
        params[10] = pass;
        let mut cs: i64 = 1; // c values per dispatch, adapted to keep each dispatch near 0.3 s (Windows TDR is about 2 s)
        let mut c = g.c_lo;
        let tg = Instant::now();
        let mut last_report = Instant::now();
        let mut ndisp = 0u64;
        while c <= g.c_hi {
            let n = cs.min(g.c_hi - c + 1).min(65535);
            params[4] = c as i32 as u32;
            gpu.queue.write_buffer(&pbuf, 0, bytemuck::cast_slice(&params));
            let td = Instant::now();
            let mut enc = dev.create_command_encoder(&Default::default());
            {
                let mut p = enc.begin_compute_pass(&Default::default());
                p.set_pipeline(&pipeline);
                p.set_bind_group(0, &bg, &[]);
                p.dispatch_workgroups(gx, n as u32, 1);
            }
            if pass == 0 {
                enc.copy_buffer_to_buffer(&cnt_buf, 0, &cnt_stage, 0, (rs as u64) * 4);
            }
            gpu.queue.submit([enc.finish()]);
            gpu.wait().expect("wait");
            if pass == 0 {
                let v = gpu.read_back(&cnt_stage, (rs as u64) * 4).expect("counts");
                for (a, b) in cnt.iter_mut().zip(v.iter()) { *a += *b as u64; }
                gpu.queue.write_buffer(&cnt_buf, 0, bytemuck::cast_slice(&vec![0u32; rs]));
            }
            let dt = td.elapsed().as_secs_f64();
            c += n;
            ndisp += 1;
            if dt < 0.15 { cs = (cs * 2).min(65535); } else if dt > 0.8 { cs = (cs / 2).max(1); }
            if last_report.elapsed().as_secs_f64() > 30.0 {
                println!("pass {pass}: c {}/{}  cs {cs}  dispatches {ndisp}  {:.0}s", c - g.c_lo, ncs, tg.elapsed().as_secs_f64());
                last_report = Instant::now();
            }
        }
        gpu.check_health().expect("device health");
        t_pass[pass as usize] = tg.elapsed().as_secs_f64();
        if pass == 0 {
            let primes0: u64 = (0..rings1 as usize).map(|r| cnt[r * sets as usize]).sum();
            println!("[{:.0}s] pass 0: {primes0} prime-norm points; rough candidates {:?}", t0.elapsed().as_secs_f64(),
                (0..nz as usize).map(|j| (0..rings1 as usize).map(|r| cnt[r * sets as usize + 1 + j]).sum::<u64>()).collect::<Vec<_>>());
        }
    }
    let t_gpu = t_pass[0] + t_pass[1];
    let stage = dev.create_buffer(&wgpu::BufferDescriptor { label: None, size: hist_words * 4, usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
    let mut enc = dev.create_command_encoder(&Default::default());
    enc.copy_buffer_to_buffer(&hist_buf, 0, &stage, 0, hist_words * 4);
    gpu.queue.submit([enc.finish()]);
    let hist = gpu.read_back(&stage, hist_words * 4).expect("hist");
    let sstage = dev.create_buffer(&wgpu::BufferDescriptor { label: None, size: 64, usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
    let mut enc = dev.create_command_encoder(&Default::default());
    enc.copy_buffer_to_buffer(&stats_buf, 0, &sstage, 0, 64);
    gpu.queue.submit([enc.finish()]);
    let st = gpu.read_back(&sstage, 64).expect("stats");
    // prime points per ring from the histogram (set 0), cross-checked against pass 0
    let prime_hist: Vec<u64> = (0..rings1 as usize).map(|r| {
        let base = r * sets as usize * cells as usize;
        hist[base..base + cells as usize].iter().map(|&v| v as u64).sum()
    }).collect();
    let total: u64 = prime_hist.iter().sum();
    if nz > 0 {
        let c0: Vec<u64> = (0..rings1 as usize).map(|r| cnt[r * sets as usize]).collect();
        println!("pass 0 vs histogram prime counts per ring: {}", if c0 == prime_hist { "match" } else { "MISMATCH" });
    } else {
        for r in 0..rings1 as usize { cnt[r * sets as usize] = prime_hist[r]; }
    }
    // floors as cubictorus: 1 - p
    let mut floors = vec![f64::NAN; rings1 as usize * nz as usize];
    for r in 0..rings1 as usize {
        for j in 0..nz as usize {
            let cand = cnt[r * sets as usize + 1 + j] as f64;
            let p = if cand > 0.0 { (cnt[r * sets as usize] as f64 / cand).min(1.0) } else { 0.0 };
            floors[r * nz as usize + j] = 1.0 - p;
        }
    }
    std::fs::create_dir_all(out_dir).unwrap();
    let stem = format!("{out_dir}/hist_CT{}_{:.0e}", s.field, x as f64).replace("e+", "e");
    std::fs::write(format!("{stem}.bin"), bytemuck::cast_slice(&hist)).unwrap();
    let json = format!(
        "{{\"field\": {}, \"kind\": \"cubic torus (gpu)\", \"disc\": {}, \"regulator\": {}, \"X\": {x}, \"m\": {m}, \"rings\": {rings}, \"z\": {zs:?}, \"seed\": {seed}, \"counts\": {cnt:?}, \"hist_primes\": {total}, \"floors_ring_major\": [{}], \"adapter\": \"{}\", \"exact_cell_rejects\": {}, \"seconds\": {{\"pass0\": {:.1}, \"pass1\": {:.1}, \"total\": {:.1}}}}}",
        s.field, s.disc, s.regulator,
        floors.iter().map(|f| if f.is_nan() { "null".to_string() } else { format!("{f:.6}") }).collect::<Vec<_>>().join(", "),
        info.name, st[4], t_pass[0], t_pass[1], t0.elapsed().as_secs_f64()
    );
    std::fs::write(format!("{stem}.json"), json).unwrap();
    println!("done: {total} prime-norm points; per ring {prime_hist:?}; f64-cell rejects {}; gpu {t_gpu:.1}s (pass 0 {:.1}s, pass 1 {:.1}s) total {:.1}s -> {stem}.bin", st[4], t_pass[0], t_pass[1], t0.elapsed().as_secs_f64());
    if args.iter().any(|a| a == "--check") {
        check_split(s, x, total);
    }
}

/// Exact identity for the built-in cyclic fields: #prime-norm points = 3 x #split primes + 1 (ramified prime).
fn check_split(s: &Setup, x: u64, total: u64) {
    if s.general {
        println!("--check is only implemented for the cyclic cubic fields (use the CPU histogram comparison for general fields)");
        return;
    }
    let threads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(8);
    let base = gpu_angles::primes_up_to(((x as f64).sqrt() as u64) + 2);
    let l_odds = (x + 1) / 2;
    let bits = gpu_angles::sieve_band(0, l_odds, &base, true, threads);
    let cube: Vec<bool> = { let mut c = vec![false; s.modulus as usize]; for t in 1..s.modulus { c[((t * t % s.modulus) * t % s.modulus) as usize] = true; } c };
    let mut split = 0u64;
    let mut n = 3u64;
    while n <= x {
        let r = n % s.modulus;
        let sp = if s.field == 9 { r != 0 && cube[r as usize] } else { r == 1 || r == s.modulus - 1 };
        let i = (n - 1) / 2;
        if sp && (bits[(i / 32) as usize] >> (i % 32)) & 1 == 1 {
            split += 1;
        }
        n += 2;
    }
    let expect = 3 * split + 1;
    println!("CHECK: prime-norm points {total} vs 3 x split primes + 1 = {expect} -> {}", if total == expect { "EXACT MATCH" } else { "MISMATCH" });
}

/// Wrapping-i64 determinant (what the kernel computes) against the i128 exact norm, over the enumerated points.
fn norm_check(s: &Setup, g: &Geom, x: u64, limit: u64) {
    let th = s.th;
    let (pp, qq, rr) = (s.poly[0], s.poly[1], s.poly[2]);
    let (mut checked, mut bad) = (0u64, 0u64);
    'outer: for c in g.c_lo..=g.c_hi {
        let cf = c as f64;
        for b in g.b_lo..=g.b_hi {
            let bf = b as f64;
            let (mut a_lo, mut a_hi) = (f64::NEG_INFINITY, f64::INFINITY);
            for i in 0..3 {
                let off = bf * th[i] + cf * th[i] * th[i];
                a_lo = a_lo.max(-off);
                a_hi = a_hi.min(g.bmax[i] - off);
            }
            if a_hi <= a_lo {
                continue;
            }
            for a in (a_lo.floor() as i64)..=(a_hi.ceil() as i64).min(a_lo.floor() as i64 + 200) {
                let e = [a as f64 + bf * th[0] + cf * th[0] * th[0], a as f64 + bf * th[1] + cf * th[1] * th[1], a as f64 + bf * th[2] + cf * th[2] * th[2]];
                if !(e[0] > 0.0 && e[1] > 0.0 && e[2] > 0.0) || e[0] * e[1] * e[2] > x as f64 * 1.000001 + 5.0 {
                    continue;
                }
                let exact = {
                    let (ai, bi, ci, p, q, r) = (a as i128, b as i128, c as i128, pp as i128, qq as i128, rr as i128);
                    let m00 = ai; let m01 = -r * ci; let m02 = -r * (bi - p * ci);
                    let m10 = bi; let m11 = ai - q * ci; let m12 = -r * ci - q * (bi - p * ci);
                    let m20 = ci; let m21 = bi - p * ci; let m22 = (ai - q * ci) - p * (bi - p * ci);
                    m00 * (m11 * m22 - m12 * m21) - m01 * (m10 * m22 - m12 * m20) + m02 * (m10 * m21 - m11 * m20)
                };
                let wrapped = {
                    let (p, q, r) = (pp, qq, rr);
                    let bp = b.wrapping_sub(p.wrapping_mul(c));
                    let aq = a.wrapping_sub(q.wrapping_mul(c));
                    let m01 = (-r).wrapping_mul(c);
                    let m02 = (-r).wrapping_mul(bp);
                    let m12 = (-r).wrapping_mul(c).wrapping_sub(q.wrapping_mul(bp));
                    let m22 = aq.wrapping_sub(p.wrapping_mul(bp));
                    let t1 = a.wrapping_mul(aq.wrapping_mul(m22).wrapping_sub(m12.wrapping_mul(bp)));
                    let t2 = m01.wrapping_mul(b.wrapping_mul(m22).wrapping_sub(m12.wrapping_mul(c)));
                    let t3 = m02.wrapping_mul(b.wrapping_mul(bp).wrapping_sub(aq.wrapping_mul(c)));
                    t1.wrapping_sub(t2).wrapping_add(t3)
                };
                checked += 1;
                if wrapped as i128 != exact {
                    bad += 1;
                }
                if checked >= limit {
                    break 'outer;
                }
            }
        }
    }
    println!("norm check: {checked} points, wrapped i64 vs i128 exact norm: {bad} mismatches -> {}", if bad == 0 { "OK" } else { "FAIL" });
}

/// CPU statistics of the box: how many (c, b) rows, how many a candidates, how many pass each filter.
fn stats(s: &Setup, g: &Geom, x: u64, stride: i64) {
    let t0 = Instant::now();
    let th = s.th;
    let ln3 = 3.0f64;
    let det = s.l1[0] * s.l2[1] - s.l1[1] * s.l2[0];
    let inv = [[s.l2[1] / det, -s.l2[0] / det], [-s.l1[1] / det, s.l1[0] / det]];
    let xf = x as f64;
    let (mut rows, mut nonempty, mut cand, mut pos, mut nle, mut incell) = (0u64, 0u64, 0f64, 0f64, 0f64, 0f64);
    let mut c = g.c_lo;
    while c <= g.c_hi {
        let cf = c as f64;
        for b in g.b_lo..=g.b_hi {
            rows += 1;
            let bf = b as f64;
            let (mut a_lo, mut a_hi) = (f64::NEG_INFINITY, f64::INFINITY);
            for i in 0..3 {
                let off = bf * th[i] + cf * th[i] * th[i];
                a_lo = a_lo.max(-off);
                a_hi = a_hi.min(g.bmax[i] - off);
            }
            if a_hi <= a_lo {
                continue;
            }
            nonempty += 1;
            let (lo, hi) = (a_lo.floor() as i64, a_hi.ceil() as i64);
            cand += (hi - lo + 1) as f64;
            // sample a along the row to estimate the pass fractions
            let step = ((hi - lo) / 64).max(1);
            let (mut n_s, mut p_s, mut l_s, mut c_s) = (0.0, 0.0, 0.0, 0.0);
            let mut a = lo;
            while a <= hi {
                n_s += 1.0;
                let e = [a as f64 + bf * th[0] + cf * th[0] * th[0], a as f64 + bf * th[1] + cf * th[1] * th[1], a as f64 + bf * th[2] + cf * th[2] * th[2]];
                if e[0] > 0.0 && e[1] > 0.0 && e[2] > 0.0 {
                    p_s += 1.0;
                    let nf = e[0] * e[1] * e[2];
                    if nf <= xf && nf >= 1.0 {
                        l_s += 1.0;
                        let lm = nf.ln() / ln3;
                        let la = [e[0].ln() - lm, e[1].ln() - lm];
                        let u = inv[0][0] * la[0] + inv[0][1] * la[1];
                        let v = inv[1][0] * la[0] + inv[1][1] * la[1];
                        if (-0.5..0.5).contains(&u) && (-0.5..0.5).contains(&v) {
                            c_s += 1.0;
                        }
                    }
                }
                a += step;
            }
            let scale = (hi - lo + 1) as f64 / n_s;
            pos += p_s * scale;
            nle += l_s * scale;
            incell += c_s * scale;
        }
        c += stride;
    }
    let f = stride as f64;
    eprintln!(
        "[{:.1}s] stride {stride}: rows {} (x{f} = {:.3e}), nonempty {} (x{f} = {:.3e}), a-candidates {:.3e}, totally positive {:.3e}, N<=X {:.3e}, in cell {:.3e}  (odd about half)",
        t0.elapsed().as_secs_f64(), rows, rows as f64 * f, nonempty, nonempty as f64 * f, cand * f, pos * f, nle * f, incell * f
    );
}
