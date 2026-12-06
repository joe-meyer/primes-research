//! GPU histograms on the unit-log 3-torus of a totally real cyclic quartic field (I19c).
//!
//! Same object as `quartictorus` (definitions there) but enumerated on the GPU: the kernel walks the lattice
//! (a, b, c, d) of the integral basis, computes the exact norm as a wrapping i64 determinant of the integer
//! multiplication matrix, tests it with trial division + deterministic Miller-Rabin, and bins prime-norm points
//! (and, with --z, the thinned z-rough null models) on the torus. Output layout and file names equal the CPU ones.
//!
//! Usage: qtgpu --x 1e10 [--params ../out/params_q_17.json] [--m-log2 7] [--rings 6] [--z 100,1000,2154 | --z ""]
//!              [--seed 1] [--out ../out/qtgpu] [--check] [--norm-check N]

use std::time::Instant;

use gpu_angles::torus::arg;
use gpu_angles::torus4::Setup4;

const KERNEL: &str = include_str!("../quartic.wgsl");

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let x: u64 = arg(&args, "--x", "1e9").parse::<f64>().unwrap() as u64;
    let m_log2: u32 = arg(&args, "--m-log2", "7").parse().unwrap();
    let rings: u32 = arg(&args, "--rings", "6").parse().unwrap();
    let out_dir = arg(&args, "--out", "../out/qtgpu");
    let s = Setup4::load(&args, x);
    eprintln!("Q{}: regulator {:.4}, X = {x:.3e}", s.label, s.regulator);
    eprintln!("bmax {:?}  d in {:?}  c in {:?}  b in {:?}", s.bmax, s.d_range, s.c_range, s.b_range);
    if args.iter().any(|a| a == "--norm-check") {
        norm_check(&s, x, arg(&args, "--norm-check", "10000000").parse::<f64>().unwrap() as u64);
        return;
    }
    assert!(x < 340_000_000_000_000, "Miller-Rabin bases and the f64 mulmod are valid below 3.4e14");
    run_gpu(&s, x, m_log2, rings, &out_dir, &args);
}

fn run_gpu(s: &Setup4, x: u64, m_log2: u32, rings: u32, out_dir: &str, args: &[String]) {
    use wgpu::util::DeviceExt;
    let t0 = Instant::now();
    let zs: Vec<u32> = arg(args, "--z", "100,1000,2154").split(',').filter(|v| !v.is_empty()).map(|v| v.parse().unwrap()).collect();
    let seed: u64 = arg(args, "--seed", "1").parse().unwrap();
    let nz = zs.len() as u32;
    let sets = 1 + nz as u64;
    let m: u64 = 1 << m_log2;
    let cells = m * m * m;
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
    let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor { label: Some("qtgpu"), required_features: need, required_limits: limits.clone(), ..Default::default() })).expect("device");
    let gpu = megamath::executor::gpu::Gpu::from_parts(info.clone(), false, device, queue);
    let dev = &gpu.device;
    println!("{} | field Q{} X={:.3e} M=2^{} rings={} z={:?} seed={}", gpu.describe(), s.label, x as f64, m_log2, rings, zs, seed);

    let src = KERNEL
        .replace("__RINGS__", &rings.to_string())
        .replace("__M__", &m.to_string())
        .replace("__BASES7__", &((x >= 2_152_302_898_747) as u32).to_string())
        .replace("__NZMAX__", &nz.max(1).to_string())
        .replace("__NZ__", &nz.to_string())
        .replace("__KS__", &if ks.is_empty() { "0u".to_string() } else { ks.iter().map(|k| format!("{k}u")).collect::<Vec<_>>().join(", ") })
        .replace("__KTD__", &ktd.to_string());
    let module = dev.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("qtgpu"), source: wgpu::ShaderSource::Wgsl(src.into()) });
    for mm in &pollster::block_on(module.get_compilation_info()).messages {
        println!("shader {:?}: {} at {:?}", mm.message_type, mm.message, mm.location);
    }
    let pipeline = dev.create_compute_pipeline(&wgpu::ComputePipelineDescriptor { label: Some("qtgpu"), layout: None, module: &module, entry_point: Some("main"), compilation_options: Default::default(), cache: None });
    let mut fvals = [0f64; 32];
    for i in 0..4 { for k in 0..4 { fvals[i * 4 + k] = s.w[i][k]; } fvals[16 + i] = s.bmax[i]; }
    for r in 0..3 { for c in 0..3 { fvals[20 + r * 3 + c] = s.inv[r][c]; } }
    fvals[29] = x as f64; fvals[30] = m as f64; fvals[31] = (x as f64).powf(0.25);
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
    let (b_lo, b_hi) = s.b_range; let (c_lo, c_hi) = s.c_range; let (d_lo, d_hi) = s.d_range;
    let nb = (b_hi - b_lo + 1) as u32;
    let gx = nb.div_ceil(256);
    assert!(gx <= 65535, "b range too large for one dispatch row");
    let mut params = [0u32; 64];
    params[0] = x as u32;
    params[1] = (x >> 32) as u32;
    params[5] = b_lo as i32 as u32;
    params[6] = nb;
    params[11] = seed as u32;
    params[12] = (seed >> 32) as u32;
    for j in 0..3 { for k in 0..16 { params[16 + 16 * j + k] = s.mm[j][k] as u32; } }
    let ncs = c_hi - c_lo + 1;
    let nds = d_hi - d_lo + 1;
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
        let mut cs: i64 = 1; // c values per dispatch
        let mut dsl: i64 = 1; // d values per dispatch (only once cs covers all c), adapted to keep each dispatch near 0.3 s (TDR ~2 s)
        let (mut c, mut d) = (c_lo, d_lo);
        let tg = Instant::now();
        let mut last_report = Instant::now();
        let mut ndisp = 0u64;
        while d <= d_hi {
            let cn = cs.min(c_hi - c + 1).min(65535);
            let dn = if c == c_lo && cn == ncs { dsl.min(d_hi - d + 1).min(65535) } else { 1 };
            params[4] = c as i32 as u32;
            params[7] = d as i32 as u32;
            gpu.queue.write_buffer(&pbuf, 0, bytemuck::cast_slice(&params));
            let td = Instant::now();
            let mut enc = dev.create_command_encoder(&Default::default());
            {
                let mut p = enc.begin_compute_pass(&Default::default());
                p.set_pipeline(&pipeline);
                p.set_bind_group(0, &bg, &[]);
                p.dispatch_workgroups(gx, cn as u32, dn as u32);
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
            c += cn;
            if c > c_hi { c = c_lo; d += dn; }
            ndisp += 1;
            if dt < 0.15 { if cs < ncs { cs = (cs * 2).min(ncs); } else { dsl = (dsl * 2).min(4); } }
            else if dt > 0.8 { if dsl > 1 { dsl /= 2; } else { cs = (cs / 2).max(1); } }
            if last_report.elapsed().as_secs_f64() > 30.0 {
                println!("pass {pass}: d {}/{} c {}/{}  cs {cs} dsl {dsl}  dispatches {ndisp}  {:.0}s", d - d_lo, nds, c - c_lo, ncs, tg.elapsed().as_secs_f64());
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
    let stem = format!("{out_dir}/hist_QT{}_{:.0e}", s.label, x as f64).replace("e+", "e");
    std::fs::write(format!("{stem}.bin"), bytemuck::cast_slice(&hist)).unwrap();
    let json = format!(
        "{{\"field\": {}, \"kind\": \"quartic torus (gpu)\", \"disc\": {}, \"regulator\": {}, \"X\": {x}, \"m\": {m}, \"rings\": {rings}, \"z\": {zs:?}, \"seed\": {seed}, \"counts\": {cnt:?}, \"hist_primes\": {total}, \"floors_ring_major\": [{}], \"adapter\": \"{}\", \"exact_cell_rejects\": {}, \"seconds\": {{\"pass0\": {:.1}, \"pass1\": {:.1}, \"total\": {:.1}}}}}",
        s.label, s.disc, s.regulator,
        floors.iter().map(|f| if f.is_nan() { "null".to_string() } else { format!("{f:.6}") }).collect::<Vec<_>>().join(", "),
        info.name, st[4], t_pass[0], t_pass[1], t0.elapsed().as_secs_f64()
    );
    std::fs::write(format!("{stem}.json"), json).unwrap();
    println!("done: {total} prime-norm points; per ring {prime_hist:?}; f64-cell rejects {}; gpu {t_gpu:.1}s (pass 0 {:.1}s, pass 1 {:.1}s) total {:.1}s -> {stem}.bin", st[4], t_pass[0], t_pass[1], t0.elapsed().as_secs_f64());
    if args.iter().any(|a| a == "--check") {
        check_split(s, x, total);
    }
}

/// Exact identity: #prime-norm points = 4 x #{odd primes p <= X with p mod conductor in split residues} + ramified roots.
fn check_split(s: &Setup4, x: u64, total: u64) {
    let threads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(8);
    let base = gpu_angles::primes_up_to(((x as f64).sqrt() as u64) + 2);
    let band: u64 = 1 << 31; // numbers per band
    let mut split = 0u64;
    let mut lo = 0u64;
    while lo < x {
        let hi = (lo + band).min(x + 1);
        let l_odds = (hi - lo) / 2 + (hi - lo) % 2;
        let bits = gpu_angles::sieve_band(lo, l_odds, &base, true, threads);
        for i in 0..l_odds {
            let n = lo + 1 + 2 * i;
            if n > x { break; }
            if n >= 3 && s.split_res.contains(&(n % s.conductor)) && (bits[(i / 32) as usize] >> (i % 32)) & 1 == 1 {
                split += 1;
            }
        }
        lo += band;
    }
    let expect = 4 * split + s.ram_roots;
    println!("CHECK: prime-norm points {total} vs 4 x split primes + ramified roots = {expect} -> {}", if total == expect { "EXACT MATCH" } else { "MISMATCH" });
}

/// Wrapping-i64 determinant (what the kernel computes) against the i128 exact norm, over enumerated points.
fn norm_check(s: &Setup4, x: u64, limit: u64) {
    let (mut checked, mut bad) = (0u64, 0u64);
    let (d_lo, d_hi) = s.d_range; let (c_lo, c_hi) = s.c_range; let (b_lo, b_hi) = s.b_range;
    let stride = 1 + (d_hi - d_lo) / 40;
    'outer: for d in (d_lo..=d_hi).step_by(stride as usize) {
        for c in c_lo..=c_hi {
            for b in b_lo..=b_hi {
                let (mut a_lo, mut a_hi) = (f64::NEG_INFINITY, f64::INFINITY);
                for i in 0..4 {
                    let off = s.w[i][1] * b as f64 + s.w[i][2] * c as f64 + s.w[i][3] * d as f64;
                    a_lo = a_lo.max(-off);
                    a_hi = a_hi.min(s.bmax[i] - off);
                }
                if a_hi <= a_lo { continue; }
                for a in (a_lo.floor() as i64)..=(a_hi.ceil() as i64).min(a_lo.floor() as i64 + 50) {
                    let mut e = [0.0f64; 4];
                    for i in 0..4 { e[i] = a as f64 * s.w[i][0] + b as f64 * s.w[i][1] + c as f64 * s.w[i][2] + d as f64 * s.w[i][3]; }
                    if !(e.iter().all(|v| *v > 0.0)) || e[0] * e[1] * e[2] * e[3] > x as f64 * 1.000001 + 5.0 { continue; }
                    let exact = s.norm_i128(a, b, c, d);
                    let wrapped = norm_wrapped(s, a, b, c, d);
                    checked += 1;
                    if wrapped as i128 != exact { bad += 1; }
                    if checked >= limit { break 'outer; }
                }
            }
        }
    }
    println!("norm check: {checked} points, wrapped i64 vs i128 exact norm: {bad} mismatches -> {}", if bad == 0 { "OK" } else { "FAIL" });
}

fn norm_wrapped(s: &Setup4, a: i64, b: i64, c: i64, d: i64) -> i64 {
    let mut m = [0i64; 16];
    for k in 0..16 {
        m[k] = b.wrapping_mul(s.mm[0][k] as i64).wrapping_add(c.wrapping_mul(s.mm[1][k] as i64)).wrapping_add(d.wrapping_mul(s.mm[2][k] as i64));
    }
    for k in [0, 5, 10, 15] { m[k] = m[k].wrapping_add(a); }
    let mul = |p: i64, q: i64| p.wrapping_mul(q);
    let s0 = mul(m[0], m[5]).wrapping_sub(mul(m[4], m[1]));
    let s1 = mul(m[0], m[6]).wrapping_sub(mul(m[4], m[2]));
    let s2 = mul(m[0], m[7]).wrapping_sub(mul(m[4], m[3]));
    let s3 = mul(m[1], m[6]).wrapping_sub(mul(m[5], m[2]));
    let s4 = mul(m[1], m[7]).wrapping_sub(mul(m[5], m[3]));
    let s5 = mul(m[2], m[7]).wrapping_sub(mul(m[6], m[3]));
    let c5 = mul(m[10], m[15]).wrapping_sub(mul(m[14], m[11]));
    let c4 = mul(m[9], m[15]).wrapping_sub(mul(m[13], m[11]));
    let c3 = mul(m[9], m[14]).wrapping_sub(mul(m[13], m[10]));
    let c2 = mul(m[8], m[15]).wrapping_sub(mul(m[12], m[11]));
    let c1 = mul(m[8], m[14]).wrapping_sub(mul(m[12], m[10]));
    let c0 = mul(m[8], m[13]).wrapping_sub(mul(m[12], m[9]));
    mul(s0, c5).wrapping_sub(mul(s1, c4)).wrapping_add(mul(s2, c3)).wrapping_add(mul(s3, c2)).wrapping_sub(mul(s4, c1)).wrapping_add(mul(s5, c0))
}
