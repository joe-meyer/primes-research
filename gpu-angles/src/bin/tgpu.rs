//! Degree-generic GPU histograms of prime-ideal points on the unit-log torus of a totally real number field (I19d).
//!
//! One kernel (`torus.wgsl`, degree N = 2..5 injected as a constant) enumerates the lattice alpha = a + sum x_k w_k of an
//! integral basis, computes the exact norm as a wrapping-i64 determinant of the integer multiplication matrix
//! (division-free Laplace expansion), tests it with trial division + deterministic Miller-Rabin, and bins prime-norm
//! points (and, with --z, the thinned z-rough null models) on the (N-1)-torus. Replaces `ctgpu` (N = 3) and `qtgpu` (N = 4);
//! output layout and file names are those of the CPU tools (`hist_CT<label>_<X>` for cubic, `hist_QT...` for quartic).
//!
//! Usage: tgpu (--field 7|9|16 | --params out/params_q_17.json) --x 1e10 [--m-log2 7] [--rings 6] [--z 100,1000,2154 | --z ""]
//!             [--seed 1] [--out ../out/tgpu] [--check] [--norm-check N]

use std::time::Instant;

use gpu_angles::torusn::{arg, expand_kernel, SetupN};

const KERNEL: &str = include_str!("../torus.wgsl");

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let x: u64 = arg(&args, "--x", "1e9").parse::<f64>().unwrap() as u64;
    let s = SetupN::load(&args, x);
    let default_m = match s.n { 2 => 12, 3 => 11, 4 => 7, _ => 5 };
    let m_log2: u32 = arg(&args, "--m-log2", &default_m.to_string()).parse().unwrap();
    let rings: u32 = arg(&args, "--rings", "6").parse().unwrap();
    let out_dir = arg(&args, "--out", "../out/tgpu");
    eprintln!("field {} (degree {}): regulator {:.4}, X = {x:.3e}", s.label, s.n, s.regulator);
    eprintln!("bmax {:?}  coefficient ranges {:?}", s.bmax, &s.range[1..]);
    if args.iter().any(|a| a == "--norm-check") {
        norm_check(&s, x, arg(&args, "--norm-check", "10000000").parse::<f64>().unwrap() as u64);
        return;
    }
    assert!(x < 340_000_000_000_000, "Miller-Rabin bases and the f64 mulmod are valid below 3.4e14");
    run_gpu(&s, x, m_log2, rings, &out_dir, &args);
}

fn run_gpu(s: &SetupN, x: u64, m_log2: u32, rings: u32, out_dir: &str, args: &[String]) {
    use wgpu::util::DeviceExt;
    let t0 = Instant::now();
    let zs: Vec<u32> = arg(args, "--z", "100,1000,2154").split(',').filter(|v| !v.is_empty()).map(|v| v.parse().unwrap()).collect();
    let seed: u64 = arg(args, "--seed", "1").parse().unwrap();
    let nz = zs.len() as u32;
    let sets = 1 + nz as u64;
    let m: u64 = 1 << m_log2;
    let cells = m.pow(s.n as u32 - 1);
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
    let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor { label: Some("tgpu"), required_features: need, required_limits: limits.clone(), ..Default::default() })).expect("device");
    let gpu = megamath::executor::gpu::Gpu::from_parts(info.clone(), false, device, queue);
    let dev = &gpu.device;
    println!("{} | field {} (degree {}) X={:.3e} M=2^{} rings={} z={:?} seed={}", gpu.describe(), s.label, s.n, x as f64, m_log2, rings, zs, seed);

    let src = expand_kernel(&KERNEL
        .replace("__N__", &s.n.to_string())
        .replace("__CELLS__", &cells.to_string())
        .replace("__RINGS__", &rings.to_string())
        .replace("__M__", &m.to_string())
        .replace("__BASES7__", &((x >= 2_152_302_898_747) as u32).to_string())
        .replace("__NZMAX__", &nz.max(1).to_string())
        .replace("__NZ__", &nz.to_string())
        .replace("__KS__", &if ks.is_empty() { "0u".to_string() } else { ks.iter().map(|k| format!("{k}u")).collect::<Vec<_>>().join(", ") })
        .replace("__KTD__", &ktd.to_string()), s.n);
    let module = dev.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("tgpu"), source: wgpu::ShaderSource::Wgsl(src.into()) });
    for mm in &pollster::block_on(module.get_compilation_info()).messages {
        println!("shader {:?}: {} at {:?}", mm.message_type, mm.message, mm.location);
    }
    let pipeline = dev.create_compute_pipeline(&wgpu::ComputePipelineDescriptor { label: Some("tgpu"), layout: None, module: &module, entry_point: Some("main"), compilation_options: Default::default(), cache: None });
    let n = s.n;
    let mut fvals = [0f64; 64];
    for i in 0..n { for k in 0..n { fvals[i * n + k] = s.w[i][k]; } fvals[32 + i] = s.bmax[i]; }
    for (i, v) in s.inv.iter().enumerate() { fvals[40 + i] = *v; }
    fvals[60] = x as f64; fvals[61] = m as f64; fvals[62] = if n == 3 { (x as f64).cbrt() } else { (x as f64).powf(1.0 / n as f64) };
    let fbuf = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: None, contents: bytemuck::cast_slice(&fvals), usage: wgpu::BufferUsages::STORAGE });
    let pbuf = dev.create_buffer(&wgpu::BufferDescriptor { label: None, size: 128 * 4, usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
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
    let (b_lo, b_hi) = s.range[1];
    let (c_lo, c_hi) = if n >= 3 { s.range[2] } else { (0, 0) };
    let (d_lo, d_hi) = if n >= 4 { s.range[3] } else { (0, 0) };
    let (e_lo, e_hi) = if n >= 5 { s.range[4] } else { (0, 0) };
    let nb = (b_hi - b_lo + 1) as u32;
    let gx = nb.div_ceil(256);
    assert!(gx <= 65535, "x_1 range too large for one dispatch row");
    let mut params = [0u32; 128];
    params[0] = x as u32;
    params[1] = (x >> 32) as u32;
    params[5] = b_lo as i32 as u32;
    params[6] = nb;
    params[11] = seed as u32;
    params[12] = (seed >> 32) as u32;
    for j in 0..n - 1 { for k in 0..n * n { params[16 + j * n * n + k] = s.mm[j][k] as u32; } }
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
        let mut dsl: i64 = 1; // d values per dispatch (only once cs covers all c), adapted to keep each dispatch between 0.1 and 0.4 s
        let (mut c, mut d, mut e) = (c_lo, d_lo, e_lo);
        let tg = Instant::now();
        let mut last_report = Instant::now();
        let mut ndisp = 0u64;
        // measured cost per row (seconds) at each c from the previous slab: costs vary smoothly with d, so it predicts the next
        // window and keeps a window that crosses from empty to dense rows from running into the driver's timeout (TDR ~ 2 s)
        let mut row_cost = vec![0f64; ncs as usize];
        while e <= e_hi {
            params[8] = e as i32 as u32;
            let mut cn = cs.min(c_hi - c + 1).min(65535);
            let mut acc = 0.0;
            for i in 0..cn {
                acc += row_cost[(c - c_lo + i) as usize] * 1.5;
                if acc > 0.4 && i > 0 { cn = i; break; }
            }
            let mut dn = if c == c_lo && cn == ncs { dsl.min(d_hi - d + 1).min(65535) } else { 1 };
            while dn > 1 && acc * dn as f64 > 0.4 { dn /= 2; }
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
            for i in 0..cn { row_cost[(c - c_lo + i) as usize] = dt / (cn * dn) as f64; }
            c += cn;
            if c > c_hi { c = c_lo; d += dn; }
            if d > d_hi { d = d_lo; e += 1; }
            ndisp += 1;
            if dt < 0.1 { if cs < ncs { cs = (cs * 2).min(ncs); } else { dsl = (dsl * 2).min(4); } }
            else if dt > 0.4 { if dsl > 1 { dsl /= 2; } else { cs = (cs / 2).max(1); } }
            if last_report.elapsed().as_secs_f64() > 30.0 {
                println!("pass {pass}: e {} d {}/{} c {}/{}  cs {cs} dsl {dsl}  dispatches {ndisp}  {:.0}s", e - e_lo, d - d_lo, nds, c - c_lo, ncs, tg.elapsed().as_secs_f64());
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
    let stem = format!("{out_dir}/hist_{}{}_{:.0e}", s.prefix, s.label, x as f64).replace("e+", "e");
    std::fs::write(format!("{stem}.bin"), bytemuck::cast_slice(&hist)).unwrap();
    let json = format!(
        "{{\"field\": {}, \"kind\": \"torus degree {} (gpu)\", \"disc\": {}, \"regulator\": {}, \"X\": {x}, \"m\": {m}, \"rings\": {rings}, \"z\": {zs:?}, \"seed\": {seed}, \"counts\": {cnt:?}, \"hist_primes\": {total}, \"floors_ring_major\": [{}], \"adapter\": \"{}\", \"exact_cell_rejects\": {}, \"seconds\": {{\"pass0\": {:.1}, \"pass1\": {:.1}, \"total\": {:.1}}}}}",
        s.label, s.n, s.disc, s.regulator,
        floors.iter().map(|f| if f.is_nan() { "null".to_string() } else { format!("{f:.6}") }).collect::<Vec<_>>().join(", "),
        info.name, st[4], t_pass[0], t_pass[1], t0.elapsed().as_secs_f64()
    );
    std::fs::write(format!("{stem}.json"), json).unwrap();
    println!("done: {total} prime-norm points; per ring {prime_hist:?}; f64-cell rejects {}; gpu {t_gpu:.1}s (pass 0 {:.1}s, pass 1 {:.1}s) total {:.1}s -> {stem}.bin", st[4], t_pass[0], t_pass[1], t0.elapsed().as_secs_f64());
    if args.iter().any(|a| a == "--check") {
        check_split(s, x, total);
    }
}

/// Exact identity: #prime-norm points = n x #{odd primes p <= X with p mod conductor in the split residues} + ramified roots.
fn check_split(s: &SetupN, x: u64, total: u64) {
    if !s.have_check {
        println!("--check needs split_residues/conductor in the params (or a built-in field)");
        return;
    }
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
    let expect = s.n as u64 * split + s.ram_roots;
    println!("CHECK: prime-norm points {total} vs {} x split primes + ramified roots = {expect} -> {}", s.n, if total == expect { "EXACT MATCH" } else { "MISMATCH" });
}

/// Wrapping-i64 determinant (what the kernel computes) against the i128 exact norm, over enumerated points.
fn norm_check(s: &SetupN, x: u64, limit: u64) {
    let n = s.n;
    let (mut checked, mut bad) = (0u64, 0u64);
    let rg = |k: usize| if n > k { s.range[k] } else { (0, 0) };
    let (c_lo, c_hi) = rg(2); let (d_lo, d_hi) = rg(3); let (e_lo, e_hi) = rg(4);
    let (b_lo, b_hi) = s.range[1];
    let stride = 1 + (d_hi - d_lo).max(e_hi - e_lo) / 40;
    'outer: for e in (e_lo..=e_hi).step_by(stride as usize) {
      for d in (d_lo..=d_hi).step_by(stride as usize) {
        for c in c_lo..=c_hi {
            for b in b_lo..=b_hi {
                let xs = [0i64, b, c, d, e];
                let (mut a_lo, mut a_hi) = (f64::NEG_INFINITY, f64::INFINITY);
                for i in 0..n {
                    let off: f64 = (1..n).map(|k| s.w[i][k] * xs[k] as f64).sum();
                    a_lo = a_lo.max(-off);
                    a_hi = a_hi.min(s.bmax[i] - off);
                }
                if a_hi <= a_lo { continue; }
                for a in (a_lo.floor() as i64)..=(a_hi.ceil() as i64).min(a_lo.floor() as i64 + 50) {
                    let mut xv = xs;
                    xv[0] = a;
                    let mut nf = 1.0;
                    let mut pos = true;
                    for i in 0..n {
                        let ei: f64 = (0..n).map(|k| s.w[i][k] * xv[k] as f64).sum();
                        pos &= ei > 0.0;
                        nf *= ei;
                    }
                    if !pos || nf > x as f64 * 1.000001 + 5.0 { continue; }
                    let exact = s.norm_i128(&xv[..n]);
                    let wrapped = s.norm_wrapped(&xv[..n]);
                    checked += 1;
                    if wrapped as i128 != exact { bad += 1; }
                    if checked >= limit { break 'outer; }
                }
            }
        }
      }
    }
    println!("norm check: {checked} points, wrapped i64 vs i128 exact norm: {bad} mismatches -> {}", if bad == 0 { "OK" } else { "FAIL" });
}
