//! Driver: prime-ideal angle histograms for one field, streamed over bands of norms.
//!
//! Usage: angles --disc -4 --x 1e9 [--bins-log2 24] [--rings 6] [--z 100,1000] [--band-log2 30]
//!               [--seed 1] [--out ../out/gpu]
//! Writes <out>/hist_D<|D|>_<X>.bin (u32 little-endian, layout [ring][set][bin], ring slots 0..R-1 are
//! the dyadic rings (X/2^(j+1), X/2^j] and slot R the inner remainder; set 0 = primes, 1.. = Granville
//! models in --z order) and a .json with counts, per-ring floors and timings.

use std::fmt::Write as _;
use std::time::Instant;

use gpu_angles::{Field, KERNEL, primes_up_to, sieve_band};
use wgpu::util::DeviceExt;

struct Args {
    disc: i64,
    x: u64,
    bins_log2: u32,
    rings: u32,
    z: Vec<u32>,
    band_log2: u32,
    seed: u32,
    out: String,
    cpu_check: bool,
    threads: usize,
    slice_work: u64,
}

fn parse() -> Args {
    let mut a = Args { disc: -4, x: 1_000_000_000, bins_log2: 24, rings: 6, z: vec![100, 1000], band_log2: 30, seed: 1, out: "../out/gpu".into(), cpu_check: false, threads: 0, slice_work: 100_000_000 };
    let v: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < v.len() {
        let val = v.get(i + 1).cloned().unwrap_or_default();
        if v[i] == "--cpu-check" {
            a.cpu_check = true;
            i += 1;
            continue;
        }
        match v[i].as_str() {
            "--disc" => a.disc = val.parse().expect("--disc"),
            "--x" => a.x = val.parse::<f64>().expect("--x") as u64,
            "--bins-log2" => a.bins_log2 = val.parse().expect("--bins-log2"),
            "--rings" => a.rings = val.parse().expect("--rings"),
            "--z" => a.z = val.split(',').map(|s| s.parse().expect("--z")).collect(),
            "--band-log2" => a.band_log2 = val.parse().expect("--band-log2"),
            "--seed" => a.seed = val.parse().expect("--seed"),
            "--out" => a.out = val,
            "--threads" => a.threads = val.parse().expect("--threads"),
            "--slice-work" => a.slice_work = val.parse::<f64>().expect("--slice-work") as u64,
            other => panic!("unknown argument {other}"),
        }
        i += 2;
    }
    a
}

fn main() {
    let args = parse();
    let field = Field::from_disc(args.disc).expect("field");
    let x = args.x;
    let nz = args.z.len() as u32;
    let sets = 1 + nz;
    let rings1 = args.rings + 1;
    let bins: u64 = 1 << args.bins_log2;
    let hist_words = rings1 as u64 * sets as u64 * bins;
    let l_odds: u64 = 1 << args.band_log2;
    let threads = if args.threads > 0 { args.threads } else { std::thread::available_parallelism().map(|n| n.get()).unwrap_or(8) };
    let t_start = Instant::now();

    // GPU
    let instance = wgpu::Instance::new(wgpu::InstanceDescriptor {
        backends: wgpu::Backends::PRIMARY,
        ..wgpu::InstanceDescriptor::new_without_display_handle()
    });
    let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
        power_preference: wgpu::PowerPreference::HighPerformance,
        ..Default::default()
    }))
    .expect("adapter");
    let info = adapter.get_info();
    let need = wgpu::Features::SHADER_INT64 | wgpu::Features::SHADER_F64;
    assert!(adapter.features().contains(need), "adapter lacks SHADER_INT64/SHADER_F64");
    let limits = adapter.limits();
    assert!(hist_words * 4 <= limits.max_buffer_size, "histogram too large for one buffer");
    let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor {
        label: Some("gpu-angles"),
        required_features: need,
        required_limits: limits.clone(),
        ..Default::default()
    }))
    .expect("device");
    let gpu = megamath::executor::gpu::Gpu::from_parts(info.clone(), false, device, queue);
    let dev = &gpu.device;
    println!("{} | D={} w={} X={:.3e} bins=2^{} rings={} z={:?} band=2^{} odds, {} CPU threads",
        gpu.describe(), field.d, field.w, x as f64, args.bins_log2, args.rings, args.z, args.band_log2, threads);

    let src = KERNEL
        .replace("__RINGS1__", &rings1.to_string())
        .replace("__SETS__", &sets.to_string())
        .replace("__NZ__", &nz.to_string())
        .replace("__BINS__", &bins.to_string())
        .replace("__RS__", &(rings1 * sets).to_string());
    let module = dev.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("angles"), source: wgpu::ShaderSource::Wgsl(src.into()) });
    let ci = pollster::block_on(module.get_compilation_info());
    for m in &ci.messages {
        println!("shader {:?}: {} at {:?}", m.message_type, m.message, m.location);
    }
    let pipeline = dev.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
        label: Some("angles"),
        layout: None,
        module: &module,
        entry_point: Some("main"),
        compilation_options: Default::default(),
        cache: None,
    });

    let words_max = l_odds.div_ceil(32);
    let storage = |size: u64, extra: wgpu::BufferUsages| {
        dev.create_buffer(&wgpu::BufferDescriptor { label: None, size, usage: wgpu::BufferUsages::STORAGE | extra, mapped_at_creation: false })
    };
    let pbuf = storage(64 * 4, wgpu::BufferUsages::COPY_DST);
    let sqrt_d = (field.abs_d() as f64).sqrt();
    let fbuf = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor {
        label: None,
        contents: bytemuck::cast_slice(&[sqrt_d, 0.0, 0.0, 0.0]),
        usage: wgpu::BufferUsages::STORAGE,
    });
    let prime_buf = storage(words_max * 4, wgpu::BufferUsages::COPY_DST);
    let rough_buf = storage((words_max * nz.max(1) as u64) * 4, wgpu::BufferUsages::COPY_DST);
    let ncount = (rings1 * sets) as u64;
    let count_buf = storage(ncount * 4, wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::COPY_SRC);
    let count_stage = dev.create_buffer(&wgpu::BufferDescriptor { label: None, size: ncount * 4, usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
    let hist_buf = storage(hist_words * 4, wgpu::BufferUsages::COPY_SRC);
    let bg = dev.create_bind_group(&wgpu::BindGroupDescriptor {
        label: None,
        layout: &pipeline.get_bind_group_layout(0),
        entries: &[
            wgpu::BindGroupEntry { binding: 0, resource: pbuf.as_entire_binding() },
            wgpu::BindGroupEntry { binding: 1, resource: fbuf.as_entire_binding() },
            wgpu::BindGroupEntry { binding: 2, resource: prime_buf.as_entire_binding() },
            wgpu::BindGroupEntry { binding: 3, resource: rough_buf.as_entire_binding() },
            wgpu::BindGroupEntry { binding: 4, resource: count_buf.as_entire_binding() },
            wgpu::BindGroupEntry { binding: 5, resource: hist_buf.as_entire_binding() },
        ],
    });

    let base = primes_up_to(((x as f64).sqrt() as u64) + 2);
    let small: Vec<Vec<u32>> = args.z.iter().map(|&z| primes_up_to(z as u64)).collect();

    // per ring, per set: counts; per ring, per model: floor sums
    let mut counts = vec![0u64; ncount as usize];
    let mut s1 = vec![0f64; (rings1 * nz) as usize];
    let mut s2 = vec![0f64; (rings1 * nz) as usize];
    let (mut t_sieve, mut t_gpu) = (0f64, 0f64);
    let nbands = (x + 1).div_ceil(2 * l_odds);
    for band_k in 0..nbands {
        let band = band_k as u32;
        let lo = band_k * 2 * l_odds; // even
        let hi = (lo + 2 * l_odds).min(x + 1);
        let lo_band = (hi - lo) / 2;
        let words = lo_band.div_ceil(32);
        let ts = Instant::now();
        let pbits = sieve_band(lo, lo_band, &base, true, threads);
        let mut rbits: Vec<u32> = Vec::with_capacity((words * nz as u64) as usize);
        for sp in &small {
            rbits.extend(sieve_band(lo, lo_band, sp, false, threads));
        }
        t_sieve += ts.elapsed().as_secs_f64();
        let tg = Instant::now();
        gpu.queue.write_buffer(&prime_buf, 0, bytemuck::cast_slice(&pbits));
        if nz > 0 {
            gpu.queue.write_buffer(&rough_buf, 0, bytemuck::cast_slice(&rbits));
        }
        let rows = field.rows(hi) as u32;
        let slices = field.slices(lo, hi, args.slice_work);
        let (mut gx, mut gy);
        let mut params = [0u32; 64];
        params[0] = lo as u32;
        params[1] = (lo >> 32) as u32;
        params[2] = hi as u32;
        params[3] = (hi >> 32) as u32;
        params[4] = x as u32;
        params[5] = (x >> 32) as u32;
        params[6] = field.b as i32 as u32;
        params[7] = field.c as u32;
        params[8] = field.abs_d() as u32;
        params[9] = field.w;
        params[10] = field.sector as u32;
        params[11] = rows;
        params[12] = 0;
        params[13] = args.seed;
        // pass 0: counts, one short dispatch per slice of rows
        gpu.queue.write_buffer(&count_buf, 0, bytemuck::cast_slice(&vec![0u32; ncount as usize]));
        for &(r0, r1) in &slices {
            let n = r1 - r0;
            gx = n.clamp(1, 65535);
            gy = n.div_ceil(gx).max(1);
            params[11] = r1;
            params[14] = gx;
            params[15] = r0;
            gpu.queue.write_buffer(&pbuf, 0, bytemuck::cast_slice(&params));
            let mut enc = dev.create_command_encoder(&Default::default());
            {
                let mut p = enc.begin_compute_pass(&Default::default());
                p.set_pipeline(&pipeline);
                p.set_bind_group(0, &bg, &[]);
                p.dispatch_workgroups(gx, gy, 1);
            }
            gpu.queue.submit([enc.finish()]);
            gpu.wait().expect("wait (pass 0)");
        }
        let mut enc = dev.create_command_encoder(&Default::default());
        enc.copy_buffer_to_buffer(&count_buf, 0, &count_stage, 0, ncount * 4);
        gpu.queue.submit([enc.finish()]);
        let c = gpu.read_back(&count_stage, ncount * 4).expect("counters");
        // acceptance per model: band-wide primes / candidates
        let primes_band: u64 = (0..rings1).map(|r| c[(r * sets) as usize] as u64).sum();
        for j in 0..nz {
            let cand: u64 = (0..rings1).map(|r| c[(r * sets + 1 + j) as usize] as u64).sum();
            let p = if cand > 0 { (primes_band as f64 / cand as f64).min(1.0) } else { 0.0 };
            params[16 + j as usize] = if p >= 1.0 { u32::MAX } else { (p * 4294967296.0) as u32 };
            for r in 0..rings1 {
                let cr = c[(r * sets + 1 + j) as usize] as f64;
                s1[(r * nz + j) as usize] += cr * p;
                s2[(r * nz + j) as usize] += cr * p * p;
            }
        }
        for (k, v) in c.iter().enumerate() {
            counts[k] += *v as u64;
        }
        // pass 1: histograms
        params[12] = 1;
        for &(r0, r1) in &slices {
            let n = r1 - r0;
            gx = n.clamp(1, 65535);
            gy = n.div_ceil(gx).max(1);
            params[11] = r1;
            params[14] = gx;
            params[15] = r0;
            gpu.queue.write_buffer(&pbuf, 0, bytemuck::cast_slice(&params));
            let mut enc = dev.create_command_encoder(&Default::default());
            {
                let mut p = enc.begin_compute_pass(&Default::default());
                p.set_pipeline(&pipeline);
                p.set_bind_group(0, &bg, &[]);
                p.dispatch_workgroups(gx, gy, 1);
            }
            gpu.queue.submit([enc.finish()]);
            gpu.wait().expect("wait (pass 1)");
        }
        gpu.check_health().expect("device health");
        t_gpu += tg.elapsed().as_secs_f64();
        let done = band + 1;
        if done == 1 || done as u64 == nbands || done as u64 % (nbands / 20).max(1) == 0 {
            println!("band {done}/{nbands}  norms < {:.3e}  rows {rows}  primes so far {}  sieve {:.1}s gpu {:.1}s",
                hi as f64, (0..rings1).map(|r| counts[(r * sets) as usize]).sum::<u64>(), t_sieve, t_gpu);
        }
    }

    // read back histograms
    let tr = Instant::now();
    let stage = dev.create_buffer(&wgpu::BufferDescriptor { label: None, size: hist_words * 4, usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
    let mut enc = dev.create_command_encoder(&Default::default());
    enc.copy_buffer_to_buffer(&hist_buf, 0, &stage, 0, hist_words * 4);
    gpu.queue.submit([enc.finish()]);
    let hist = gpu.read_back(&stage, hist_words * 4).expect("hist");
    std::fs::create_dir_all(&args.out).expect("out dir");
    let stem = format!("{}/hist_D{}_{:.0e}", args.out, field.abs_d(), x as f64).replace("e+", "e");
    std::fs::write(format!("{stem}.bin"), bytemuck::cast_slice(&hist)).expect("write bin");
    // histogram sums must equal the pass-0 counts for the primes
    let mut j = String::new();
    write!(j, "{{\"D\": {}, \"w\": {}, \"X\": {}, \"bins\": {}, \"rings\": {}, \"z\": {:?}, \"band_odds\": {}, \"seed\": {}, ",
        field.d, field.w, x, bins, args.rings, args.z, l_odds, args.seed).unwrap();
    write!(j, "\"adapter\": \"{}\", \"counts\": {:?}, ", info.name, counts).unwrap();
    let hsum: Vec<u64> = (0..ncount as usize).map(|k| hist[k * bins as usize..(k + 1) * bins as usize].iter().map(|&v| v as u64).sum()).collect();
    write!(j, "\"hist_sums\": {:?}, ", hsum).unwrap();
    let floors: Vec<f64> = (0..(rings1 * nz) as usize).map(|k| if s1[k] > 0.0 { 1.0 - s2[k] / s1[k] } else { f64::NAN }).collect();
    write!(j, "\"floors_ring_major\": [{}], ", floors.iter().map(|f| if f.is_nan() { "null".into() } else { format!("{f:.6}") }).collect::<Vec<_>>().join(", ")).unwrap();
    write!(j, "\"seconds\": {{\"sieve\": {:.1}, \"gpu\": {:.1}, \"readback\": {:.1}, \"total\": {:.1}}}}}", t_sieve, t_gpu, tr.elapsed().as_secs_f64(), t_start.elapsed().as_secs_f64()).unwrap();
    std::fs::write(format!("{stem}.json"), j).expect("write json");
    if args.cpu_check {
        let tc = Instant::now();
        let refh = gpu_angles::cpu_prime_hist(&field, x, args.rings, bins, threads);
        let (mut bad_bins, mut abs_diff, mut cpu_total) = (0u64, 0u64, 0u64);
        for r in 0..rings1 as usize {
            let g = &hist[(r * sets as usize) * bins as usize..(r * sets as usize + 1) * bins as usize];
            let c = &refh[r * bins as usize..(r + 1) * bins as usize];
            for (gv, cv) in g.iter().zip(c) {
                cpu_total += cv;
                if *gv as u64 != *cv {
                    bad_bins += 1;
                    abs_diff += (*gv as i64 - *cv as i64).unsigned_abs();
                }
            }
        }
        println!("CPU check ({:.1}s): cpu total {cpu_total}, bins differing {bad_bins} of {}, total |diff| {abs_diff} -> {}",
            tc.elapsed().as_secs_f64(), rings1 as u64 * bins, if bad_bins == 0 { "EXACT MATCH" } else { "MISMATCH" });
    }
    let total_primes: u64 = (0..rings1).map(|r| counts[(r * sets) as usize]).sum();
    let hist_primes: u64 = (0..rings1 as usize).map(|r| hsum[r * sets as usize]).sum();
    println!("done: {total_primes} prime-ideal angles counted, {hist_primes} binned ({}); sieve {:.1}s gpu {:.1}s total {:.1}s -> {stem}.bin",
        if total_primes == hist_primes { "match" } else { "MISMATCH" }, t_sieve, t_gpu, t_start.elapsed().as_secs_f64());
}
