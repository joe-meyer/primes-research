//! De-risking probe: open the GPU with SHADER_INT64 and SHADER_F64, wrap it in megamath's `Gpu`,
//! and check a WGSL kernel that computes angles in f64 (hand-written atan, no f64 builtins assumed)
//! from u64 lattice coordinates against the CPU.

use std::time::Instant;

use wgpu::util::DeviceExt;

const SHADER: &str = r#"
enable wgpu_f64;  // placeholder line, replaced below if the dialect needs no enable

struct Params { n: u32, _pad0: u32, _pad1: u32, _pad2: u32 }
@group(0) @binding(0) var<uniform> params: Params;
@group(0) @binding(1) var<storage, read> coords: array<vec2<u32>>;   // (a, b) as u32 each
@group(0) @binding(2) var<storage, read_write> out_angle: array<f64>;
@group(0) @binding(3) var<storage, read_write> out_norm: array<vec2<u32>>;  // u64 norm as (lo, hi)

const PI_4: f64 = 0.78539816339744830962lf;
const PI_2: f64 = 1.57079632679489661923lf;
const TAN_PI_8: f64 = 0.41421356237309504880lf;

// atan(t) for t in [0, 1], f64, no builtins: reduce to |u| <= tan(pi/8), then a Taylor/odd series.
fn atan01(t: f64) -> f64 {
    var base = 0.0lf;
    var u = t;
    if (t > TAN_PI_8) {
        // atan(t) = pi/4 + atan((t - 1)/(t + 1)), |(t-1)/(t+1)| <= tan(pi/8)
        base = PI_4;
        u = (t - 1.0lf) / (t + 1.0lf);
    }
    // second halving: atan(u) = 2 atan(u / (1 + sqrt(1 + u^2))) would need sqrt; instead use a long
    // odd series. |u| <= 0.4142, u^2 <= 0.1716: 0.1716^k / (2k+1) < 1e-17 by k = 22.
    let u2 = u * u;
    var term = u;
    var s = u;
    for (var k = 1u; k <= 24u; k = k + 1u) {
        term = -term * u2;
        s = s + term / f64(2u * k + 1u);
    }
    return base + s;
}

// atan2(y, x) for x > 0, y > 0
fn atan2_pos(y: f64, x: f64) -> f64 {
    if (y <= x) {
        return atan01(y / x);
    }
    return PI_2 - atan01(x / y);
}

@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    let i = gid.x;
    if (i >= params.n) { return; }
    let a = u64(coords[i].x);
    let b = u64(coords[i].y);
    let n = a * a + b * b;
    out_norm[i] = vec2<u32>(u32(n & 0xfffffffflu), u32(n >> 32u));
    out_angle[i] = atan2_pos(f64(b), f64(a));
}
"#;

fn main() {
    let instance = wgpu::Instance::new(wgpu::InstanceDescriptor {
        backends: wgpu::Backends::PRIMARY,
        ..wgpu::InstanceDescriptor::new_without_display_handle()
    });
    let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
        power_preference: wgpu::PowerPreference::HighPerformance,
        ..Default::default()
    }))
    .expect("no adapter");
    let info = adapter.get_info();
    let af = adapter.features();
    println!("adapter: {} ({:?}, driver {} {})", info.name, info.backend, info.driver, info.driver_info);
    for (name, f) in [
        ("SHADER_INT64", wgpu::Features::SHADER_INT64),
        ("SHADER_F64", wgpu::Features::SHADER_F64),
        ("SUBGROUP", wgpu::Features::SUBGROUP),
        ("SHADER_INT64_ATOMIC_ALL_OPS", wgpu::Features::SHADER_INT64_ATOMIC_ALL_OPS),
    ] {
        println!("  {name:30} {}", af.contains(f));
    }
    let need = wgpu::Features::SHADER_INT64 | wgpu::Features::SHADER_F64;
    assert!(af.contains(need), "adapter lacks SHADER_INT64 and/or SHADER_F64");
    let limits = adapter.limits();
    println!("  max_storage_buffer_binding_size {}  max_buffer_size {}", limits.max_storage_buffer_binding_size, limits.max_buffer_size);
    let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor {
        label: Some("gpu-angles probe"),
        required_features: need,
        required_limits: limits.clone(),
        ..Default::default()
    }))
    .expect("request_device");
    let gpu = megamath::executor::gpu::Gpu::from_parts(info.clone(), false, device, queue);
    println!("megamath Gpu wrapped: {}", gpu.describe());

    // test data: random-ish (a, b) up to 2^21 (norms up to ~2^43, i.e. beyond 1e12)
    let n = 1_000_000usize;
    let mut coords = Vec::with_capacity(n * 2);
    let mut s: u64 = 0x9E3779B97F4A7C15;
    for _ in 0..n {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        let a = 1 + (s & 0x1F_FFFF) as u32;
        let b = 1 + ((s >> 21) & 0x1F_FFFF) as u32;
        coords.push(a);
        coords.push(b);
    }
    let shader_src = SHADER.to_string();
    let dev = &gpu.device;
    let module = dev.create_shader_module(wgpu::ShaderModuleDescriptor {
        label: Some("probe"),
        source: wgpu::ShaderSource::Wgsl(shader_src.into()),
    });
    let ci = pollster::block_on(module.get_compilation_info());
    for m in &ci.messages {
        println!("shader {:?}: {} at {:?}", m.message_type, m.message, m.location);
    }
    let params = [n as u32, 0, 0, 0];
    let pbuf = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor {
        label: None,
        contents: bytemuck::cast_slice(&params),
        usage: wgpu::BufferUsages::UNIFORM,
    });
    let cbuf = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor {
        label: None,
        contents: bytemuck::cast_slice(&coords),
        usage: wgpu::BufferUsages::STORAGE,
    });
    let bytes = (n * 8) as u64;
    let mk = |usage| dev.create_buffer(&wgpu::BufferDescriptor { label: None, size: bytes, usage, mapped_at_creation: false });
    let abuf = mk(wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC);
    let nbuf = mk(wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC);
    let astage = mk(wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST);
    let nstage = mk(wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST);
    let pipeline = dev.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
        label: None,
        layout: None,
        module: &module,
        entry_point: Some("main"),
        compilation_options: Default::default(),
        cache: None,
    });
    let bg = dev.create_bind_group(&wgpu::BindGroupDescriptor {
        label: None,
        layout: &pipeline.get_bind_group_layout(0),
        entries: &[
            wgpu::BindGroupEntry { binding: 0, resource: pbuf.as_entire_binding() },
            wgpu::BindGroupEntry { binding: 1, resource: cbuf.as_entire_binding() },
            wgpu::BindGroupEntry { binding: 2, resource: abuf.as_entire_binding() },
            wgpu::BindGroupEntry { binding: 3, resource: nbuf.as_entire_binding() },
        ],
    });
    let t0 = Instant::now();
    let mut enc = dev.create_command_encoder(&Default::default());
    {
        let mut pass = enc.begin_compute_pass(&Default::default());
        pass.set_pipeline(&pipeline);
        pass.set_bind_group(0, &bg, &[]);
        pass.dispatch_workgroups((n as u32).div_ceil(64), 1, 1);
    }
    enc.copy_buffer_to_buffer(&abuf, 0, &astage, 0, bytes);
    enc.copy_buffer_to_buffer(&nbuf, 0, &nstage, 0, bytes);
    gpu.queue.submit([enc.finish()]);
    let ang = gpu.read_back(&astage, bytes).expect("read angles");
    let nor = gpu.read_back(&nstage, bytes).expect("read norms");
    println!("kernel + readback: {:.1} ms", t0.elapsed().as_secs_f64() * 1e3);
    gpu.check_health().expect("device health");

    let mut max_err = 0f64;
    let mut norm_bad = 0usize;
    for i in 0..n {
        let (a, b) = (coords[2 * i] as u64, coords[2 * i + 1] as u64);
        let th_gpu = f64::from_bits((ang[2 * i] as u64) | ((ang[2 * i + 1] as u64) << 32));
        let th_cpu = (b as f64).atan2(a as f64);
        max_err = max_err.max((th_gpu - th_cpu).abs());
        let n_gpu = (nor[2 * i] as u64) | ((nor[2 * i + 1] as u64) << 32);
        if n_gpu != a * a + b * b {
            norm_bad += 1;
        }
    }
    println!("u64 norms wrong: {norm_bad} of {n}");
    println!("max |theta_gpu - theta_cpu| = {max_err:.3e} rad (need << 1e-10 at X = 1e12)");
    assert_eq!(norm_bad, 0);
    assert!(max_err < 1e-13, "f64 atan not accurate enough");
    println!("PROBE OK");
}
