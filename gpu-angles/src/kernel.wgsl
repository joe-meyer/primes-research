enable wgpu_f64;

// Constants injected by the driver (text replacement): RINGS1 = rings + 1 (last slot = inner
// remainder), SETS = 1 + number of sieve models, BINS = histogram bins per (ring, set), WG = 256.
const RINGS1: u32 = __RINGS1__u;
const SETS: u32 = __SETS__u;
const NZ: u32 = __NZ__u;
const BINS: u32 = __BINS__u;
const WG: u32 = 256u;

// P (u32 words):
//  0,1 lo (u64)   2,3 hi (u64)   4,5 X (u64)
//  6 B (as i32)   7 C   8 |D|   9 w   10 sector (1/0)   11 rows   12 pass (0 count, 1 bin)
//  13 seed        14 grid_x     15 band index
//  16 .. 16+NZ    acceptance thresholds (u32, accept if hash < thr; 0xffffffff = always)
@group(0) @binding(0) var<storage, read> P: array<u32>;
// F (f64): 0 sqrt|D|
@group(0) @binding(1) var<storage, read> F: array<f64>;
@group(0) @binding(2) var<storage, read> prime_bits: array<u32>;
@group(0) @binding(3) var<storage, read> rough_bits: array<u32>;   // NZ consecutive bitmaps
@group(0) @binding(4) var<storage, read_write> counters: array<atomic<u32>>; // RINGS1 * SETS
@group(0) @binding(5) var<storage, read_write> hist: array<atomic<u32>>;     // RINGS1 * SETS * BINS

var<workgroup> wc: array<atomic<u32>, __RS__u>;

const PI: f64 = 3.14159265358979323846lf;
const PI_4: f64 = 0.78539816339744830962lf;
const PI_2: f64 = 1.57079632679489661923lf;
const TAN_PI_8: f64 = 0.41421356237309504880lf;

fn u64_at(i: u32) -> u64 { return u64(P[i]) | (u64(P[i + 1u]) << 32u); }

fn atan01(t: f64) -> f64 {
    var base = 0.0lf;
    var u = t;
    if (t > TAN_PI_8) {
        base = PI_4;
        u = (t - 1.0lf) / (t + 1.0lf);
    }
    let u2 = u * u;
    var term = u;
    var s = u;
    for (var k = 1u; k <= 24u; k = k + 1u) {
        term = -term * u2;
        s = s + term / f64(2u * k + 1u);
    }
    return base + s;
}

// atan2 for y > 0, any x
fn atan2_upper(y: f64, x: f64) -> f64 {
    let ax = abs(x);
    var t: f64;
    if (y <= ax) { t = atan01(y / ax); } else { t = PI_2 - atan01(ax / y); }
    if (x < 0.0lf) { return PI - t; }
    return t;
}

fn mix3(a: u32, b: u32, c: u32) -> u32 {
    var h = (a * 0x9E3779B1u) ^ ((b + 0x7F4A7C15u) * 0x85EBCA77u) ^ (c * 0xC2B2AE3Du);
    h = h ^ (h >> 16u);
    h = h * 0x7FEB352Du;
    h = h ^ (h >> 15u);
    h = h * 0x846CA68Bu;
    h = h ^ (h >> 16u);
    return h;
}

fn gcd32(x0: u32, y0: u32) -> u32 {
    var x = x0;
    var y = y0;
    while (y != 0u) {
        let t = x % y;
        x = y;
        y = t;
    }
    return x;
}

fn bit(words_base: u32, idx: u32, is_prime: bool) -> bool {
    if (is_prime) {
        return ((prime_bits[idx >> 5u] >> (idx & 31u)) & 1u) == 1u;
    }
    return ((rough_bits[words_base + (idx >> 5u)] >> (idx & 31u)) & 1u) == 1u;
}

// integer floor(sqrt(v)) for v < 2^62
fn isqrt(v: u64) -> u64 {
    if (v == 0lu) { return 0lu; }
    var r = u64(sqrt(f64(v)));
    while (r * r > v) { r = r - 1lu; }
    while ((r + 1lu) * (r + 1lu) <= v) { r = r + 1lu; }
    return r;
}

@compute @workgroup_size(256)
fn main(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) lid: u32) {
    let row = P[15] + wg.y * P[14] + wg.x;   // P[15] = first row of this slice
    let pass_ = P[12];
    for (var i = lid; i < RINGS1 * SETS; i = i + WG) { atomicStore(&wc[i], 0u); }
    workgroupBarrier();
    let rows = P[11];
    if (row < rows) {
        let lo = u64_at(0u);
        let hi = u64_at(2u);
        let X = u64_at(4u);
        let B = i64(bitcast<i32>(P[6]));
        let C = i64(P[7]);
        let absD = u64(P[8]);
        let w = P[9];
        let sector = P[10] == 1u;
        let seed = P[13];
        let words_per_map = (u32((hi - lo) / 2lu) + 31u) / 32u;
        let b = i64(row + 1u);
        let q = absD * u64(b * b);           // |D| b^2
        // s = 2a + B b with s^2 + |D| b^2 = 4 n, n in [lo, hi)
        let top = 4lu * hi - 4lu;            // 4 (hi - 1)
        if (q <= top) {
            let smax = isqrt(top - q);
            var smin = 0lu;
            if (4lu * lo > q) { smin = isqrt(4lu * lo - q - 1lu) + 1lu; } // smallest s with s^2 >= 4lo - q
            var count = 0lu;                 // values on the positive side (smin <= s <= smax)
            if (smax >= smin) { count = smax - smin + 1lu; }
            var sides = 2lu;
            if (sector) { sides = 1lu; }
            let total = u32(count * sides);
            for (var t = lid; t < total; t = t + WG) {
                var s: i64;
                if (t < u32(count)) { s = i64(smin) + i64(t); } else { s = -(i64(smin) + i64(t - u32(count))); }
                if (s == 0li && t >= u32(count)) { continue; }   // s = 0 counted once
                let tmp = s - B * b;
                if ((tmp & 1li) != 0li) { continue; }           // parity: a must be an integer
                let a = tmp / 2li;
                if (sector && a < 1li) { continue; }
                let n64 = a * a + B * a * b + C * b * b;
                if (n64 < i64(lo) || n64 >= i64(hi)) { continue; }
                let n = u64(n64);
                if ((n & 1lu) == 0lu || n <= 1lu) { continue; }
                if (absD % n == 0lu) { continue; }              // ramified prime (or 1)
                let idx = u32((n - lo - 1lu) / 2lu);
                // ring: (X/2^(j+1), X/2^j], j < RINGS1 - 1; last slot = everything smaller
                var ring = 0u;
                var thr = X / 2lu;
                while (ring < RINGS1 - 1u && n <= thr) { ring = ring + 1u; thr = thr / 2lu; }
                let is_p = bit(0u, idx, true);
                var visible_known = false;
                var visible = true;
                var phi_bin = 0u;
                var have_bin = false;
                if (is_p) {
                    if (pass_ == 0u) {
                        atomicAdd(&wc[ring * SETS], 1u);
                    } else {
                        let theta = atan2_upper(f64(b) * F[0], f64(s));
                        let phi = f64(w) * theta;
                        var bi = u32(phi / (2.0lf * PI) * f64(BINS));
                        if (bi >= BINS) { bi = BINS - 1u; }
                        phi_bin = bi;
                        have_bin = true;
                        atomicAdd(&hist[(ring * SETS) * BINS + bi], 1u);
                    }
                }
                for (var j = 0u; j < NZ; j = j + 1u) {
                    if (!bit(j * words_per_map, idx, false)) { continue; }
                    if (!visible_known) {
                        visible = gcd32(u32(abs(a)), u32(b)) == 1u;
                        visible_known = true;
                    }
                    if (!visible) { continue; }
                    if (pass_ == 0u) {
                        atomicAdd(&wc[ring * SETS + 1u + j], 1u);
                    } else {
                        let h = mix3(u32(a + 16777216li), u32(b), seed + j * 0x632BE5ABu);
                        if (h < P[16u + j] || P[16u + j] == 0xffffffffu) {
                            if (!have_bin) {
                                let theta = atan2_upper(f64(b) * F[0], f64(s));
                                let phi = f64(w) * theta;
                                var bi = u32(phi / (2.0lf * PI) * f64(BINS));
                                if (bi >= BINS) { bi = BINS - 1u; }
                                phi_bin = bi;
                                have_bin = true;
                            }
                            atomicAdd(&hist[(ring * SETS + 1u + j) * BINS + phi_bin], 1u);
                        }
                    }
                }
            }
        }
    }
    workgroupBarrier();
    if (pass_ == 0u) {
        for (var i = lid; i < RINGS1 * SETS; i = i + WG) {
            let v = atomicLoad(&wc[i]);
            if (v != 0u) { atomicAdd(&counters[i], v); }
        }
    }
}
