enable wgpu_f64;

// Prime-norm points of a totally real cubic field on the unit-log torus (I19). One thread = one (c, b) row of
// the lattice alpha = a + b theta + c theta^2; the thread walks the a-range in which alpha is totally positive
// and N(alpha) <= X, keeps the points in the fundamental cell, tests the exact norm for primality and bins the
// primes on the torus.
//
// Constants injected by the driver: RINGS (dyadic rings, the last slot is the inner remainder), M (cells per
// axis), BASES7 (1 = use 7 Miller-Rabin bases, valid below 3.4e14; 0 = 5 bases, valid below 2.15e12).
const RINGS: u32 = __RINGS__u;
const M: u32 = __M__u;
const BASES7: u32 = __BASES7__u;

// P (u32 words): 0,1 X   2 unused   3 unused   4 c0 (i32)   5 b_lo (i32)   6 nb   7 p   8 q   9 r  (f = x^3 + p x^2 + q x + r)
@group(0) @binding(0) var<storage, read> P: array<u32>;
// F (f64): 0..2 theta   3..5 bmax   6..9 inverse of the unit-log matrix (row major)   10 X   11 M   12 cbrt(X)
@group(0) @binding(1) var<storage, read> F: array<f64>;
@group(0) @binding(2) var<storage, read_write> hist: array<atomic<u32>>;   // (RINGS + 1) * M * M
@group(0) @binding(3) var<storage, read_write> stats: array<atomic<u32>>;  // 4: points that passed the f32 cell prefilter but failed the exact f64 cell test (rare)

const SP = array<u32, 45>(3u, 5u, 7u, 11u, 13u, 17u, 19u, 23u, 29u, 31u, 37u, 41u, 43u, 47u, 53u, 59u, 61u, 67u, 71u, 73u, 79u, 83u, 89u,
    97u, 101u, 103u, 107u, 109u, 113u, 127u, 131u, 137u, 139u, 149u, 151u, 157u, 163u, 167u, 173u, 179u, 181u, 191u, 193u, 197u, 199u);

fn mulmod(a: u64, b: u64, n: u64, nf: f64) -> u64 {
    let q = u64(f64(a) * f64(b) / nf);
    var r = i64(a * b - q * n);          // wrapping; the true remainder is in (-n, 2n)
    if (r < 0li) { r = r + i64(n); }
    if (r >= i64(n)) { r = r - i64(n); }
    return u64(r);
}

fn powmod(b: u64, e: u64, n: u64, nf: f64) -> u64 {
    var result = 1lu;
    var base = b % n;
    var k = e;
    while (k > 0lu) {
        if ((k & 1lu) == 1lu) { result = mulmod(result, base, n, nf); }
        base = mulmod(base, base, n, nf);
        k = k >> 1u;
    }
    return result;
}

fn strong_probable_prime(n: u64, d: u64, s: u32, base: u64, nf: f64) -> bool {
    var x = powmod(base, d, n, nf);
    if (x == 1lu || x == n - 1lu) { return true; }
    for (var i = 1u; i < s; i = i + 1u) {
        x = mulmod(x, x, n, nf);
        if (x == n - 1lu) { return true; }
        if (x == 1lu) { return false; }
    }
    return false;
}

// n odd, n >= 3
fn is_prime(n: u64) -> bool {
    let lo = u32(n & 0xFFFFFFFFlu);
    let hi = u32(n >> 32u);
    for (var k = 0u; k < 45u; k = k + 1u) {
        let p = SP[k];
        let m32 = (0xFFFFFFFFu % p + 1u) % p;
        let r = ((hi % p) * m32 + (lo % p)) % p;
        if (r == 0u) { return n == u64(p); }
    }
    if (n < 44521lu) { return true; }     // 211^2: no prime factor below 211
    let nf = f64(n);
    var d = n - 1lu;
    var s = 0u;
    while ((d & 1lu) == 0lu) { d = d >> 1u; s = s + 1u; }
    if (!strong_probable_prime(n, d, s, 2lu, nf)) { return false; }
    if (!strong_probable_prime(n, d, s, 3lu, nf)) { return false; }
    if (!strong_probable_prime(n, d, s, 5lu, nf)) { return false; }
    if (!strong_probable_prime(n, d, s, 7lu, nf)) { return false; }
    if (!strong_probable_prime(n, d, s, 11lu, nf)) { return false; }
    if (BASES7 == 1u) {
        if (!strong_probable_prime(n, d, s, 13lu, nf)) { return false; }
        if (!strong_probable_prime(n, d, s, 17lu, nf)) { return false; }
    }
    return true;
}

// natural log of x > 0 (x up to ~1e15), double precision: x = m 2^k, ln m = 2 atanh((m-1)/(m+1))
fn ln64(x: f64) -> f64 {
    var k = i32(floor(log2(f32(x))));
    var m = x / f64(1lu << u32(max(k, 0)));
    if (k < 0) { m = x * f64(1lu << u32(-k)); }
    if (m >= 2.0lf) { m = m * 0.5lf; k = k + 1; }
    if (m < 1.0lf) { m = m * 2.0lf; k = k - 1; }
    let t = (m - 1.0lf) / (m + 1.0lf);
    let t2 = t * t;
    var term = t;
    var sum = t;
    for (var j = 1u; j <= 17u; j = j + 1u) {
        term = term * t2;
        sum = sum + term / f64(2u * j + 1u);
    }
    return 2.0lf * sum + f64(k) * 0.69314718055994530942lf;
}

fn cubic_norm(a: i64, b: i64, c: i64, p: i64, q: i64, r: i64) -> i64 {
    let bp = b - p * c;
    let aq = a - q * c;
    let m01 = -r * c;
    let m02 = -r * bp;
    let m11 = aq;
    let m12 = -r * c - q * bp;
    let m21 = bp;
    let m22 = aq - p * bp;
    return a * (m11 * m22 - m12 * m21) - m01 * (b * m22 - m12 * c) + m02 * (b * m21 - m11 * c);
}

@compute @workgroup_size(256)
fn main(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) lid: u32) {
    let bi = wg.x * 256u + lid;
    if (bi >= P[6]) { return; }
    let c = bitcast<i32>(P[4]) + i32(wg.y);
    let b = bitcast<i32>(P[5]) + i32(bi);
    let cf = f64(c);
    let bf = f64(b);
    let th0 = F[0]; let th1 = F[1]; let th2 = F[2];
    let off0 = bf * th0 + cf * th0 * th0;
    let off1 = bf * th1 + cf * th1 * th1;
    let off2 = bf * th2 + cf * th2 * th2;
    let a_lo = max(-off0, max(-off1, -off2));
    let a_hi = min(F[3] - off0, min(F[4] - off1, F[5] - off2));
    if (a_hi <= a_lo) { return; }
    let xf = F[10];
    // N(a_lo + t) = (t + d0)(t + d1)(t + d2) is increasing in t >= 0; find the t with N = X
    let d0 = a_lo + off0; let d1 = a_lo + off1; let d2 = a_lo + off2;
    var t_hi = min(F[12] + 1.0lf, a_hi - a_lo + 1.0lf);
    if ((t_hi + d0) * (t_hi + d1) * (t_hi + d2) > xf) {
        var t_lo = 0.0lf;
        for (var it = 0u; it < 52u; it = it + 1u) {
            let mid = 0.5lf * (t_lo + t_hi);
            if ((mid + d0) * (mid + d1) * (mid + d2) > xf) { t_hi = mid; } else { t_lo = mid; }
        }
    }
    let a_start = i64(floor(a_lo));
    let a_end = i64(ceil(a_lo + t_hi)) + 1li;
    let x = u64(P[0]) | (u64(P[1]) << 32u);
    let xi = i64(x);
    let p = i64(bitcast<i32>(P[7]));
    let q = i64(bitcast<i32>(P[8]));
    let r = i64(bitcast<i32>(P[9]));
    let bi64 = i64(b);
    let ci64 = i64(c);
    let inv00 = F[6]; let inv01 = F[7]; let inv10 = F[8]; let inv11 = F[9];
    let mf = F[11];
    let margin = 0.002f;
    for (var a = a_start; a <= a_end; a = a + 1li) {
        let af = f64(a);
        let e0 = af + bf * th0 + cf * th0 * th0;
        let e1 = af + bf * th1 + cf * th1 * th1;
        let e2 = af + bf * th2 + cf * th2 * th2;
        if (!(e0 > 0.0lf && e1 > 0.0lf && e2 > 0.0lf)) { continue; }
        let nf = e0 * e1 * e2;
        if (nf > xf * 1.000001lf + 5.0lf || nf < 1.0lf) { continue; }
        // cheap f32 prefilter for the fundamental cell
        let g0 = log(f32(e0)); let g1 = log(f32(e1)); let g2 = log(f32(e2));
        let gm = (g0 + g1 + g2) / 3.0f;
        let u32_ = f32(inv00) * (g0 - gm) + f32(inv01) * (g1 - gm);
        let v32_ = f32(inv10) * (g0 - gm) + f32(inv11) * (g1 - gm);
        if (u32_ < -0.5f - margin || u32_ >= 0.5f + margin || v32_ < -0.5f - margin || v32_ >= 0.5f + margin) { continue; }
        let ne = cubic_norm(a, bi64, ci64, p, q, r);
        if (ne < 3li || ne > xi || (ne & 1li) == 0li) { continue; }
        let n = u64(ne);
        if (!is_prime(n)) { continue; }
        // exact cell test and bin
        let lm = ln64(nf) / 3.0lf;
        let l0 = ln64(e0) - lm;
        let l1 = ln64(e1) - lm;
        let u = inv00 * l0 + inv01 * l1;
        let v = inv10 * l0 + inv11 * l1;
        if (!(u >= -0.5lf && u < 0.5lf && v >= -0.5lf && v < 0.5lf)) { atomicAdd(&stats[4], 1u); continue; }
        var ring = 0u;
        var thr = x / 2lu;
        while (ring < RINGS && n <= thr) { ring = ring + 1u; thr = thr / 2lu; }
        let iu = min(u32((u + 0.5lf) * mf), M - 1u);
        let iv = min(u32((v + 0.5lf) * mf), M - 1u);
        atomicAdd(&hist[(ring * M + iu) * M + iv], 1u);
    }
}
