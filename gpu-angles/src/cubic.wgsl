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
const NZ: u32 = __NZ__u;                 // number of null models (rough sets); 0 = primes only
const KS = array<u32, __NZMAX__>(__KS__); // number of odd primes <= z_j
const KTD: u32 = __KTD__u;               // odd primes used for trial division: max(KS last, 45)
const SETS: u32 = 1u + NZ;
const RS: u32 = (RINGS + 1u) * SETS;

// P (u32 words): 0,1 X   4 c0 (i32)   5 b_lo (i32)   6 nb   7 p   8 q   9 r  (f = x^3 + p x^2 + q x + r)   10 pass (0 count, 1 bin)   11,12 seed
@group(0) @binding(0) var<storage, read> P: array<u32>;
// F (f64): 0..2 theta   3..5 bmax   6..9 inverse of the unit-log matrix (row major)   10 X   11 M   12 cbrt(X)
@group(0) @binding(1) var<storage, read> F: array<f64>;
@group(0) @binding(2) var<storage, read_write> hist: array<atomic<u32>>;   // (RINGS + 1) * M * M
@group(0) @binding(4) var<storage, read> PR: array<u32>;                   // odd primes 3, 5, 7, ...
@group(0) @binding(5) var<storage, read> THR: array<u32>;                  // per (ring, model): acceptance threshold, low and high word
@group(0) @binding(6) var<storage, read_write> counts: array<atomic<u32>>; // RS counters, read back and zeroed after every pass-0 dispatch
var<workgroup> wc: array<atomic<u32>, RS>;
@group(0) @binding(3) var<storage, read_write> stats: array<atomic<u32>>;  // 4: points that passed the f32 cell prefilter but failed the exact f64 cell test (rare)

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

// Miller-Rabin on n odd with no prime factor <= PR[KTD-1] and n > that bound squared
fn mr_prime(n: u64) -> bool {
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

fn to_u64(a: i64) -> u64 {
    let lo = u32(a & 0xFFFFFFFFli);
    let hi = u32((a >> 32u) & 0xFFFFFFFFli);
    return u64(lo) | (u64(hi) << 32u);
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

fn abs32(a: i64) -> u32 {
    if (a < 0li) { return u32(-a); }
    return u32(a);
}

// the same mixing as `hash` in cubictorus.rs
fn hash_abcj(a: i64, b: i64, c: i64, j: u32, seed: u64) -> u64 {
    var z = (to_u64(a) * 0x9E3779B97F4A7C15lu) ^ ((to_u64(b) + 0xD1B54A32D192ED03lu) * 0xC2B2AE3D27D4EB4Flu) ^ (to_u64(c) * 0x165667B19E3779F9lu) ^ (seed + u64(j) * 0x632BE5ABlu);
    z = (z ^ (z >> 30u)) * 0xBF58476D1CE4E5B9lu;
    z = (z ^ (z >> 27u)) * 0x94D049BB133111EBlu;
    return z ^ (z >> 31u);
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

fn process(wg: vec3<u32>, lid: u32) {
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
    let pass_ = P[10];
    let seed = u64(P[11]) | (u64(P[12]) << 32u);
    let bi64 = i64(b);
    let ci64 = i64(c);
    let inv00 = F[6]; let inv01 = F[7]; let inv10 = F[8]; let inv11 = F[9];
    let mf = F[11];
    let margin = 0.002f;
    let plast = PR[KTD - 1u];
    let bsq = u64(plast + 1u) * u64(plast + 1u);
    var cnt: array<u32, RS>;
    for (var i = 0u; i < RS; i = i + 1u) { cnt[i] = 0u; }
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
        // smallest odd prime factor among the first KTD odd primes
        let lo = u32(n & 0xFFFFFFFFlu);
        let hi = u32(n >> 32u);
        var kmin = KTD;
        for (var k = 0u; k < KTD; k = k + 1u) {
            let pk = PR[k];
            let m32 = (0xFFFFFFFFu % pk + 1u) % pk;
            if (((hi % pk) * m32 + (lo % pk)) % pk == 0u) { kmin = k; break; }
        }
        var is_p = false;
        if (kmin < KTD) { is_p = (n == u64(PR[kmin])); }
        else if (n < bsq) { is_p = true; }
        else { is_p = mr_prime(n); }
        var rough = false;
        var primitive = false;
        if (NZ > 0u && kmin >= KS[0]) {
            primitive = gcd32(gcd32(abs32(a), abs32(bi64)), abs32(ci64)) == 1u;
            rough = primitive;
        }
        if (!(is_p || rough)) { continue; }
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
        let cell = iu * M + iv;
        if (pass_ == 0u) {
            if (is_p) { cnt[ring * SETS] = cnt[ring * SETS] + 1u; }
            if (rough) {
                for (var j = 0u; j < NZ; j = j + 1u) {
                    if (kmin >= KS[j]) { cnt[ring * SETS + 1u + j] = cnt[ring * SETS + 1u + j] + 1u; }
                }
            }
        } else {
            if (is_p) { atomicAdd(&hist[(ring * SETS) * M * M + cell], 1u); }
            if (rough) {
                for (var j = 0u; j < NZ; j = j + 1u) {
                    if (kmin >= KS[j]) {
                        let tj = (ring * NZ + j) * 2u;
                        let th = u64(THR[tj]) | (u64(THR[tj + 1u]) << 32u);
                        if (hash_abcj(a, bi64, ci64, j, seed) <= th) { atomicAdd(&hist[(ring * SETS + 1u + j) * M * M + cell], 1u); }
                    }
                }
            }
        }
    }
    if (pass_ == 0u) {
        for (var i = 0u; i < RS; i = i + 1u) {
            if (cnt[i] > 0u) { atomicAdd(&wc[i], cnt[i]); }
        }
    }
}

@compute @workgroup_size(256)
fn main(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) lid: u32) {
    for (var i = lid; i < RS; i = i + 256u) { atomicStore(&wc[i], 0u); }
    workgroupBarrier();
    process(wg, lid);
    workgroupBarrier();
    if (P[10] == 0u) {
        for (var i = lid; i < RS; i = i + 256u) {
            let v = atomicLoad(&wc[i]);
            if (v > 0u) { atomicAdd(&counts[i], v); }
        }
    }
}
