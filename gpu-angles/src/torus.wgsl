enable wgpu_f64;

// Prime-norm points of a totally real number field of degree N (2..5) on the unit-log (N-1)-torus. One thread = one row
// (x_1 = b, x_2 from workgroup.y, x_3 from workgroup.z, x_4 fixed per dispatch) of the lattice alpha = a + sum x_k w_k;
// the thread walks the a-range in which alpha is totally positive and N(alpha) <= X, keeps the points in the fundamental
// cell, tests the exact norm for primality and bins the prime-norm points (set 0) and the thinned z-rough points (sets 1..NZ).
//
// Constants injected by the driver: N (degree), RINGS, M (cells per axis), CELLS (= M^(N-1)), BASES7 (1 = 7 Miller-Rabin
// bases, valid below 3.4e14; 0 = 5 bases, valid below 2.15e12), NZ (null models, 0 = primes only), KS, KTD.
const N: u32 = __N__u;
const D: u32 = N - 1u;
const NN: u32 = N * N;
const DD: u32 = D * D;
const NM: u32 = 1u << N;
const RINGS: u32 = __RINGS__u;
const M: u32 = __M__u;
const CELLS: u32 = __CELLS__u;
const BASES7: u32 = __BASES7__u;
const NZ: u32 = __NZ__u;
const KS = array<u32, __NZMAX__>(__KS__); // number of odd primes <= z_j
const KTD: u32 = __KTD__u;               // odd primes used for trial division: max(KS last, 45)
const SETS: u32 = 1u + NZ;
const RS: u32 = (RINGS + 1u) * SETS;
// F offsets (f64): W (N x N, row = embedding) at 0; bmax at 32; inverse of the unit-log matrix ((N-1)^2, row-major) at 40; X 60; M 61; X^(1/N) 62
const FB: u32 = 32u;
const FI: u32 = 40u;
const FX: u32 = 60u;
const FM: u32 = 61u;
const FR: u32 = 62u;

// P (u32 words): 0,1 X   4 x_2 base (i32)   5 x_1 base (i32)   6 number of x_1 values   7 x_3 base   8 x_4   10 pass (0 count, 1 bin)   11,12 seed
//                16.. : integer N x N matrices of multiplication by w_1 .. w_{N-1} (row major, consecutive)
@group(0) @binding(0) var<storage, read> P: array<u32>;
@group(0) @binding(1) var<storage, read> F: array<f64>;
@group(0) @binding(2) var<storage, read_write> hist: array<atomic<u32>>;   // (RINGS + 1) * SETS * CELLS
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
// the same mixing as `hash` in the CPU tools; coordinates beyond the degree count as 0
fn hash_x(x: array<i64, N>, j: u32, seed: u64) -> u64 {
    var xs = array<u64, 5>(0lu, 0lu, 0lu, 0lu, 0lu);
    for (var k = 0u; k < N; k = k + 1u) { xs[k] = to_u64(x[k]); }
    var z = (xs[0] * 0x9E3779B97F4A7C15lu) ^ ((xs[1] + 0xD1B54A32D192ED03lu) * 0xC2B2AE3D27D4EB4Flu) ^ (xs[2] * 0x165667B19E3779F9lu) ^ (xs[3] * 0x27D4EB2F165667C5lu) ^ (xs[4] * 0xFF51AFD7ED558CCDlu) ^ (seed + u64(j) * 0x632BE5ABlu);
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

// exact norm: determinant of a I + sum x_k M_k in wrapping i64 by division-free Laplace expansion over column subsets,
// fully unrolled by the driver (//@NORM replaced by straight-line code for degree N)
fn norm_exact(x: array<i64, N>) -> i64 {
//@NORM
}

fn coord(k: u32, bi: u32, wg: vec3<u32>) -> i32 {
    if (k == 1u) { return bitcast<i32>(P[5]) + i32(bi); }
    if (k == 2u) { return bitcast<i32>(P[4]) + i32(wg.y); }
    if (k == 3u) { return bitcast<i32>(P[7]) + i32(wg.z); }
    return bitcast<i32>(P[8]);
}

fn process(wg: vec3<u32>, lid: u32) {
    let bi = wg.x * 256u + lid;
    if (bi >= P[6]) { return; }
    var xi: array<i64, N>;
    var xf: array<f64, N>;
//@for k 1 N
    xi[$k] = i64(coord($k, bi, wg));
    xf[$k] = f64(coord($k, bi, wg));
//@end
    // offsets and the a-range
    var off: array<f64, N>;
    var a_lo = -1.0e300lf;
    var a_hi = 1.0e300lf;
//@for i 0 N
    {
        var s = 0.0lf;
//@for k 1 N
        s = s + xf[$k] * F[$i * N + $k];
//@end
        off[$i] = s;
        a_lo = max(a_lo, -s);
        a_hi = min(a_hi, F[FB + $i] - s);
    }
//@end
    if (a_hi <= a_lo) { return; }
    let xlim = F[FX];
    // N(a_lo + t) = prod (t + d_i) is increasing in t >= 0; find the t with N = X
    var dd: array<f64, N>;
//@for i 0 N
    dd[$i] = a_lo + off[$i];
//@end
    var t_hi = min(F[FR] + 1.0lf, a_hi - a_lo + 1.0lf);
    var pr = 1.0lf;
//@for i 0 N
    pr = pr * (t_hi + dd[$i]);
//@end
    if (pr > xlim) {
        var t_lo = 0.0lf;
        for (var it = 0u; it < 52u; it = it + 1u) {
            let mid = 0.5lf * (t_lo + t_hi);
            var pm = 1.0lf;
//@for i 0 N
            pm = pm * (mid + dd[$i]);
//@end
            if (pm > xlim) { t_hi = mid; } else { t_lo = mid; }
        }
    }
    let a_start = i64(floor(a_lo));
    let a_end = i64(ceil(a_lo + t_hi)) + 1li;
    let x = u64(P[0]) | (u64(P[1]) << 32u);
    let xint = i64(x);
    let pass_ = P[10];
    let seed = u64(P[11]) | (u64(P[12]) << 32u);
    let mf = F[FM];
    let nfl = f64(N);
    let margin = 0.002f;
    let plast = PR[KTD - 1u];
    let bsq = u64(plast + 1u) * u64(plast + 1u);
    var finv: array<f32, DD>;
//@for k 0 DD
    finv[$k] = f32(F[FI + $k]);
//@end
    var cnt: array<u32, RS>;
    for (var i = 0u; i < RS; i = i + 1u) { cnt[i] = 0u; }
    for (var a = a_start; a <= a_end; a = a + 1li) {
        let af = f64(a);
        var e: array<f64, N>;
        var npos = true;
        var nf = 1.0lf;
//@for i 0 N
        {
            var s = af * F[$i * N];
//@for k 1 N
            s = s + xf[$k] * F[$i * N + $k];
//@end
            e[$i] = s;
            if (!(s > 0.0lf)) { npos = false; }
            nf = nf * s;
        }
//@end
        if (!npos) { continue; }
        if (nf > xlim * 1.000001lf + 5.0lf || nf < 1.0lf) { continue; }
        // cheap f32 prefilter for the fundamental cell
        var g: array<f32, N>;
        var gm = 0.0f;
//@for i 0 N
        g[$i] = log(f32(e[$i]));
        gm = gm + g[$i];
//@end
        gm = gm / f32(N);
        var inside = true;
//@for k 0 D
        {
            var u = 0.0f;
//@for i 0 D
            u = u + finv[$k * D + $i] * (g[$i] - gm);
//@end
            if (u < -0.5f - margin || u >= 0.5f + margin) { inside = false; }
        }
//@end
        if (!inside) { continue; }
        xi[0] = a;
        let ne = norm_exact(xi);
        if (ne < 3li || ne > xint || (ne & 1li) == 0li) { continue; }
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
        if (NZ > 0u && kmin >= KS[0]) {
            var gg = 0u;
//@for k 0 N
            gg = gcd32(gg, abs32(xi[$k]));
//@end
            rough = gg == 1u;
        }
        if (!(is_p || rough)) { continue; }
        // exact cell test and bin (f64, as the CPU)
        let lm = ln64(nf) / nfl;
        var l: array<f64, N>;
//@for i 0 D
        l[$i] = ln64(e[$i]) - lm;
//@end
        var cell = 0u;
        var ok = true;
//@for k 0 D
        {
            var u = 0.0lf;
//@for i 0 D
            u = u + F[FI + $k * D + $i] * l[$i];
//@end
            if (!(u >= -0.5lf && u < 0.5lf)) { ok = false; }
            cell = cell * M + min(u32((u + 0.5lf) * mf), M - 1u);
        }
//@end
        if (!ok) { atomicAdd(&stats[4], 1u); continue; }
        var ring = 0u;
        var thr = x / 2lu;
        while (ring < RINGS && n <= thr) { ring = ring + 1u; thr = thr / 2lu; }
        if (pass_ == 0u) {
            if (is_p) { cnt[ring * SETS] = cnt[ring * SETS] + 1u; }
            if (rough) {
                for (var j = 0u; j < NZ; j = j + 1u) {
                    if (kmin >= KS[j]) { cnt[ring * SETS + 1u + j] = cnt[ring * SETS + 1u + j] + 1u; }
                }
            }
        } else {
            if (is_p) { atomicAdd(&hist[(ring * SETS) * CELLS + cell], 1u); }
            if (rough) {
                for (var j = 0u; j < NZ; j = j + 1u) {
                    if (kmin >= KS[j]) {
                        let tj = (ring * NZ + j) * 2u;
                        let th = u64(THR[tj]) | (u64(THR[tj + 1u]) << 32u);
                        if (hash_x(xi, j, seed) <= th) { atomicAdd(&hist[(ring * SETS + 1u + j) * CELLS + cell], 1u); }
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
