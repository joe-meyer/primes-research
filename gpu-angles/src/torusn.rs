//! Degree-generic field set-up for the unit-log torus tools (`tgpu`): a totally real number field of degree n
//! (2 <= n <= 5) with class number 1 and narrow class number 1, an integral basis 1, w_1, ..., w_{n-1}, and the
//! doubled log vectors of n - 1 independent totally positive units.
//!
//! Inputs: `--params file.json` (keys `W` [n*n embedding matrix, row = embedding, column = basis element, first
//! column 1] or `th` [roots, the basis is then the powers 1, th, th^2, ...], `l1`..`l{n-1}` [doubled unit logs, one
//! entry per embedding], and optionally `label`, `disc`, `q`, `general`, `conductor`, `split_residues`, `ram_roots`),
//! or a built-in: `--field 7` and `--field 9` (cyclic cubic, conductor 7 / 9), `--field 16` (Q(zeta_16)^+, quartic).
//! The torus coordinates are u_k = sum_i inv[k][i] (ln e_i - ln N / n), i < n - 1, on the cell [-1/2, 1/2)^(n-1).

pub fn arg(args: &[String], k: &str, d: &str) -> String {
    args.iter().position(|a| a == k).and_then(|i| args.get(i + 1)).cloned().unwrap_or(d.to_string())
}

pub struct SetupN {
    pub n: usize,
    pub label: String,
    pub prefix: String, // output file prefix: CT (cubic), QT (quartic), T<n>_ otherwise
    pub disc: u64,
    pub conductor: u64, // 0 if unknown
    pub split_res: Vec<u64>,
    pub ram_roots: u64,
    pub have_check: bool,
    pub w: Vec<Vec<f64>>,  // w[i][k]
    pub lv: Vec<Vec<f64>>, // lv[k][i], k < n - 1
    pub inv: Vec<f64>,     // (n-1)x(n-1), row-major: u_k = sum_i inv[k*(n-1)+i] la_i
    pub regulator: f64,
    pub bmax: Vec<f64>,
    pub range: Vec<(i64, i64)>, // coefficient range of basis element k (index 0 unused)
    pub mm: Vec<Vec<i32>>,      // integer matrices (n*n, row-major) of multiplication by basis elements 1..n-1 (index k-1)
}

fn jarr(js: &str, key: &str) -> Option<Vec<f64>> {
    let k = format!("\"{key}\": [");
    let i = js.find(&k)? + k.len();
    let rest = &js[i..];
    Some(rest[..rest.find(']')?].split(',').map(|t| t.trim().parse::<f64>().unwrap()).collect())
}

fn jnum(js: &str, key: &str) -> Option<f64> {
    let k = format!("\"{key}\": ");
    let i = js.find(&k)? + k.len();
    let rest = &js[i..];
    let end = rest.find(|c: char| c == ',' || c == '}')?;
    rest[..end].trim().trim_matches('"').parse::<f64>().ok()
}

/// Gauss-Jordan inverse of an m x m row-major matrix, with the closed forms for m = 2, 3 (as the earlier per-degree tools).
pub fn invert(a: &[f64], m: usize) -> Vec<f64> {
    if m == 1 {
        return vec![1.0 / a[0]];
    }
    if m == 2 {
        let det = a[0] * a[3] - a[1] * a[2];
        return vec![a[3] / det, -a[1] / det, -a[2] / det, a[0] / det];
    }
    if m == 3 {
        let g = |i: usize, j: usize| a[i * 3 + j];
        let d = g(0, 0) * (g(1, 1) * g(2, 2) - g(1, 2) * g(2, 1)) - g(0, 1) * (g(1, 0) * g(2, 2) - g(1, 2) * g(2, 0)) + g(0, 2) * (g(1, 0) * g(2, 1) - g(1, 1) * g(2, 0));
        let mut o = vec![0.0; 9];
        for i in 0..3 {
            for j in 0..3 {
                let (r1, r2) = ((j + 1) % 3, (j + 2) % 3);
                let (c1, c2) = ((i + 1) % 3, (i + 2) % 3);
                o[i * 3 + j] = (g(r1, c1) * g(r2, c2) - g(r1, c2) * g(r2, c1)) / d;
            }
        }
        return o;
    }
    let mut t = vec![vec![0.0f64; 2 * m]; m];
    for i in 0..m {
        for j in 0..m {
            t[i][j] = a[i * m + j];
        }
        t[i][m + i] = 1.0;
    }
    for col in 0..m {
        let mut piv = col;
        for r in col + 1..m {
            if t[r][col].abs() > t[piv][col].abs() {
                piv = r;
            }
        }
        t.swap(col, piv);
        let d = t[col][col];
        for j in 0..2 * m {
            t[col][j] /= d;
        }
        for r in 0..m {
            if r != col {
                let f = t[r][col];
                for j in 0..2 * m {
                    let v = t[col][j];
                    t[r][j] -= f * v;
                }
            }
        }
    }
    let mut out = vec![0.0; m * m];
    for i in 0..m {
        for j in 0..m {
            out[i * m + j] = t[i][m + j];
        }
    }
    out
}

fn det_f(a: &[f64], m: usize) -> f64 {
    // Gaussian elimination (regulator only)
    let mut t = a.to_vec();
    let mut det = 1.0;
    for col in 0..m {
        let mut piv = col;
        for r in col + 1..m {
            if t[r * m + col].abs() > t[piv * m + col].abs() {
                piv = r;
            }
        }
        if piv != col {
            for j in 0..m {
                t.swap(col * m + j, piv * m + j);
            }
            det = -det;
        }
        let d = t[col * m + col];
        det *= d;
        for r in col + 1..m {
            let f = t[r * m + col] / d;
            for j in col..m {
                t[r * m + j] -= f * t[col * m + j];
            }
        }
    }
    det
}

impl SetupN {
    pub fn load(args: &[String], x: u64) -> SetupN {
        let tau = std::f64::consts::TAU;
        let pi = std::f64::consts::PI;
        let params_path = arg(args, "--params", "");
        let (n, label, disc, conductor, split_res, ram_roots, have_check, w, lv);
        if !params_path.is_empty() {
            let js = std::fs::read_to_string(&params_path).expect("params file");
            let th = jarr(&js, "th");
            let ww = jarr(&js, "W");
            n = match (&ww, &th) {
                (Some(v), _) => (v.len() as f64).sqrt().round() as usize,
                (None, Some(t)) => t.len(),
                _ => panic!("params need W or th"),
            };
            let mut wm = vec![vec![0.0f64; n]; n];
            for i in 0..n {
                for k in 0..n {
                    wm[i][k] = match &ww { Some(v) => v[n * i + k], None => th.as_ref().unwrap()[i].powi(k as i32) };
                }
            }
            w = wm;
            lv = (1..n).map(|k| jarr(&js, &format!("l{k}")).unwrap_or_else(|| panic!("missing l{k}"))).collect::<Vec<_>>();
            let general = js.contains("\"general\": true");
            let q = jnum(&js, "q").unwrap_or(0.0) as u64;
            label = if let Some(i) = js.find("\"label\": \"") {
                let j = i + 10;
                js[j..j + js[j..].find('"').unwrap()].to_string()
            } else if general {
                format!("{}", jnum(&js, "disc").unwrap() as u64)
            } else {
                format!("{q}")
            };
            disc = jnum(&js, "disc").map(|v| v as u64).unwrap_or(q * q);
            conductor = jnum(&js, "conductor").map(|v| v as u64).unwrap_or(0);
            split_res = jarr(&js, "split_residues").map(|v| v.iter().map(|t| *t as u64).collect()).unwrap_or_default();
            ram_roots = jnum(&js, "ram_roots").map(|v| v as u64).unwrap_or(0);
            have_check = jarr(&js, "split_residues").is_some() && conductor > 0;
        } else {
            let f: i64 = arg(args, "--field", "16").parse().unwrap();
            let pw = |th: &[f64]| -> Vec<Vec<f64>> { th.iter().map(|t| (0..th.len()).map(|k| t.powi(k as i32)).collect()).collect() };
            match f {
                7 | 9 => {
                    let th: Vec<f64> = if f == 7 {
                        vec![2.0 * (tau / 7.0).cos(), 2.0 * (2.0 * tau / 7.0).cos(), 2.0 * (3.0 * tau / 7.0).cos()]
                    } else {
                        vec![2.0 * (tau / 9.0).cos(), 2.0 * (2.0 * tau / 9.0).cos(), 2.0 * (4.0 * tau / 9.0).cos()]
                    };
                    let units: [[i64; 3]; 2] = if f == 7 { [[0, 1, 0], [1, 1, 0]] } else { [[0, 1, 0], [-2, 0, 1]] };
                    n = 3;
                    lv = units.iter().map(|u| th.iter().map(|t| {
                        let e = u[0] as f64 + u[1] as f64 * t + u[2] as f64 * t * t;
                        2.0 * e.abs().ln()
                    }).collect()).collect();
                    w = pw(&th);
                    label = f.to_string();
                    disc = (f * f) as u64;
                    conductor = f as u64;
                    split_res = if f == 7 { vec![1, 6] } else { vec![1, 8] };
                    ram_roots = 1;
                    have_check = true;
                }
                16 => {
                    let js = [1.0f64, 3.0, 5.0, 7.0];
                    let th: Vec<f64> = js.iter().map(|j| 2.0 * (tau * j / 16.0).cos()).collect();
                    n = 4;
                    w = pw(&th);
                    lv = [3.0f64, 5.0, 7.0].iter().map(|&a| js.iter().map(|&j| 2.0 * ((pi * a * j / 16.0).sin() / (pi * j / 16.0).sin()).abs().ln()).collect()).collect();
                    label = "16".to_string();
                    disc = 2048;
                    conductor = 16;
                    split_res = vec![1, 15];
                    ram_roots = 0;
                    have_check = true;
                }
                _ => panic!("--field must be 7, 9 or 16 (or give --params)"),
            }
        }
        assert!((2..=5).contains(&n), "degree {n} unsupported (2..5)");
        let d = n - 1;
        // matrix mat[i][k] = lv[k][i] over the first d embeddings
        let mut mat = vec![0.0; d * d];
        for i in 0..d {
            for k in 0..d {
                mat[i * d + k] = lv[k][i];
            }
        }
        let regulator = det_f(&mat, d).abs() / (1u64 << d) as f64;
        let inv = invert(&mat, d);
        let xr = if n == 3 { (x as f64).cbrt() } else { (x as f64).powf(1.0 / n as f64) };
        let mut bmax = vec![0.0f64; n];
        for sgn in 0..(1u32 << d) {
            for i in 0..n {
                let mut li = 0.0;
                for k in 0..d {
                    li += (if (sgn >> k) & 1 == 0 { -0.5 } else { 0.5 }) * lv[k][i];
                }
                bmax[i] = bmax[i].max(xr * li.exp());
            }
        }
        let wflat: Vec<f64> = w.iter().flatten().copied().collect();
        let vinv = invert(&wflat, n);
        let mut range = vec![(0i64, 0i64); n];
        for k in 1..n {
            let (mut lo, mut hi) = (0.0, 0.0);
            for i in 0..n {
                let t = vinv[k * n + i] * bmax[i];
                if t < 0.0 { lo += t } else { hi += t }
            }
            range[k] = ((lo.floor() - 1.0) as i64, (hi.ceil() + 1.0) as i64);
        }
        // integer multiplication matrices M_j = V^-1 diag(w[.][j]) V
        let mut mm = vec![vec![0i32; n * n]; n - 1];
        for j in 1..n {
            for r in 0..n {
                for c in 0..n {
                    let mut v = 0.0;
                    for i in 0..n {
                        v += vinv[r * n + i] * w[i][j] * w[i][c];
                    }
                    let rv = v.round();
                    assert!((v - rv).abs() < 1e-6, "multiplication matrix entry {v} is not an integer (basis is not an order?)");
                    mm[j - 1][r * n + c] = rv as i32;
                }
            }
        }
        let prefix = match n { 3 => "CT".to_string(), 4 => "QT".to_string(), _ => format!("T{n}_") };
        SetupN { n, label, prefix, disc, conductor, split_res, ram_roots, have_check, w, lv, inv, regulator, bmax, range, mm }
    }

    /// Exact norm of sum x_k w_k (x[0] = a) as a wrapping i64 (the kernel's arithmetic): determinant of the integer
    /// multiplication matrix by Laplace expansion over column subsets (division-free).
    pub fn norm_wrapped(&self, x: &[i64]) -> i64 {
        let n = self.n;
        let mut a = vec![0i64; n * n];
        for k in 0..n * n {
            let mut s = 0i64;
            for j in 1..n {
                s = s.wrapping_add(x[j].wrapping_mul(self.mm[j - 1][k] as i64));
            }
            a[k] = s;
        }
        for r in 0..n {
            a[r * n + r] = a[r * n + r].wrapping_add(x[0]);
        }
        let nm = 1usize << n;
        let mut dp = vec![0i64; nm];
        dp[0] = 1;
        for mask in 1..nm {
            let row = n - mask.count_ones() as usize;
            let (mut s, mut rank) = (0i64, 0);
            for j in 0..n {
                if (mask >> j) & 1 == 1 {
                    let t = a[row * n + j].wrapping_mul(dp[mask ^ (1 << j)]);
                    s = if rank % 2 == 0 { s.wrapping_add(t) } else { s.wrapping_sub(t) };
                    rank += 1;
                }
            }
            dp[mask] = s;
        }
        dp[nm - 1]
    }

    /// Reference norm by permutation expansion in i128.
    pub fn norm_i128(&self, x: &[i64]) -> i128 {
        let n = self.n;
        let mut a = vec![0i128; n * n];
        for k in 0..n * n {
            for j in 1..n {
                a[k] += x[j] as i128 * self.mm[j - 1][k] as i128;
            }
        }
        for r in 0..n {
            a[r * n + r] += x[0] as i128;
        }
        fn rec(a: &[i128], n: usize, row: usize, used: u32) -> i128 {
            if row == n {
                return 1;
            }
            let mut s = 0i128;
            let mut rank = 0;
            for j in 0..n {
                if (used >> j) & 1 == 1 {
                    continue;
                }
                // sign: number of used columns to the right of j (cofactor sign by column position among the free ones)
                let t = a[row * n + j] * rec(a, n, row + 1, used | (1 << j));
                s += if rank % 2 == 0 { t } else { -t };
                rank += 1;
            }
            s
        }
        rec(&a, n, 0, 0)
    }
}

/// Straight-line WGSL for the exact norm of degree n: the division-free Laplace expansion over column subsets, unrolled.
pub fn gen_norm(n: usize) -> String {
    let nn = n * n;
    let mut s = String::new();
    for r in 0..n {
        for c in 0..n {
            let mut terms: Vec<String> = (1..n).map(|j| format!("x[{j}] * i64(bitcast<i32>(P[{}u]))", 16 + (j - 1) * nn + r * n + c)).collect();
            if r == c {
                terms.insert(0, "x[0]".to_string());
            }
            s += &format!("    let a{r}{c} = {};\n", terms.join(" + "));
        }
    }
    for mask in 1usize..(1 << n) {
        let row = n - mask.count_ones() as usize;
        let mut expr = String::new();
        let mut rank = 0;
        for j in 0..n {
            if (mask >> j) & 1 == 1 {
                let sub = mask ^ (1 << j);
                let t = if sub == 0 { format!("a{row}{j}") } else { format!("a{row}{j} * d{sub}") };
                if rank == 0 { expr = t } else if rank % 2 == 0 { expr += &format!(" + {t}") } else { expr += &format!(" - {t}") }
                rank += 1;
            }
        }
        s += &format!("    let d{mask} = {expr};\n");
    }
    s += &format!("    return d{};", (1usize << n) - 1);
    s
}

/// Expand the kernel template: `//@for v lo hi` ... `//@end` blocks are unrolled textually (`$v` -> the literal; bounds are
/// integers or N, D, DD), and `//@NORM` is replaced by `gen_norm`. Loops are unrolled because the driver's shader compiler
/// keeps small constant-indexed private arrays in registers but spills dynamically indexed ones.
pub fn expand_kernel(src: &str, n: usize) -> String {
    fn bound(t: &str, n: usize) -> i64 {
        match t { "N" => n as i64, "D" => n as i64 - 1, "DD" => ((n - 1) * (n - 1)) as i64, _ => t.parse().unwrap() }
    }
    fn go(lines: &[&str], n: usize, env: &mut Vec<(String, i64)>, out: &mut String) {
        let mut i = 0;
        while i < lines.len() {
            let t = lines[i].trim();
            if let Some(rest) = t.strip_prefix("//@for ") {
                let p: Vec<&str> = rest.split_whitespace().collect();
                let (v, lo, hi) = (p[0], bound(p[1], n), bound(p[2], n));
                let mut depth = 1;
                let mut j = i + 1;
                while j < lines.len() {
                    let tj = lines[j].trim();
                    if tj.starts_with("//@for ") { depth += 1 } else if tj == "//@end" { depth -= 1; if depth == 0 { break; } }
                    j += 1;
                }
                for val in lo..hi {
                    env.push((v.to_string(), val));
                    go(&lines[i + 1..j], n, env, out);
                    env.pop();
                }
                i = j + 1;
                continue;
            }
            if t == "//@NORM" {
                *out += &gen_norm(n);
                out.push('\n');
            } else {
                let mut l = lines[i].to_string();
                for (v, val) in env.iter().rev() {
                    l = l.replace(&format!("${v}"), &val.to_string());
                }
                *out += &l;
                out.push('\n');
            }
            i += 1;
        }
    }
    let lines: Vec<&str> = src.lines().collect();
    let mut out = String::new();
    go(&lines, n, &mut Vec::new(), &mut out);
    out
}
