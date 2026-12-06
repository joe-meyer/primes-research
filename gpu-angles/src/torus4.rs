//! Field set-up and box geometry for the real cyclic quartic fields on the 3-torus (shared by `qtgpu`).
//! Mirrors the set-up in `quartictorus.rs`; adds the integer multiplication matrices used for the exact norm.

use crate::torus::arg;

pub struct Setup4 {
    pub label: String,
    pub disc: u64,
    pub conductor: u64,
    pub split_res: Vec<u64>,
    pub ram_roots: u64,
    pub w: [[f64; 4]; 4],   // w[i][k] = k-th basis element at embedding i (w[i][0] = 1)
    pub lv: [[f64; 4]; 3],  // doubled log vectors of the unit lattice
    pub inv: [[f64; 3]; 3], // inverse of [lv[k][i]] (first three embeddings)
    pub regulator: f64,
    pub bmax: [f64; 4],
    pub d_range: (i64, i64),
    pub c_range: (i64, i64),
    pub b_range: (i64, i64),
    pub mm: [[i32; 16]; 3], // integer matrices of multiplication by basis elements 1, 2, 3 (column action on coefficient vectors)
}

fn jarr(js: &str, key: &str) -> Vec<f64> {
    let k = format!("\"{key}\": [");
    let i = js.find(&k).unwrap_or_else(|| panic!("missing {key}")) + k.len();
    let rest = &js[i..];
    rest[..rest.find(']').unwrap()].split(',').map(|t| t.trim().parse::<f64>().unwrap()).collect()
}

fn jnum(js: &str, key: &str) -> f64 {
    let k = format!("\"{key}\": ");
    let i = js.find(&k).unwrap_or_else(|| panic!("missing {key}")) + k.len();
    let rest = &js[i..];
    let end = rest.find(|c: char| c == ',' || c == '}').unwrap();
    rest[..end].trim().trim_matches('"').parse::<f64>().unwrap()
}

fn inv4(m: [[f64; 4]; 4]) -> [[f64; 4]; 4] {
    let mut a = [[0.0f64; 8]; 4];
    for i in 0..4 {
        for j in 0..4 {
            a[i][j] = m[i][j];
        }
        a[i][4 + i] = 1.0;
    }
    for col in 0..4 {
        let mut piv = col;
        for r in col + 1..4 {
            if a[r][col].abs() > a[piv][col].abs() {
                piv = r;
            }
        }
        a.swap(col, piv);
        let d = a[col][col];
        for j in 0..8 {
            a[col][j] /= d;
        }
        for r in 0..4 {
            if r != col {
                let f = a[r][col];
                for j in 0..8 {
                    a[r][j] -= f * a[col][j];
                }
            }
        }
    }
    let mut out = [[0.0; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            out[i][j] = a[i][4 + j];
        }
    }
    out
}

fn inv3(m: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let d = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    let mut o = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let (r1, r2) = ((j + 1) % 3, (j + 2) % 3);
            let (c1, c2) = ((i + 1) % 3, (i + 2) % 3);
            o[i][j] = (m[r1][c1] * m[r2][c2] - m[r1][c2] * m[r2][c1]) / d;
        }
    }
    o
}

impl Setup4 {
    pub fn load(args: &[String], x: u64) -> Setup4 {
        let pi = std::f64::consts::PI;
        let js = [1.0f64, 3.0, 5.0, 7.0];
        let params_path = arg(args, "--params", "");
        let pjs = if params_path.is_empty() { String::new() } else { std::fs::read_to_string(&params_path).expect("params file") };
        let general = !pjs.is_empty();
        let (label, disc, conductor, split_res, ram_roots): (String, u64, u64, Vec<u64>, u64) = if general {
            let lab = { let k = "\"label\": \""; let i = pjs.find(k).unwrap() + k.len(); pjs[i..i + pjs[i..].find('"').unwrap()].to_string() };
            (lab, jnum(&pjs, "disc") as u64, jnum(&pjs, "conductor") as u64, jarr(&pjs, "split_residues").iter().map(|v| *v as u64).collect(), jnum(&pjs, "ram_roots") as u64)
        } else {
            ("16".to_string(), 2048, 16, vec![1, 15], 0)
        };
        let th: [f64; 4] = if general && pjs.contains("\"th\": [") {
            let v = jarr(&pjs, "th");
            [v[0], v[1], v[2], v[3]]
        } else if general {
            [0.0; 4]
        } else {
            [2.0 * (2.0 * pi * js[0] / 16.0).cos(), 2.0 * (2.0 * pi * js[1] / 16.0).cos(), 2.0 * (2.0 * pi * js[2] / 16.0).cos(), 2.0 * (2.0 * pi * js[3] / 16.0).cos()]
        };
        let mut w = [[0.0f64; 4]; 4];
        if general && pjs.contains("\"W\": [") {
            let v = jarr(&pjs, "W");
            for i in 0..4 { for k in 0..4 { w[i][k] = v[4 * i + k]; } }
        } else {
            for i in 0..4 { for k in 0..4 { w[i][k] = th[i].powi(k as i32); } }
        }
        let mut lv = [[0.0f64; 4]; 3];
        if general {
            for (k, key) in ["l1", "l2", "l3"].iter().enumerate() {
                let v = jarr(&pjs, key);
                for i in 0..4 { lv[k][i] = v[i]; }
            }
        } else {
            for (k, &aa) in [3.0f64, 5.0, 7.0].iter().enumerate() {
                for i in 0..4 {
                    lv[k][i] = 2.0 * ((pi * aa * js[i] / 16.0).sin() / (pi * js[i] / 16.0).sin()).abs().ln();
                }
            }
        }
        let mat = [[lv[0][0], lv[1][0], lv[2][0]], [lv[0][1], lv[1][1], lv[2][1]], [lv[0][2], lv[1][2], lv[2][2]]];
        let det3 = mat[0][0] * (mat[1][1] * mat[2][2] - mat[1][2] * mat[2][1]) - mat[0][1] * (mat[1][0] * mat[2][2] - mat[1][2] * mat[2][0]) + mat[0][2] * (mat[1][0] * mat[2][1] - mat[1][1] * mat[2][0]);
        let regulator = det3.abs() / 8.0;
        let inv = inv3(mat);
        let x4 = (x as f64).powf(0.25);
        let mut bmax = [0.0f64; 4];
        for sgn in 0..8u32 {
            let su = if sgn & 1 == 0 { -0.5 } else { 0.5 };
            let sv = if sgn & 2 == 0 { -0.5 } else { 0.5 };
            let sw = if sgn & 4 == 0 { -0.5 } else { 0.5 };
            for i in 0..4 {
                let li = su * lv[0][i] + sv * lv[1][i] + sw * lv[2][i];
                bmax[i] = bmax[i].max(x4 * li.exp());
            }
        }
        let vinv = inv4(w);
        let range = |k: usize| -> (i64, i64) {
            let (mut lo, mut hi) = (0.0, 0.0);
            for i in 0..4 {
                let t = vinv[k][i] * bmax[i];
                if t < 0.0 { lo += t } else { hi += t }
            }
            ((lo.floor() - 1.0) as i64, (hi.ceil() + 1.0) as i64)
        };
        // integer multiplication matrices M_j = V^-1 diag(w[.][j]) V
        let mut mm = [[0i32; 16]; 3];
        for j in 1..4 {
            for r in 0..4 {
                for c in 0..4 {
                    let mut v = 0.0;
                    for i in 0..4 {
                        v += vinv[r][i] * w[i][j] * w[i][c];
                    }
                    let rv = v.round();
                    assert!((v - rv).abs() < 1e-6, "multiplication matrix entry {v} is not an integer (basis is not an order?)");
                    mm[j - 1][r * 4 + c] = rv as i32;
                }
            }
        }
        Setup4 { label, disc, conductor, split_res, ram_roots, w, lv, inv, regulator, bmax, d_range: range(3), c_range: range(2), b_range: range(1), mm }
    }

    /// Exact norm of a + b w1 + c w2 + d w3 as the determinant of the multiplication matrix (i128 reference).
    pub fn norm_i128(&self, a: i64, b: i64, c: i64, d: i64) -> i128 {
        let mut m = [[0i128; 4]; 4];
        for r in 0..4 {
            for cc in 0..4 {
                m[r][cc] = (if r == cc { a as i128 } else { 0 }) + b as i128 * self.mm[0][r * 4 + cc] as i128 + c as i128 * self.mm[1][r * 4 + cc] as i128 + d as i128 * self.mm[2][r * 4 + cc] as i128;
            }
        }
        det4(&m)
    }
}

pub fn det4(a: &[[i128; 4]; 4]) -> i128 {
    let s0 = a[0][0] * a[1][1] - a[1][0] * a[0][1];
    let s1 = a[0][0] * a[1][2] - a[1][0] * a[0][2];
    let s2 = a[0][0] * a[1][3] - a[1][0] * a[0][3];
    let s3 = a[0][1] * a[1][2] - a[1][1] * a[0][2];
    let s4 = a[0][1] * a[1][3] - a[1][1] * a[0][3];
    let s5 = a[0][2] * a[1][3] - a[1][2] * a[0][3];
    let c5 = a[2][2] * a[3][3] - a[3][2] * a[2][3];
    let c4 = a[2][1] * a[3][3] - a[3][1] * a[2][3];
    let c3 = a[2][1] * a[3][2] - a[3][1] * a[2][2];
    let c2 = a[2][0] * a[3][3] - a[3][0] * a[2][3];
    let c1 = a[2][0] * a[3][2] - a[3][0] * a[2][2];
    let c0 = a[2][0] * a[3][1] - a[3][0] * a[2][1];
    s0 * c5 - s1 * c4 + s2 * c3 + s3 * c2 - s4 * c1 + s5 * c0
}
