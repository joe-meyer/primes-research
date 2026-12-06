//! Cubic field set-up and box geometry used by `mmcheck` (the GPU enumerator itself uses the degree-generic `torusn`).

pub fn arg(args: &[String], k: &str, d: &str) -> String {
    args.iter().position(|a| a == k).and_then(|i| args.get(i + 1)).cloned().unwrap_or(d.to_string())
}

pub struct Setup {
    pub field: i64,
    pub th: [f64; 3],
    pub l1: [f64; 3],
    pub l2: [f64; 3],
    pub poly: [i64; 3], // f = x^3 + poly[0] x^2 + poly[1] x + poly[2]
    pub disc: u64,
    pub modulus: u64, // 0 for "general" fields
    pub general: bool,
    pub regulator: f64,
}

fn jarr(js: &str, key: &str) -> Vec<f64> {
    let k = format!("\"{key}\": [");
    let i = js.find(&k).unwrap_or_else(|| panic!("missing {key}")) + k.len();
    let rest = &js[i..];
    rest[..rest.find(']').unwrap()].split(',').map(|t| t.trim().parse::<f64>().unwrap()).collect()
}

impl Setup {
    pub fn load(args: &[String]) -> Setup {
        let tau = std::f64::consts::TAU;
        let params_path = arg(args, "--params", "");
        let emb_th = |th: [f64; 3], a: i64, b: i64, c: i64| -> [f64; 3] {
            let (a, b, c) = (a as f64, b as f64, c as f64);
            [a + b * th[0] + c * th[0] * th[0], a + b * th[1] + c * th[1] * th[1], a + b * th[2] + c * th[2] * th[2]]
        };
        let (th, l1, l2, poly, disc, modulus, general, field);
        if !params_path.is_empty() {
            let js = std::fs::read_to_string(&params_path).expect("params file");
            let v = |k: &str| -> [f64; 3] { let a = jarr(&js, k); [a[0], a[1], a[2]] };
            th = v("th");
            l1 = v("l1");
            l2 = v("l2");
            let qq = js.find("\"q\": ").map(|i| { let r = &js[i + 5..]; r[..r.find(',').unwrap()].trim().parse::<u64>().unwrap() }).unwrap();
            general = js.contains("\"general\": true");
            let pl = jarr(&js, "poly");
            poly = [pl[1] as i64, pl[2] as i64, pl[3] as i64];
            if general {
                let dd = js.find("\"disc\": ").map(|i| { let r = &js[i + 8..]; r[..r.find(',').unwrap()].trim().parse::<u64>().unwrap() }).unwrap();
                modulus = 0;
                disc = dd;
                field = dd as i64;
            } else {
                modulus = qq;
                disc = qq * qq;
                field = qq as i64;
            }
        } else {
            let f: i64 = arg(args, "--field", "7").parse().unwrap();
            let (t, u1, u2, d, m): ([f64; 3], [i64; 3], [i64; 3], u64, u64) = match f {
                7 => ([2.0 * (tau / 7.0).cos(), 2.0 * (2.0 * tau / 7.0).cos(), 2.0 * (3.0 * tau / 7.0).cos()], [0, 1, 0], [1, 1, 0], 49, 7),
                9 => ([2.0 * (tau / 9.0).cos(), 2.0 * (2.0 * tau / 9.0).cos(), 2.0 * (4.0 * tau / 9.0).cos()], [0, 1, 0], [-2, 0, 1], 81, 9),
                _ => panic!("field must be 7 or 9 (or give --params)"),
            };
            let lg = |u: [i64; 3]| -> [f64; 3] {
                let e = emb_th(t, u[0], u[1], u[2]);
                [2.0 * e[0].abs().ln(), 2.0 * e[1].abs().ln(), 2.0 * e[2].abs().ln()]
            };
            poly = if f == 7 { [1, -2, -1] } else { [0, -3, 1] };
            th = t;
            l1 = lg(u1);
            l2 = lg(u2);
            disc = d;
            modulus = m;
            general = false;
            field = f;
        }
        let det = l1[0] * l2[1] - l1[1] * l2[0];
        Setup { field, th, l1, l2, poly, disc, modulus, general, regulator: det.abs() / 4.0 }
    }
}

/// Box geometry shared by the CPU statistics and the GPU launch.
pub struct Geom {
    pub bmax: [f64; 3],
    pub pw: [[f64; 3]; 3],
    pub c_lo: i64,
    pub c_hi: i64,
    pub b_lo: i64,
    pub b_hi: i64,
}

pub fn geom(s: &Setup, x: u64) -> Geom {
    let x3 = (x as f64).cbrt();
    let mut bmax = [0.0f64; 3];
    for &su in &[-0.5f64, 0.5] {
        for &sv in &[-0.5f64, 0.5] {
            let li = [su * s.l1[0] + sv * s.l2[0], su * s.l1[1] + sv * s.l2[1], su * s.l1[2] + sv * s.l2[2]];
            for i in 0..3 {
                bmax[i] = bmax[i].max(x3 * li[i].exp());
            }
        }
    }
    let th = s.th;
    let mut pw = [[0.0f64; 3]; 3];
    for i in 0..3 {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        let w = 1.0 / ((th[i] - th[j]) * (th[i] - th[k]));
        pw[i][0] = th[j] * th[k] * w;
        pw[i][1] = -(th[j] + th[k]) * w;
        pw[i][2] = w;
    }
    let range = |idx: usize| -> (f64, f64) {
        let (mut lo, mut hi) = (0.0, 0.0);
        for i in 0..3 {
            let t = pw[i][idx] * bmax[i];
            if t < 0.0 { lo += t } else { hi += t }
        }
        (lo, hi)
    };
    let (c_lo, c_hi) = range(2);
    let (b_lo, b_hi) = range(1);
    Geom { bmax, pw, c_lo: c_lo.floor() as i64 - 1, c_hi: c_hi.ceil() as i64 + 1, b_lo: b_lo.floor() as i64 - 1, b_hi: b_hi.ceil() as i64 + 1 }
}

