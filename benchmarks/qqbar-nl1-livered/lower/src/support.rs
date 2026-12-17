//! Numeric helpers (Numerica Complex<F64>).
use crate::colour;
use serde_json::{Value, json};
use std::{collections::BTreeMap, time::Instant};
use symbolica::domains::float::{Complex, F64, Real};

pub type F = F64;
pub type C = Complex<F64>;
pub fn f(x: f64) -> F {
    F64(x)
}
pub fn cx(re: f64, im: f64) -> C {
    Complex::new(F64(re), F64(im))
}
pub type V2 = [C; 2];
pub type E2 = [F; 2];
pub const NL: f64 = 5.0;
pub const ULP16: f64 = 16. * f64::EPSILON;
pub const CF: f64 = 4. / 3.;
pub const TF: f64 = 0.5;
pub const B0L: f64 = -4. * TF / 3.;

pub fn absc(z: &C) -> F {
    (z.re * z.re + z.im * z.im).sqrt()
}
pub fn loop_factor() -> F {
    let pi = f(1.).pi();
    f(1.) / (f(16.) * pi * pi)
}
pub fn euler() -> F {
    f(1.).euler()
}
pub fn rs(z: &C, k: F) -> C {
    *z * C::new(k, f(0.))
}

pub fn cpu_seconds() -> f64 {
    let s = std::fs::read_to_string("/proc/self/stat").unwrap_or_default();
    let rest: Vec<&str> = s.rsplit_once(") ").map(|x| x.1).unwrap_or("").split_whitespace().collect();
    let t = |i: usize| rest.get(i).and_then(|x| x.parse::<u64>().ok()).unwrap_or(0);
    (t(11) + t(12)) as f64 / 100.0
}

pub struct Clock {
    t0: Instant,
    c0: f64,
    last_wall: f64,
    last_cpu: f64,
    pub stages: Vec<Value>,
}
impl Clock {
    pub fn new() -> Self {
        let c = cpu_seconds();
        Self { t0: Instant::now(), c0: c, last_wall: 0., last_cpu: c, stages: vec![] }
    }
    pub fn mark(&mut self, name: &str) {
        let w = self.t0.elapsed().as_secs_f64();
        let c = cpu_seconds();
        self.stages.push(json!({"stage":name,"wall_s":w-self.last_wall,"cpu_s":c-self.last_cpu,"wall_since_entry_s":w,"cpu_since_entry_s":c-self.c0}));
        self.last_wall = w;
        self.last_cpu = c;
    }
}
impl Default for Clock {
    fn default() -> Self {
        Self::new()
    }
}

/// Owned Laurent series: coefficients from `lo`; NaN marks an unavailable order (never zero-filled).
#[derive(Clone, Debug)]
pub struct Ser {
    pub lo: i32,
    pub c: Vec<C>,
}
pub fn nan() -> C {
    cx(f64::NAN, f64::NAN)
}
impl Ser {
    pub fn hi(&self) -> i32 {
        self.lo + self.c.len() as i32 - 1
    }
    pub fn at(&self, p: i32) -> C {
        if p > self.hi() {
            return nan();
        }
        if p < self.lo {
            return cx(0., 0.);
        }
        self.c[(p - self.lo) as usize]
    }
    pub fn scale(&self, k: C) -> Ser {
        Ser { lo: self.lo, c: self.c.iter().map(|z| *z * k).collect() }
    }
    pub fn map(&self, g: impl Fn(&C) -> C) -> Ser {
        Ser { lo: self.lo, c: self.c.iter().map(g).collect() }
    }
}
pub fn avail(z: &C) -> bool {
    z.re.0.is_finite() && z.im.0.is_finite()
}

#[derive(Clone)]
pub struct Row {
    pub hel: [i8; 4],
    pub m0: V2,
    /// [bare, renormalized] amplitude vectors per order from -2
    pub a: [Vec<V2>; 2],
    pub l: [Vec<V2>; 2],
    pub ea: [Vec<E2>; 2],
    pub el: [Vec<E2>; 2],
}

pub const G: [f64; 2] = [2.0, 9.0];
pub fn herm(x: &V2, y: &V2) -> C {
    (0..2).fold(cx(0., 0.), |s, c| s + x[c].conj() * y[c] * cx(G[c], 0.))
}
pub fn eabs(e: &E2, y: &V2) -> F {
    (0..2).fold(f(0.), |s, c| s + e[c] * f(G[c]) * absc(&y[c]))
}
pub fn ee(e: &E2, e2: &E2) -> F {
    (0..2).fold(f(0.), |s, c| s + e[c] * f(G[c]) * e2[c])
}
pub fn factorial(n: usize) -> F {
    (1..=n).fold(f(1.), |s, i| s * f(i as f64))
}

/// [|M1|^2]_{nl1,k} = sum_h sum_{i+j=k} 2Re<A_i|G|L_j> with linear modelled error, k = -4..=0.
/// A missing (NaN) input order propagates as NaN into every order that needs it.
pub fn laurent_square(rows: &[Row], s: usize) -> BTreeMap<i32, (F, F)> {
    let mut out = BTreeMap::new();
    for k in -4..=0 {
        let (mut v, mut e) = (f(0.), f(0.));
        for r in rows {
            for i in -2..=(k + 2) {
                let j = k - i;
                if !(-2..=2).contains(&j) {
                    continue;
                }
                let lj = &r.l[s][(j + 2) as usize];
                let elj = &r.el[s][(j + 2) as usize];
                let (ai, eai) = match r.a[s].get((i + 2) as usize) {
                    Some(a) => (*a, r.ea[s][(i + 2) as usize]),
                    None => ([nan(), nan()], [f(f64::NAN); 2]),
                };
                // L_j == 0 exactly (structural, e.g. bare L at eps^-2) does not need A_i
                if lj.iter().all(|z| z.re.0 == 0. && z.im.0 == 0.) && elj.iter().all(|x| x.0 == 0.) {
                    continue;
                }
                v += f(2.) * herm(&ai, lj).re;
                e += f(2.) * (eabs(&eai, lj) + eabs(elj, &ai) + ee(&eai, elj));
            }
        }
        out.insert(k, (v, e));
    }
    out
}

/// Finite hard cross 2 Re sum_h <A_ren^(0)|G|L_ren^(0)> (each unordered pair counted once).
pub fn hard_cross(rows: &[Row]) -> (F, F) {
    let (mut v, mut e) = (f(0.), f(0.));
    for r in rows {
        let (a, l) = (&r.a[1][2], &r.l[1][2]);
        v += f(2.) * herm(a, l).re;
        e += f(2.) * (eabs(&r.ea[1][2], l) + eabs(&r.el[1][2], a) + ee(&r.ea[1][2], &r.el[1][2]));
    }
    (v, e)
}

/// Becher-Neubert one-loop anomalous-dimension matrix for q qbar -> t tbar.
pub fn gamma0(k: &colour::ColourOps, mom: &[[f64; 4]; 5], mt: f64, mu2: f64) -> ([[C; 2]; 2], F) {
    let p: Vec<[F; 4]> = mom.iter().map(|x| x.map(f)).collect();
    let md = |a: &[F; 4], b: &[F; 4]| a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
    let pi = f(1.).pi();
    let cusp = f(4.);
    let cf = f(4.) / f(3.);
    let kk = |i: usize, j: usize| k.k[(i - 1) * 4 + (j - 1)];
    let mut g = [[cx(0., 0.); 2]; 2];
    let add = |g: &mut [[C; 2]; 2], m: [[C; 2]; 2], w: C| {
        for a in 0..2 {
            for b in 0..2 {
                g[a][b] += m[a][b] * w;
            }
        }
    };
    let s12 = f(2.) * md(&p[0], &p[1]);
    add(&mut g, kk(1, 2), C::new(cusp * (f(mu2) / s12).log(), cusp * pi));
    let mt2 = f(mt) * f(mt);
    let beta = (md(&p[2], &p[3]) / mt2).acosh();
    let th = beta.tanh();
    add(&mut g, kk(3, 4), C::new(-cusp * beta / th, cusp * pi / th));
    for i in [3usize, 4] {
        for j in [1usize, 2] {
            let x = f(mt) * f(mu2).sqrt() / (f(2.) * md(&p[i - 1], &p[j - 1]));
            add(&mut g, kk(i, j), C::new(cusp * x.log(), f(0.)));
        }
    }
    let diag = f(2.) * (f(-3.) * cf) + f(2.) * (f(-2.) * cf);
    g[0][0] += C::new(diag, f(0.));
    g[1][1] += C::new(diag, f(0.));
    (g, -cusp * f(2.) * cf)
}

/// Decimal string of a binary64 value: shortest round-trip, explicit exponent, never NaN/Inf.
pub fn dec(x: f64) -> Value {
    if !x.is_finite() {
        return Value::Null;
    }
    json!(format!("{x:e}"))
}
/// [Re, Im, errRe, errIm] tuple; unavailable -> nulls.
pub fn tuple(z: &C, e: Option<(f64, f64)>) -> Value {
    if !avail(z) {
        return json!([null, null, null, null]);
    }
    match e {
        Some((a, b)) if a.is_finite() && b.is_finite() => json!([dec(z.re.0), dec(z.im.0), dec(a), dec(b)]),
        _ => json!([dec(z.re.0), dec(z.im.0), null, null]),
    }
}
