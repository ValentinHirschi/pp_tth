//! Settings and quadrature rules.
use crate::tri6::fpx::{Ctx, Fp};
use crate::tri6::lin;
use crate::tri6::real::*;

#[derive(Clone, Debug)]
pub struct Opt {
    pub nt: usize, pub ninf: usize, pub frac: f64, pub ngl: usize, pub far: f64, pub alt: bool, pub tilt: f64,
    pub ny: usize, pub y0: f64, pub mid: Vec<f64>, pub ngy: usize, pub n2: usize, pub qy: i64, pub jit: bool,
}
impl Default for Opt {
    fn default() -> Self {
        Opt { nt: 45, ninf: 60, frac: 0.42, ngl: 12, far: 4.0, alt: false, tilt: 0.0, ny: 8, y0: 0.02, mid: vec![0.06, 0.2, 0.5, 0.8, 0.94], ngy: 14, n2: 28, qy: 4, jit: false }
    }
}
impl Opt {
    /// the quadrature nodes and the path of a run as text, for the record and for the test that two runs are different
    pub fn nodes(&self) -> String { format!("ngl={} ngy={} n2={} ny={} qy={} y0={} mid={}", self.ngl, self.ngy, self.n2, self.ny, self.qy, self.y0, self.mid.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",")) }
    pub fn path(&self) -> String { format!("alt={} tilt={} frac={} far={} nt={} ninf={}", self.alt as u8, self.tilt, self.frac, self.far, self.nt, self.ninf) }
    pub fn set(&mut self, x: &str) {
        let (k, v) = x.split_once('=').unwrap(); let u = || v.parse::<usize>().unwrap(); let f = || v.parse::<f64>().unwrap();
        match k {
            "nt" => self.nt = u(), "ninf" => self.ninf = u(), "frac" => self.frac = f(), "ngl" => self.ngl = u(), "far" => self.far = f(),
            "alt" => self.alt = v == "1", "jit" => self.jit = v == "1", "tilt" => self.tilt = f(), "ny" => self.ny = u(), "y0" => self.y0 = f(), "ngy" => self.ngy = u(), "n2" => self.n2 = u(),
            "qy" => self.qy = u() as i64, "mid" => self.mid = v.split(',').filter(|x| !x.is_empty()).map(|x| x.parse().unwrap()).collect(), _ => panic!("option {}", k),
        }
    }
}
pub struct Rules<R> { pub gl: Vec<(R, R)>, pub y: Vec<(R, R, R)>, pub amp: f64 }

/// Rule on [0,1], exact for x^(p/q) ln^k x for all classes (p, k): Gauss-Legendre in z = x^(1/q) with n nodes and the smallest weighted
/// correction of its weights. Returns the nodes x with weights and the sum of |w| (1 for a positive rule).
fn log_rule(cx: &Ctx<8>, n: usize, q: i64, cl: &[(i64, i64)]) -> (Vec<(Fp<8>, Fp<8>)>, f64) {
    let g = lin::gauss::<8>(n); let z: Vec<Fp<8>> = g.iter().map(|x| x.0).collect(); let l: Vec<Fp<8>> = z.iter().map(|x| cx.ln(x)).collect();
    let w0: Vec<Fp<8>> = g.iter().map(|x| (x.1 * x.0.powi(q - 1)).mul_i64(q)).collect();
    let a: Vec<Vec<Fp<8>>> = cl.iter().map(|(p, k)| z.iter().zip(&l).map(|(z, l)| z.powi(*p) * l.powi(*k)).collect()).collect();
    // int_0^1 dx x^(p/q) ln^k z = q int dz z^(p+q-1) ln^k z = q (-1)^k k!/(p+q)^(k+1)
    let r: Vec<Fp<8>> = cl.iter().zip(&a).map(|((p, k), a)| {
        let mut v = Fp::from_i64(q); for j in 1..=*k { v = v.mul_i64(-j); }
        let mut v = v.div(&Fp::from_i64(p + q).powi(k + 1)); for (x, w) in a.iter().zip(&w0) { v -= *x * *w; } v }).collect();
    let m: Vec<Vec<Fp<8>>> = a.iter().map(|x| a.iter().map(|y| { let mut s = Fp::ZERO; for i in 0..n { s += x[i] * y[i] * w0[i]; } s }).collect()).collect();
    let c = lin::solve(m, r);
    let w: Vec<Fp<8>> = (0..n).map(|i| { let mut s = Fp::one(); for (c, a) in c.iter().zip(&a) { s += *c * a[i]; } s * w0[i] }).collect();
    let amp = w.iter().map(|x| x.to_f64().abs()).sum();
    (z.iter().map(|z| z.powi(q)).zip(w).collect(), amp)
}

fn rules_hp(o: &Opt) -> Rules<Hp> {
    let cx = Ctx::<8>::get(); let c = |x: &Fp<8>| -> Hp { crate::tri6::fpx::conv(x) }; let one = Fp::<8>::one();
    let gl = lin::gauss::<8>(o.ngl).iter().map(|x| (c(&x.0), c(&x.1))).collect();
    // y^(k/2) with one logarithm, integer powers with two
    let hq = o.qy / 2; let mut cl = vec![]; for k in 0..=o.ny as i64 { cl.push((k * hq, 0)); cl.push((k * hq, 1)); if k % 2 == 0 { cl.push((k * hq, 2)); } }
    let (ry, amp) = log_rule(cx, o.n2, o.qy, &cl); let mut y = vec![]; let y0 = Fp::<8>::from_f64(o.y0);
    for (z, w) in &ry { let v = y0 * *z; let w = y0 * *w; y.push((c(&v), c(&(one - v)), c(&w))); y.push((c(&(one - v)), c(&v), c(&w))); }
    let mut br = vec![y0]; br.extend(o.mid.iter().map(|x| Fp::from_f64(*x))); br.push(one - y0); let g = lin::gauss::<8>(o.ngy);
    for i in 0..br.len() - 1 { let l = br[i + 1] - br[i]; for (x, w) in &g { let v = br[i] + l * *x; y.push((c(&v), c(&(one - v)), c(&(l * *w)))); } }
    Rules { gl, y, amp }
}

thread_local! { static KEEP: std::cell::RefCell<Vec<(String, std::rc::Rc<Rules<Hp>>)>> = const { std::cell::RefCell::new(vec![]) }; }
/// the rules do not depend on the event: computed once per process
pub fn rules<R: Real>(o: &Opt) -> Rules<R> {
    let key = format!("{} {} {} {:?} {} {} {}", o.ngl, o.ny, o.y0, o.mid, o.ngy, o.n2, o.qy); let hit = KEEP.with(|k| k.borrow().iter().find(|x| x.0 == key).map(|x| x.1.clone()));
    let r = hit.unwrap_or_else(|| { let r = std::rc::Rc::new(rules_hp(o)); KEEP.with(|k| k.borrow_mut().push((key, r.clone()))); r });
    Rules { gl: r.gl.iter().map(|x| (R::hp(&x.0), R::hp(&x.1))).collect(), y: r.y.iter().map(|x| (R::hp(&x.0), R::hp(&x.1), R::hp(&x.2))).collect(), amp: r.amp }
}
