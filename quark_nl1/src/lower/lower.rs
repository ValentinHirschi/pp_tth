//! Laurent series, renormalisation and infrared constants, assembly of all outputs.
use crate::lower::event::Ev;
use crate::lower::exact::*;
use crate::lower::fl::*;
use crate::lower::flow::{topologies, Topo, OFF, S9};
use crate::lower::graphs::{Gen, Term};
use crate::lower::red::Co;
use std::collections::BTreeMap;

/// Laurent series, orders lo .. lo+len-1 valid
#[derive(Clone, Debug)]
pub struct La<const N: usize> { pub lo: i32, pub c: Vec<Cx<N>> }
impl<const N: usize> La<N> {
    pub fn hi(&self) -> i32 { self.lo + self.c.len() as i32 - 1 }
    pub fn at(&self, o: i32) -> Cx<N> { assert!(o <= self.hi(), "order {} beyond {}", o, self.hi()); if o < self.lo { Cx::ZERO } else { self.c[(o - self.lo) as usize] } }
    pub fn from_ser<const M: usize>(s: &Ser<N, M>, lo: i32) -> Self { La { lo, c: s.c.to_vec() } }
    /// polynomial in 1/e and e known exactly: padded to 12 orders
    pub fn ex(lo: i32, c: &[Q]) -> Self { let mut v: Vec<Cx<N>> = c.iter().map(|x| Cx::real(q_to_fl(x))).collect(); v.resize(12, Cx::ZERO); La { lo, c: v } }
    pub fn add(&self, o: &Self) -> Self { let lo = self.lo.min(o.lo); let hi = self.hi().min(o.hi()); La { lo, c: (lo..=hi).map(|k| self.at(k) + o.at(k)).collect() } }
    pub fn sub(&self, o: &Self) -> Self { self.add(&o.scale(-Fl::one())) }
    pub fn mul(&self, o: &Self) -> Self { let lo = self.lo + o.lo; let hi = (self.hi() + o.lo).min(o.hi() + self.lo); La { lo, c: (lo..=hi).map(|k| { let mut s = Cx::ZERO; for i in self.lo..=k - o.lo { s += self.at(i) * o.at(k - i); } s }).collect() } }
    pub fn inv(&self) -> Self { let i0 = self.c[0].recip(); let mut v: Vec<Cx<N>> = vec![]; for n in 0..self.c.len() { let mut s = if n == 0 { Cx::one() } else { Cx::ZERO }; for j in 1..=n { s -= self.c[j] * v[n - j]; } v.push(s * i0); } La { lo: -self.lo, c: v } }
    pub fn scale(&self, k: Fl<N>) -> Self { La { lo: self.lo, c: self.c.iter().map(|x| x.scale(k)).collect() } }
    pub fn qs(&self, a: i64, b: i64) -> Self { self.scale(Fl::from_i64(a).div_i(b)) }
    pub fn conj(&self) -> Self { La { lo: self.lo, c: self.c.iter().map(|x| x.conj()).collect() } }
}
fn f<const N: usize>(a: i64, b: i64) -> Fl<N> { Fl::from_i64(a).div_i(b) }

/// Gamma(n + c e) exp(c gamma e)
pub fn gamma<const N: usize>(cx: &Ctx<N>, n: i64, c: i64) -> La<N> {
    let mut r = La::from_ser(&cx.gam1::<10>(c), 0);
    if n >= 1 { for j in 1..n { r = r.mul(&La::ex(0, &[qi(j), qi(c)])); } } else { for j in n..=0 { let d = if j == 0 { La::ex(1, &[qi(c)]) } else { La::ex(0, &[qi(j), qi(c)]) }; r = r.mul(&d.inv()); } }
    r
}
/// B0 without the momentum factor: exp(gamma e) Gamma(e) Gamma(1-e)^2 / Gamma(2-2e)
pub fn bub<const N: usize>(cx: &Ctx<N>) -> La<N> { let g = gamma(cx, 1, -1); gamma(cx, 0, 1).mul(&g).mul(&g).mul(&gamma(cx, 2, -2).inv()) }
/// -T_F 2(d-2)/(d-1)
pub fn blf<const N: usize>() -> La<N> { La::ex(0, &[qi(-2), qi(2)]).mul(&La::ex(0, &[qi(3), qi(-2)]).inv()) }

/// on-shell constants per C_F for a gluon line (-k^2)^-(1 + a1 e): (Sigma/m, dSigma/dpslash)
pub fn onshell<const N: usize>(cx: &Ctx<N>, a1: i64) -> (La<N>, La<N>) {
    // I(a0 + a1 e, b)
    let i = |a0: i64, b: i64| -> La<N> { if b == 0 { return La::ex(0, &[]); } gamma(cx, a0 + b - 2, a1 + 1).mul(&gamma(cx, 4 - 2 * a0 - b, -2 - 2 * a1)).mul(&gamma(cx, b, 0).mul(&gamma(cx, 4 - a0 - b, -2 - a1)).inv()) };
    let d2 = La::<N>::ex(0, &[qi(2), qi(-2)]); let d = La::<N>::ex(0, &[qi(4), qi(-2)]);
    let sig = i(1, 1).qs(2, 1).sub(&d2.mul(&i(0, 1)).qs(1, 2));
    let ip = |a0: i64| i(a0, 2).add(&i(a0 - 1, 2).sub(&i(a0, 1)).qs(1, 2)); let (p1, p0) = (ip(1), ip(0));
    let a = d2.mul(&i(1, 1).add(&i(0, 1).qs(1, 2))).qs(-1, 1);
    let ap = d2.mul(&p1.add(&p0.sub(&i(1, 1)).qs(1, 2)).sub(&i(0, 1).qs(1, 2))).qs(-1, 1); let bp = d.mul(&p1);
    (sig, a.add(&ap.add(&bp).qs(2, 1)))
}

/// renormalisation constants (coefficients of powers of a)
pub struct Uv<const N: usize> { pub a1l: La<N>, pub a1g: La<N>, pub a1h: La<N>, pub a2l: La<N>, pub a2lh: La<N>, pub b1: La<N>, pub c1: La<N>, pub b2l: La<N>, pub c2l: La<N> }
pub fn uv<const N: usize>(cx: &Ctx<N>) -> Uv<N> {
    let a1l = La::ex(-1, &[q(2, 3)]); let a1g = La::ex(-1, &[qi(-11)]); let a1h = gamma(cx, 0, 1).qs(2, 3);
    let a2l = La::ex(-2, &[q(-44, 3), q(38, 6)]); // -2*11*(2/3) ; (20/3*3 + 4*4/3)/2/2 = (20+16/3)/4 = 19/3
    let a2lh = a1h.mul(&a1l).qs(2, 1);
    let (s, z) = onshell(cx, 0); let (b1, c1) = (z.qs(4, 3), s.qs(-4, 3)); let (s2, z2) = onshell(cx, 1); let bf = blf().mul(&bub(cx));
    let b2l = bf.mul(&z2).qs(4, 3).add(&a1l.mul(&b1)); let c2l = bf.mul(&s2).qs(-4, 3).add(&a1l.mul(&c1));
    Uv { a1l, a1g, a1h, a2l, a2lh, b1, c1, b2l, c2l }
}
impl<const N: usize> Uv<N> {
    /// one-loop bare factors scale with (mu^2)^e, two-loop bare parts with (mu^2)^(2e); the MSbar constants do not change
    fn at_mu(&self, p: &La<N>) -> Self {
        let (b1, c1, a1h) = (self.b1.mul(p), self.c1.mul(p), self.a1h.mul(p)); let p2 = p.mul(p);
        let two = |x: &La<N>, o: &La<N>, n: &La<N>| x.sub(&self.a1l.mul(o)).mul(&p2).add(&self.a1l.mul(n));
        Uv { b2l: two(&self.b2l, &self.b1, &b1), c2l: two(&self.c2l, &self.c1, &c1), a2lh: a1h.mul(&self.a1l).qs(2, 1), a1l: self.a1l.clone(), a1g: self.a1g.clone(), a2l: self.a2l.clone(), a1h, b1, c1 }
    }
}
/// Gamma expectation in the Born colour state: (one loop, two-loop n_l part) and Gamma' of both
pub struct Ir<const N: usize> { pub g0: Cx<N>, pub g1l: Cx<N>, pub gp0: Fl<N>, pub gp1l: Fl<N>, pub z1: La<N>, pub z2l: La<N> }
pub fn ir<const N: usize>(cx: &Ctx<N>, ev: &Ev, lmu: Fl<N>) -> Ir<N> {
    let one = qi(1); let ln = |x: &Q| cx.ln(q_to_fl::<N>(x)); let ls = Cx::new(lmu - ln(&ev.s), cx.pi); // ln(mu^2/(-s))
    let l = |t: &Q| lmu.shl(-1) - ln(&(&one - t)); // ln(m mu / (2 pI.pj))
    let x: Fl<N> = q_to_fl(&(&(&ev.s34 - &qi(2)) * &q(1, 2))); let r = (x * x - Fl::one()).sqrt(); let b = cx.ln(x + r); let coth = x / r; let bcb = Cx::new(b, -cx.pi).scale(coth);
    let mut sum = ls.scale(f(1, 6)) - bcb.scale(f(1, 6));
    sum = sum + Cx::real((l(&ev.t13) + l(&ev.t24)) * f(-7, 6) + (l(&ev.t23) + l(&ev.t14)) * f(-1, 3));
    let z2 = cx.zeta[2]; // pi^2 = 6 zeta2
    let gq1 = (f::<N>(130, 27) + z2.mul_i(4)) * f(2, 3); let gt1 = f::<N>(40, 9) * f(2, 3); let (c0, c1) = (Fl::<N>::from_i64(4), f::<N>(-40, 9));
    let g0 = sum.scale(c0) + Cx::real(Fl::from_i64(2) * (Fl::from_i64(-4) + f(-8, 3))); let g1l = sum.scale(c1) + Cx::real((gq1 + gt1).shl(1));
    let (gp0, gp1l) = (c0 * f(-8, 3), c1 * f(-8, 3)); let b0l = f::<N>(-2, 3);
    let mk = |lo: i32, v: Vec<Cx<N>>| { let mut c = v; c.resize(12, Cx::ZERO); La { lo, c } };
    let z1 = mk(-2, vec![Cx::real(gp0.shl(-2)), g0.shl(-1)]);
    let z2l = mk(-3, vec![Cx::real(-(b0l * gp0).mul_i(3).shl(-4)), (Cx::real(gp1l) - g0.scale(b0l).shl(2)).shl(-4), g1l.shl(-2)]);
    Ir { g0, g1l, gp0, gp1l, z1, z2l }
}

// ---------------- exact part and masters ----------------
pub struct Exact { pub ev: Ev, pub born: Q, pub dborn: Q, pub terms: Vec<(String, char, usize, Co)>, pub topo: Vec<Vec<Topo>> }
pub const NPROP: [usize; 6] = [5, 5, 4, 4, 3, 3]; // number of true propagators per family (they come first)
pub fn exact(ev: &Ev, keep: &dyn Fn(&mut Vec<Term>)) -> Exact {
    let mut g = Gen::new(ev); let (born, dborn) = g.born(); let mut t = g.all(); keep(&mut t);
    let terms = t.iter().map(|x| (x.name.clone(), x.class, x.fam, g.fams[x.fam].cancel(x.top, &x.num))).collect();
    let topo = (0..6).map(|i| topologies(&ev.sq, &g.fams[i].l[..NPROP[i]])).collect(); Exact { ev: ev.clone(), born, dborn, terms, topo }
}
pub type Mas<const N: usize> = Vec<BTreeMap<u8, S9<N>>>;
/// coefficients times masters, orders eps^-2 .. eps^1 (I_L = (-1)^|L| J_L)
pub fn combine<const N: usize>(c: &Co, m: &BTreeMap<u8, S9<N>>) -> La<N> {
    let mut r = La { lo: -2, c: vec![Cx::ZERO; 4] };
    for (k, x) in c { let s = &m[k]; let neg = k.count_ones() % 2 == 1; for j in 0..4usize { if x.0[j].is_zero() { continue; } let v = q_to_fl::<N>(&x.0[j]); for o in j..4 { let t = s.c[o - j].scale(v); if neg { r.c[o] -= t } else { r.c[o] += t } } } }
    let _ = OFF; r
}

/// All outputs in units m_t = 1 without loop factors.
pub struct Out<const N: usize> { pub v: BTreeMap<String, La<N>>, pub loops: BTreeMap<String, i32> }
#[derive(Clone, Copy, Default)] pub struct Mut { pub no_dec: bool, pub twice_uv: bool, pub ir_sign: bool, pub lmu: i64 } // lmu: ln(mu^2/m^2) in tenths
pub fn assemble<const N: usize>(cx: &Ctx<N>, e: &Exact, m: &Mas<N>, mu: Mut) -> Out<N> {
    let b = q_to_fl::<N>(&e.born); let d = q_to_fl::<N>(&e.dborn); let mut v: BTreeMap<String, La<N>> = BTreeMap::new(); let mut loops = BTreeMap::new();
    let zero = La { lo: -2, c: vec![Cx::ZERO; 4] }; let mut cls: BTreeMap<char, La<N>> = "abcdeHL".chars().map(|c| (c, zero.clone())).collect();
    for (_, c, fi, co) in &e.terms { let t = combine(co, &m[*fi]); let x = cls.get_mut(c).unwrap(); *x = x.add(&t); }
    let mut g = zero.clone(); for c in "abcde".chars() { g = g.add(&cls[&c]); } let h = cls[&'H'].clone(); let x = g.add(&h);
    let lmu = Fl::<N>::from_i64(mu.lmu).div_i(10); let mp: La<N> = La::from_ser(&Ser::<N, 10>::expe(Cx::real(lmu)), 0); let (g, h, x) = (g.mul(&mp), h.mul(&mp), x.mul(&mp));
    let mut u = uv(cx); if mu.lmu != 0 { u = u.at_mu(&mp); } if mu.no_dec { u.a1h = La::ex(-1, &[]); u.a2lh = La::ex(-2, &[]); } let r = ir(cx, &e.ev, lmu);
    let one = La::<N>::ex(0, &[qi(1)]);
    let ps: La<N> = La::from_ser(&Ser::<N, 10>::expe(Cx::new(lmu - cx.ln(q_to_fl(&e.ev.s)), cx.pi)), 0); let pil = blf().mul(&bub(cx)).mul(&ps); let rl = u.a1l.add(&pil); let bc = u.b1.add(&u.c1);
    // n_l and n_l n_h additions
    let mut uvl = u.a1l.mul(&g).qs(2, 1).add(&u.a1g.mul(&pil).qs(2, 1).add(&bc.mul(&rl)).add(&u.a2l).add(&u.b2l).add(&u.c2l).scale(b)).add(&u.c1.mul(&rl).add(&u.c2l).scale(d));
    if mu.twice_uv { uvl = uvl.add(&u.a1l.mul(&g).qs(2, 1)); }
    let uvh = u.a1l.mul(&h).qs(2, 1).add(&u.a1h.mul(&pil).qs(2, 1).add(&u.a2lh).scale(b));
    let mut bn = r.z1.mul(&rl).add(&r.z2l).scale(b); if mu.ir_sign { bn = bn.scale(-Fl::one()); }
    let (tl, th) = (bn.sub(&uvl), uvh.scale(-Fl::one()));
    let r10 = x.add(&u.a1g.add(&u.a1h).add(&bc).scale(b)).add(&u.c1.scale(d));
    let re = |l: La<N>| La { lo: l.lo, c: l.c.iter().map(|z| Cx::real(z.re)).collect() };
    let sqb = re(pil.conj().mul(&x)); let sqr = re(rl.conj().mul(&r10)); let fin1 = r10.sub(&r.z1.scale(b)); let cross = re(rl.conj().mul(&fin1));
    let mut put = |k: &str, l: La<N>, n: i32| { v.insert(k.into(), l); loops.insert(k.into(), n); };
    put("born_2BB", one.scale(b), 0); put("born_2BDB", one.scale(d), 0); put("G", g, 1); put("H", h, 1); put("L", cls[&'L'].clone(), 1); put("L_formula", pil.scale(b), 1);
    for c in "abcde".chars() { put(&format!("class_{}", c), cls[&c].clone(), 1); }
    put("T_total", tl.add(&th), 2); put("T_l", tl, 2); put("T_l_n_h", th, 2); put("uv_n_l", uvl, 2); put("uv_n_l_n_h", uvh, 2); put("bn_ir", bn, 2);
    put("square_bare", sqb, 2); put("square_ren", sqr, 2); put("fin1", fin1, 1); put("cross", cross, 2);
    Out { v, loops }
}
