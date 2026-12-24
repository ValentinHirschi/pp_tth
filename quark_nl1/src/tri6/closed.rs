//! Closed parts: A = inner pole times ordinary one-loop integrals, U = reference for the outer ultraviolet region. Exact in eps, expanded to eps^0.
use crate::tri6::exact::*;
use crate::tri6::four::Kexp;
use crate::tri6::fpx::{Ctx, C};
use crate::tri6::graphs::*;
use crate::tri6::numer::{Num, Top};
use crate::tri6::real::Hp;
use std::collections::BTreeMap;
type Cc = C<6>;
pub const NO: usize = 5;
/// power series in eps, NO orders
#[derive(Clone, Debug)]
pub struct Sr(pub [Cc; NO]);
impl Sr {
    pub fn zero() -> Self { Sr([Cc::ZERO; NO]) } pub fn one() -> Self { Sr::lin(Hp::one(), Hp::ZERO) }
    pub fn lin(a: Hp, b: Hp) -> Self { let mut r = Sr::zero(); r.0[0] = Cc::real(a); r.0[1] = Cc::real(b); r }
    pub fn mul(&self, o: &Sr) -> Sr { let mut r = Sr::zero(); for i in 0..NO { for j in 0..NO - i { r.0[i + j] += self.0[i] * o.0[j]; } } r }
    pub fn add(&self, o: &Sr) -> Sr { Sr(std::array::from_fn(|i| self.0[i] + o.0[i])) }
    pub fn scale(&self, k: &Hp) -> Sr { Sr(self.0.map(|x| x.scale(k))) }
    pub fn inv(&self) -> Sr { let i0 = self.0[0].recip(); let mut r = Sr::zero(); r.0[0] = i0; for n in 1..NO { let mut s = Cc::ZERO; for j in 1..=n { s += self.0[j] * r.0[n - j]; } r.0[n] = -(s * i0); } r }
    /// exp of a series without constant term
    pub fn exp0(&self) -> Sr { let mut r = Sr::one(); let mut t = Sr::one(); for k in 1..NO { t = t.mul(self).scale(&Hp::one().div_u64(k as u64)); r = r.add(&t); } r }
    pub fn es(x: &Es) -> Sr { let mut r = Sr::zero(); for i in 0..NO.min(MO) { r.0[i] = Cc::real(Hp::from_rat(&x.0[i])); } r }
}
pub struct Gam { z: [Hp; 5], pub cx: &'static Ctx<6> }
impl Gam {
    pub fn new() -> Self { let cx = Ctx::<6>::get(); let p2 = cx.pi * cx.pi; // Apery series, with the binomial factor updated recursively.
        let mut z3 = Hp::ZERO;
        let mut b = Hp::one();
        for k in 1..=204u64 {
            b = b.mul_u64(k).div_u64(2*(2*k-1));
            let v = b.div_u64(k*k*k);
            z3 += if k%2==1 { v } else { -v };
        }
        let z3 = z3.mul_u64(5).mul_2exp(-1); Gam { z: [Hp::ZERO, Hp::ZERO, p2.div_u64(6), z3, (p2 * p2).div_u64(90)], cx } }
    /// Gamma(1 + a eps) exp(gamma a eps)
    pub fn g1(&self, a: i64) -> Sr { let mut l = Sr::zero(); for k in 2..NO { let t = self.z[k].mul_i64((-a).pow(k as u32)).div_u64(k as u64); l.0[k] = Cc::real(t); } l.exp0() }
    /// Gamma(n + a eps) exp(gamma a eps), n >= 1; for n = 0 the result is multiplied by (a eps)
    pub fn gn(&self, n: i64, a: i64) -> Sr { let mut r = self.g1(a); for j in 1..n { r = r.mul(&Sr::lin(Hp::from_i64(j), Hp::from_i64(a))); } r }
    /// B(n + a eps, m + b eps), n, m >= 1
    pub fn beta(&self, n: i64, a: i64, m: i64, b: i64) -> Sr { self.gn(n, a).mul(&self.gn(m, b)).mul(&self.gn(n + m, a + b).inv()) }
    /// (-s - i0)^(-k eps)
    pub fn ms(&self, s: &Hp, k: i64) -> Sr { let mut l = Sr::zero(); l.0[1] = C { re: self.cx.ln(s), im: -self.cx.pi }.scale(&Hp::from_i64(-k)); l.exp0() }
}
/// d = 4 - 2 eps to the power n
fn dpow(n: u8) -> Sr { let mut r = Sr::one(); for _ in 0..n { r = r.mul(&Sr::lin(Hp::from_i64(4), Hp::from_i64(-2))); } r }
/// weights of int_0^1 db (1-b)^(1-eps) b^i (1-b)^j
fn wij(i: u8, j: u8) -> Sr { let f = |n: i64| Sr::lin(Hp::from_i64(n), -Hp::one()); if i == 0 { f(2 + j as i64).inv() } else { f(2).mul(&f(3)).inv() } }
/// average of a monomial of degree 4 in K over the directions, unit (K^2)^2
fn average(e: &[u8; 5], ev: &Event) -> Sr { let g: Vec<Vec<Q>> = ev.gram.iter().map(|r| r.to_vec()).collect(); let mut n: Vec<u8> = e[1..].to_vec(); let t: u8 = n.iter().sum(); if t % 2 == 1 { return Sr::zero(); } let w = Hp::from_rat(&wick(&mut n, &g)); let mut r = Sr::one().scale(&w);
    for l in 0..t / 2 { r = r.mul(&Sr::lin(Hp::from_i64(4 + 2 * l as i64), Hp::from_i64(-2)).inv()); } r }
/// lambda: coefficient of (K^2)^2 at large K: (power of b, power of 1-b, power of y, shift) -> series; at_zero: numerators at eps = 0, only the average depends on eps
fn lambda(n: &Num, ev: &Event, at_zero: bool) -> BTreeMap<(u8, u8, u8), Sr> { let mut o: BTreeMap<(u8, u8, u8), Sr> = BTreeMap::new(); let mut put = |k, s: Sr| { let e = o.entry(k).or_insert_with(Sr::zero); *e = e.add(&s); };
    let cut = |s: Sr| if at_zero { let mut r = Sr::zero(); r.0[0] = s.0[0]; r } else { s };
    for ((part, b, c, dp, e), q) in n { let deg = 2 * e[0] + e[1..].iter().sum::<u8>(); assert!(deg + 2 * part <= 4); if deg + 2 * part != 4 { continue; } let v = cut(dpow(*dp)).mul(&average(e, ev)).scale(&Hp::from_rat(q)); let f = |n: i64| cut(Sr::lin(Hp::from_i64(n), -Hp::one()).inv());
        if *part == 0 { put((*b, *c, *c), v.scale(&-Hp::one())); } else { let v = v.scale(&Hp::one().mul_2exp(-1)); if *b == 0 { put((0, 2 + c, *c), v.mul(&f(2 + *c as i64))); } else { put((0, 2, *c), v.mul(&f(2))); put((0, 3, *c), v.mul(&f(3)).scale(&-Hp::one())); } } }
    o }
pub struct Closed { pub lau: [[Cc; 3]; 3], pub a: [[Cc; 3]; 3], pub u: [[Cc; 3]; 3], pub lam: Vec<Vec<((u8, u8, u8), Hp, Hp)>> }
/// everything except the values of the ordinary integrals; aw[graph]: set -> weight in units eps^-1 (the integral brings one more pole)
pub struct Parts { pub aw: Vec<Vec<(u8, Sr)>>, pub u: [[Cc; 3]; 3], pub lam: Vec<Vec<((u8, u8, u8), Hp, Hp)>> }
pub fn parts(ev: &Event, nums: &[Num], tops: &[Top]) -> Parts {
    let (kin, p) = use_event(ev); let g = Gam::new(); let s = Hp::from_rat(&ev.s); let mut aw = vec![]; let mut u = [[Cc::ZERO; 3]; 3]; let mut lam = vec![]; let mut fam = family("F0", &kin, &p);
    for (f, n) in nums.iter().enumerate() {
        // A = 1/2 Gamma(eps) (-s)^-eps sum w_ij B(j+1-eps, 1-eps) < N2_ij >
        let miss = match tops[f].lines { 15 => None, 11 => Some('A'), _ => Some('B') }; let mut tot: BTreeMap<u8, Sr> = BTreeMap::new(); let com = g.g1(1).mul(&g.ms(&s, 1)).scale(&Hp::one().mul_2exp(-1));
        for (i, j) in [(0u8, 0u8), (0, 1), (1, 0)] { let mut po = Poly::default(); for ((part, b, c, dp, e), q) in n { if *part != 1 || (*b, *c) != (i, j) { continue; } let mut es = Es::cst(q.clone()); for _ in 0..*dp { es = es.lin(&qi(4), &qi(-2)); } /* the family has k -> -k */ if e[1..].iter().sum::<u8>() % 2 == 1 { es = es.neg(); } po.add_term([e[0], 0, e[1], e[2], e[3], e[4]], &es); }
            if po.0.is_empty() { continue; } if let Some(l) = miss { let ip = inv_prop(&kin, l); let mut o = Poly::default(); for (m, c) in &po.0 { for (m2, x) in &ip.0 { let mut t = *m; for v in 0..NV { t[v] += m2[v]; } o.add_term(t, &c.scale(&(x * &qi(-1)))); } } po = o; }
            let w = wij(i, j).mul(&g.beta(j as i64 + 1, -1, 1, -1)).mul(&com);
            for (mask, c) in &fam.reduce(&po) { let mut x = w.mul(&Sr::es(c)); if mask.count_ones() % 2 == 1 { x = x.scale(&-Hp::one()); } let e = tot.entry(*mask as u8).or_insert_with(Sr::zero); *e = e.add(&x); } }
        aw.push(tot.into_iter().collect());
        // U = Gamma(2 eps)/(1-eps) (-s)^(-2 eps) sum lambda int b^(i-1+eps) (1-b)^(j-eps) y^l (y(1-y))^(-2 eps)
        if miss.is_some() { let mut t = Sr::zero(); for ((i, j, l), c) in lambda(n, ev, false) { let by = g.beta(l as i64 + 1, -2, 1, -2); let bb = if i == 0 { g.gn(1, 1).mul(&g.gn(j as i64 + 1, -1)).mul(&g.gn(j as i64 + 1, 0).inv()) } else { let x = g.beta(i as i64, 1, j as i64 + 1, -1); let mut r = Sr::zero(); for o in 1..NO { r.0[o] = x.0[o - 1]; } r }; t = t.add(&c.mul(&by).mul(&bb)); }
            let t = t.mul(&g.g1(2)).mul(&Sr::lin(Hp::one(), -Hp::one()).inv()).mul(&g.ms(&s, 2)).scale(&Hp::one().mul_2exp(-1)); for o in 0..3 { u[f][o] = t.0[o]; }
            lam.push(lambda(n, ev, true).into_iter().map(|(k, c)| (k, c.0[0].re, c.0[1].re)).collect()); } else { lam.push(vec![]); }
    }
    Parts { aw, u, lam }
}
impl Parts { pub fn eval(&self, k: &Kexp) -> Closed { let mut a = [[Cc::ZERO; 3]; 3]; for f in 0..3 { for (m, w) in &self.aw[f] { let t = &k.d4[*m as usize]; for o in 0..3 { for i in 0..=o { a[f][o] += w.0[i] * t[o - i]; } } } }
    Closed { lau: std::array::from_fn(|f| std::array::from_fn(|o| a[f][o] + self.u[f][o])), a, u: self.u, lam: self.lam.clone() } } }
