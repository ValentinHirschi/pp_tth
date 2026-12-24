//! Value with first derivatives to the inputs, complex pairs, and Laurent series that know their last known order.
use crate::assembly::num::*;
use std::collections::BTreeMap;
#[derive(Clone, Debug)]
pub struct V { pub v: Q, pub g: BTreeMap<u16, Q> }
impl V {
    pub fn c(v: Q) -> V { V { v, g: BTreeMap::new() } }
    pub fn add(&self, o: &V) -> V {
        let mut g = self.g.clone();
        for (k, x) in &o.g { let e = g.entry(*k).or_insert_with(zero); *e = &*e + x; }
        V { v: &self.v + &o.v, g }
    }
    pub fn mul(&self, o: &V) -> V {
        let mut g: BTreeMap<u16, Q> = BTreeMap::new();
        if !o.v.is_zero() { for (k, x) in &self.g { g.insert(*k, x * &o.v); } }
        if !self.v.is_zero() { for (k, x) in &o.g { let t = x * &self.v; let e = g.entry(*k).or_insert_with(zero); *e = &*e + &t; } }
        // a derivative is kept (as an exact zero value) only when it is nonzero
        g.retain(|_, x| !x.is_zero());
        V { v: &self.v * &o.v, g }
    }
    pub fn sc(&self, a: &Q) -> V { V { v: &self.v * a, g: if a.is_zero() { BTreeMap::new() } else { self.g.iter().map(|(k, x)| (*k, x * a)).collect() } } }
    pub fn sub(&self, o: &V) -> V { self.add(&o.sc(&qi(-1))) }
    pub fn inv(&self) -> V { let i = self.v.inv(); let m = (&i * &i).neg(); V { v: i, g: self.g.iter().map(|(k, x)| (*k, x * &m)).collect() } }
}
#[derive(Clone, Debug)]
pub struct C { pub re: V, pub im: V }
impl C {
    pub fn new(re: V, im: V) -> C { C { re, im } }
    pub fn c(re: Q, im: Q) -> C { C { re: V::c(re), im: V::c(im) } }
    pub fn r(re: Q) -> C { C::c(re, zero()) }
    pub fn zero() -> C { C::r(zero()) }
    pub fn add(&self, o: &C) -> C { C { re: self.re.add(&o.re), im: self.im.add(&o.im) } }
    pub fn sub(&self, o: &C) -> C { C { re: self.re.sub(&o.re), im: self.im.sub(&o.im) } }
    pub fn mul(&self, o: &C) -> C { C { re: self.re.mul(&o.re).sub(&self.im.mul(&o.im)), im: self.re.mul(&o.im).add(&self.im.mul(&o.re)) } }
    pub fn sc(&self, a: &Q) -> C { C { re: self.re.sc(a), im: self.im.sc(a) } }
    pub fn conj(&self) -> C { C { re: self.re.clone(), im: self.im.sc(&qi(-1)) } }
    pub fn re_part(&self) -> C { C { re: self.re.clone(), im: V::c(zero()) } }
}
/// c[i] is the coefficient of e^(lo+i). hi = Some(k): orders above k are not known. hi = None: exact polynomial.
#[derive(Clone, Debug)]
pub struct Lau { pub lo: i32, pub c: Vec<C>, pub hi: Option<i32> }
impl Lau {
    pub fn known(lo: i32, c: Vec<C>) -> Lau { let hi = Some(lo + c.len() as i32 - 1); Lau { lo, c, hi } }
    pub fn exact(lo: i32, c: Vec<C>) -> Lau { Lau { lo, c, hi: None } }
    pub fn cst(c: C) -> Lau { Lau::exact(0, vec![c]) }
    pub fn at(&self, k: i32) -> Result<C, String> {
        if let Some(h) = self.hi { if k > h { return Err(format!("order e^{k} is missing (known through e^{h})")); } }
        if k < self.lo { return Ok(C::zero()); }
        Ok(self.c.get((k - self.lo) as usize).cloned().unwrap_or_else(C::zero))
    }
    fn top(&self) -> i32 { self.hi.unwrap_or(self.lo + self.c.len() as i32 - 1) }
    pub fn add(&self, o: &Lau) -> Lau {
        let lo = self.lo.min(o.lo);
        let hi = match (self.hi, o.hi) { (None, None) => None, (a, b) => Some(a.unwrap_or(i32::MAX).min(b.unwrap_or(i32::MAX))) };
        let t = hi.unwrap_or(self.top().max(o.top()));
        Lau { lo, c: (lo..=t).map(|k| self.at(k).unwrap().add(&o.at(k).unwrap())).collect(), hi }
    }
    pub fn sc(&self, a: &Q) -> Lau { Lau { lo: self.lo, c: self.c.iter().map(|x| x.sc(a)).collect(), hi: self.hi } }
    pub fn sub(&self, o: &Lau) -> Lau { self.add(&o.sc(&qi(-1))) }
    pub fn mul(&self, o: &Lau) -> Lau {
        let lo = self.lo + o.lo;
        let hi = match (self.hi, o.hi) { (None, None) => None, (Some(a), None) => Some(a + o.lo), (None, Some(b)) => Some(b + self.lo), (Some(a), Some(b)) => Some((a + o.lo).min(b + self.lo)) };
        let t = hi.unwrap_or(self.top() + o.top());
        let c = (lo..=t).map(|k| {
            let mut s = C::zero();
            for i in self.lo..=(k - o.lo).min(self.top()) {
                let (Ok(a), Ok(b)) = (self.at(i), o.at(k - i)) else { panic!("order bookkeeping") };
                s = s.add(&a.mul(&b));
            }
            s }).collect();
        Lau { lo, c, hi }
    }
    pub fn conj(&self) -> Lau { Lau { lo: self.lo, c: self.c.iter().map(|x| x.conj()).collect(), hi: self.hi } }
    pub fn re(&self) -> Lau { Lau { lo: self.lo, c: self.c.iter().map(|x| x.re_part()).collect(), hi: self.hi } }
    /// exp(x e) for complex x, through e^n
    pub fn exp(x: &C, n: i32) -> Lau {
        let mut c = vec![C::r(qi(1))];
        for k in 1..=n { let t = c[k as usize - 1].mul(x).sc(&q(1, k as i64)); c.push(C::c(dy(&t.re.v), dy(&t.im.v))); }
        Lau::known(0, c)
    }
    pub fn shift(&mut self, k: i32, d: &Q) { let i = (k - self.lo) as usize; self.c[i] = self.c[i].add(&C::r(d.clone())); }
}
