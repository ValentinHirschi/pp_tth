//! Exact arithmetic: polynomials over Q in the transcendental basis (pi, zeta3, zeta5, ...), truncated Laurent
//! series in eps with such coefficients (XSer) and with rational coefficients (RSer), rational functions of D.
use crate::num::*;
use std::collections::BTreeMap;
use std::str::FromStr;
use symbolica::domains::float::Float;
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;

/// variables: 0 = pi, k >= 1: zeta(2k+1)
pub const NV: usize = 9;
pub type Mono = [u8; NV];
pub const BIG: i32 = 1 << 20; // "exact" (untruncated) hi for polynomials

pub fn q(n: i64, d: i64) -> Rational {
    Rational::new(Integer::from(n), Integer::from(d))
}
pub fn qparse(s: &str) -> Rational {
    let s = s.trim();
    match s.split_once('/') {
        Some((a, b)) => Rational::new(Integer::from_str(a).unwrap(), Integer::from_str(b).unwrap()),
        None => Rational::new(Integer::from_str(s).unwrap(), Integer::from(1i64)),
    }
}

#[derive(Clone, Debug, PartialEq, Default)]
pub struct T(pub BTreeMap<Mono, Rational>);
impl T {
    pub fn zero() -> T {
        T(BTreeMap::new())
    }
    pub fn rat(r: Rational) -> T {
        let mut m = BTreeMap::new();
        if !r.is_zero() {
            m.insert([0u8; NV], r);
        }
        T(m)
    }
    pub fn mono(r: Rational, m: Mono) -> T {
        let mut x = BTreeMap::new();
        if !r.is_zero() {
            x.insert(m, r);
        }
        T(x)
    }
    pub fn is_zero(&self) -> bool {
        self.0.is_empty()
    }
    pub fn as_rational(&self) -> Option<Rational> {
        if self.0.is_empty() {
            return Some(q(0, 1));
        }
        if self.0.len() == 1 {
            if let Some(r) = self.0.get(&[0u8; NV]) {
                return Some(r.clone());
            }
        }
        None
    }
    pub fn add_assign(&mut self, o: &T) {
        for (m, r) in &o.0 {
            let e = self.0.entry(*m).or_insert_with(|| q(0, 1));
            *e += r;
            if e.is_zero() {
                self.0.remove(m);
            }
        }
    }
    pub fn add(&self, o: &T) -> T {
        let mut x = self.clone();
        x.add_assign(o);
        x
    }
    pub fn neg(&self) -> T {
        T(self.0.iter().map(|(m, r)| (*m, -r.clone())).collect())
    }
    pub fn scale(&self, s: &Rational) -> T {
        if s.is_zero() {
            return T::zero();
        }
        T(self.0.iter().map(|(m, r)| (*m, r * s)).collect())
    }
    pub fn mul(&self, o: &T) -> T {
        let mut out = T::zero();
        for (m1, r1) in &self.0 {
            for (m2, r2) in &o.0 {
                let mut m = [0u8; NV];
                for k in 0..NV {
                    m[k] = m1[k] + m2[k];
                }
                let e = out.0.entry(m).or_insert_with(|| q(0, 1));
                *e += &(r1 * r2);
            }
        }
        out.0.retain(|_, r| !r.is_zero());
        out
    }
    pub fn eval(&self, vals: &[Float]) -> Float {
        let mut s = fzero();
        for (m, r) in &self.0 {
            let mut t = fq(r);
            for k in 0..NV {
                for _ in 0..m[k] {
                    t = t * &vals[k];
                }
            }
            s = s + &t;
        }
        s
    }
}

/// truncated Laurent series sum_{k=lo}^{hi} c_k eps^k with exact T coefficients
#[derive(Clone, Debug)]
pub struct XSer {
    pub lo: i32,
    pub hi: i32,
    pub c: BTreeMap<i32, T>,
}
impl XSer {
    pub fn new(lo: i32, hi: i32) -> XSer {
        XSer { lo, hi, c: BTreeMap::new() }
    }
    pub fn constant(t: T) -> XSer {
        let mut x = XSer::new(0, BIG);
        if !t.is_zero() {
            x.c.insert(0, t);
        }
        x
    }
    pub fn get(&self, k: i32) -> T {
        assert!(k <= self.hi, "XSer read beyond truncation: {k} > {}", self.hi);
        self.c.get(&k).cloned().unwrap_or_default()
    }
    pub fn set(&mut self, k: i32, t: T) {
        if t.is_zero() {
            self.c.remove(&k);
        } else {
            self.c.insert(k, t);
        }
    }
    pub fn lowest_nonzero(&self) -> Option<i32> {
        self.c.keys().next().copied()
    }
    pub fn add(&self, o: &XSer) -> XSer {
        let mut x = XSer::new(self.lo.min(o.lo), self.hi.min(o.hi));
        for (k, t) in self.c.iter().chain(o.c.iter()) {
            if *k <= x.hi {
                let mut cur = x.c.remove(k).unwrap_or_default();
                cur.add_assign(t);
                x.set(*k, cur);
            }
        }
        x
    }
    pub fn mul(&self, o: &XSer) -> XSer {
        let hi = (self.lo.saturating_add(o.hi)).min(self.hi.saturating_add(o.lo)).min(BIG);
        let mut x = XSer::new(self.lo + o.lo, hi);
        for (k1, t1) in &self.c {
            for (k2, t2) in &o.c {
                let k = k1 + k2;
                if k > hi {
                    continue;
                }
                let mut cur = x.c.remove(&k).unwrap_or_default();
                cur.add_assign(&t1.mul(t2));
                x.set(k, cur);
            }
        }
        x
    }
    pub fn scale_q(&self, r: &Rational) -> XSer {
        let mut x = XSer::new(self.lo, self.hi);
        for (k, t) in &self.c {
            x.set(*k, t.scale(r));
        }
        x
    }
    pub fn shift(&self, n: i32) -> XSer {
        let mut x = XSer::new(self.lo + n, if self.hi >= BIG { BIG } else { self.hi + n });
        for (k, t) in &self.c {
            x.c.insert(k + n, t.clone());
        }
        x
    }
    /// exp of a series with zero constant and no negative orders, to order hi
    pub fn exp(&self, hi: i32) -> XSer {
        assert!(self.c.keys().all(|k| *k >= 1));
        let h = hi.min(self.hi);
        let mut e: Vec<T> = vec![T::rat(q(1, 1))];
        for n in 1..=h {
            let mut s = T::zero();
            for j in 1..=n {
                if let Some(l) = self.c.get(&j) {
                    s.add_assign(&l.mul(&e[(n - j) as usize]).scale(&q(j as i64, 1)));
                }
            }
            e.push(s.scale(&q(1, n as i64)));
        }
        let mut x = XSer::new(0, h);
        for (k, t) in e.into_iter().enumerate() {
            x.set(k as i32, t);
        }
        x
    }
    /// 1/self; the leading coefficient must be a non-zero rational
    pub fn inverse(&self) -> XSer {
        let lo = self.lowest_nonzero().expect("inverse of zero series");
        let a0 = self.c[&lo].as_rational().expect("leading coefficient not rational");
        assert!(!a0.is_zero());
        let rel = if self.hi >= BIG { 64 } else { self.hi - lo };
        let ia0 = a0.inv();
        // r_k = c_{lo+k}/a0, k >= 1
        let mut inv: Vec<T> = vec![T::rat(q(1, 1))];
        for n in 1..=rel {
            let mut s = T::zero();
            for k in 1..=n {
                if let Some(c) = self.c.get(&(lo + k)) {
                    s.add_assign(&c.scale(&ia0).mul(&inv[(n - k) as usize]));
                }
            }
            inv.push(s.neg());
        }
        let mut x = XSer::new(-lo, -lo + rel);
        for (k, t) in inv.into_iter().enumerate() {
            x.set(-lo + k as i32, t.scale(&ia0));
        }
        x
    }
}

/// rational Laurent series
#[derive(Clone, Debug)]
pub struct RSer {
    pub lo: i32,
    pub hi: i32,
    pub c: BTreeMap<i32, Rational>,
}
impl RSer {
    pub fn new(lo: i32, hi: i32) -> RSer {
        RSer { lo, hi, c: BTreeMap::new() }
    }
    pub fn set(&mut self, k: i32, r: Rational) {
        if r.is_zero() {
            self.c.remove(&k);
        } else {
            self.c.insert(k, r);
        }
    }
    pub fn add(&self, o: &RSer) -> RSer {
        let mut x = RSer::new(self.lo.min(o.lo), self.hi.min(o.hi));
        for (k, r) in self.c.iter().chain(o.c.iter()) {
            if *k <= x.hi {
                let cur = x.c.remove(k).unwrap_or_else(|| q(0, 1)) + r;
                x.set(*k, cur);
            }
        }
        x
    }
    pub fn neg(&self) -> RSer {
        RSer { lo: self.lo, hi: self.hi, c: self.c.iter().map(|(k, r)| (*k, -r.clone())).collect() }
    }
    pub fn times_x(&self, o: &XSer) -> XSer {
        let hi = (self.lo + o.hi).min(self.hi + o.lo);
        let mut x = XSer::new(self.lo + o.lo, hi);
        for (k1, r) in &self.c {
            for (k2, t) in &o.c {
                let k = k1 + k2;
                if k > hi {
                    continue;
                }
                let mut cur = x.c.remove(&k).unwrap_or_default();
                cur.add_assign(&t.scale(r));
                x.set(k, cur);
            }
        }
        x
    }
    pub fn is_zero(&self) -> bool {
        self.c.is_empty()
    }
}

/// polynomial in D (lowest degree first) at D = 4 - 2 eps: exact eps coefficients 0..=depth
pub fn poly_at_d(p: &[Rational], depth: usize) -> Vec<Rational> {
    let mut out = vec![q(0, 1); depth + 1];
    for (k, c) in p.iter().enumerate() {
        if c.is_zero() {
            continue;
        }
        // (4 - 2 eps)^k = sum_j binom(k, j) 4^{k-j} (-2)^j eps^j
        let mut b = Integer::from(1i64);
        for j in 0..=k.min(depth) {
            let term = Rational::from(b.clone()) * &q(4, 1).pow((k - j) as u64) * &q(-2, 1).pow(j as u64);
            out[j] += &(c * &term);
            b = (b * Integer::from((k - j) as i64)) / Integer::from((j + 1) as i64);
        }
    }
    out
}

/// Laurent series of P(D)/Q(D) at D = 4 - 2 eps through absolute order hi
pub fn ratfun_series(p: &[Rational], qd: &[Rational], hi: i32) -> RSer {
    let deg = p.len().max(qd.len()) + (hi.max(0) as usize) + 8;
    let pp = poly_at_d(p, deg);
    let qq = poly_at_d(qd, deg);
    let v = qq.iter().position(|x| !x.is_zero()).expect("zero denominator") as i32;
    let qs: Vec<Rational> = qq[v as usize..].to_vec();
    let need = (hi + v) as usize;
    // power-series inverse of qs to order need
    let a0 = qs[0].inv();
    let mut inv = vec![a0.clone()];
    for n in 1..=need {
        let mut s = q(0, 1);
        for k in 1..=n {
            if k < qs.len() {
                s += &(&qs[k] * &inv[n - k]);
            }
        }
        inv.push(-(s * &a0));
    }
    let mut out = RSer::new(-v, hi);
    for n in 0..=need {
        let mut s = q(0, 1);
        for i in 0..=n {
            if i < pp.len() {
                s += &(&pp[i] * &inv[n - i]);
            }
        }
        out.set(n as i32 - v, s);
    }
    out
}

// ---------------------------------------------------------------- polynomials in D (exact), for Furry
pub fn pmul(a: &[Rational], b: &[Rational]) -> Vec<Rational> {
    let mut out = vec![q(0, 1); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] += &(x * y);
        }
    }
    out
}
pub fn padd(a: &[Rational], b: &[Rational]) -> Vec<Rational> {
    let n = a.len().max(b.len());
    (0..n)
        .map(|i| {
            let x = a.get(i).cloned().unwrap_or_else(|| q(0, 1));
            let y = b.get(i).cloned().unwrap_or_else(|| q(0, 1));
            x + &y
        })
        .collect()
}
pub fn ratfun_equal(f: &(Vec<Rational>, Vec<Rational>), g: &(Vec<Rational>, Vec<Rational>), sign: i64) -> bool {
    let lhs = pmul(&f.0, &g.1);
    let rhs: Vec<Rational> = pmul(&g.0, &f.1).into_iter().map(|x| x * &q(sign, 1)).collect();
    let n = lhs.len().max(rhs.len());
    (0..n).all(|i| {
        let a = lhs.get(i).cloned().unwrap_or_else(|| q(0, 1));
        let b = rhs.get(i).cloned().unwrap_or_else(|| q(0, 1));
        a == b
    })
}

// ---------------------------------------------------------------- zeta values
pub fn bernoulli(n: usize) -> Vec<Rational> {
    let mut b = vec![q(1, 1)];
    for m in 1..=n {
        let mut s = q(0, 1);
        let mut binom = Integer::from(1i64); // C(m+1, k)
        for k in 0..m {
            s += &(Rational::from(binom.clone()) * &b[k]);
            binom = (binom * Integer::from((m + 1 - k) as i64)) / Integer::from((k + 1) as i64);
        }
        b.push(-(s / &q((m + 1) as i64, 1)));
    }
    b
}

/// zeta(k), k >= 2, as an exact T: even k -> rational x pi^k, odd k -> variable
pub fn zeta_t(k: usize, bern: &[Rational]) -> T {
    assert!(k >= 2);
    let mut m = [0u8; NV];
    if k % 2 == 0 {
        // zeta(2n) = (-1)^{n+1} B_{2n} (2 pi)^{2n} / (2 (2n)!)
        let n = k / 2;
        let mut fact = q(1, 1);
        for j in 1..=k {
            fact *= &q(j as i64, 1);
        }
        let sgn = if (n + 1) % 2 == 0 { 1 } else { -1 };
        let r = q(sgn, 1) * &bern[k] * &q(2, 1).pow(k as u64) / &(q(2, 1) * &fact);
        m[0] = k as u8;
        T::mono(r, m)
    } else {
        let idx = (k - 1) / 2;
        assert!(idx < NV, "zeta({k}) beyond the variable basis");
        m[idx] = 1;
        T::mono(q(1, 1), m)
    }
}

/// numerical zeta(k), k >= 2, by Borwein's alternating-series algorithm (eta(k) / (1 - 2^{1-k}))
/// Borwein depth n = ceil(bits * DEPTH_NUM / DEPTH_DEN) + 12 in integers. DEPTH_NUM / DEPTH_DEN = 0.39322 is an upper
/// bound of ln 2 / ln(3 + sqrt 8) = 0.3932160...: see `borwein_depth_ratio_is_conservative` (exact GMP proof).
pub const DEPTH_NUM: i64 = 39322;
pub const DEPTH_DEN: i64 = 100000;
pub fn borwein_depth(bits: u32) -> i64 {
    (bits as i64 * DEPTH_NUM + DEPTH_DEN - 1) / DEPTH_DEN + 12
}
/// exact proof that DEPTH_NUM/DEPTH_DEN >= ln2 / ln(3+sqrt8): with sqrt8 > 2.828427 (2828427^2 < 8 * 10^12),
/// (3 + sqrt8)^DEPTH_NUM > (5828427/10^6)^DEPTH_NUM >= 2^DEPTH_DEN.
pub fn borwein_depth_ratio_is_conservative() -> bool {
    let lower_sqrt8 = Integer::from(2828427i64) * Integer::from(2828427i64) < Integer::from(8_000_000_000_000i64);
    let lhs = Integer::from(5828427i64).pow(DEPTH_NUM as u64);
    let rhs = Integer::from(2i64).pow(DEPTH_DEN as u64) * Integer::from(10i64).pow(6 * DEPTH_NUM as u64);
    lower_sqrt8 && lhs >= rhs
}
pub fn zeta_num(k: u32) -> Float {
    let n = borwein_depth(prec());
    // d_j = n sum_{i=0}^{j} (n+i-1)! 4^i / ((n-i)! (2i)!)
    let mut d = Vec::with_capacity(n as usize + 1);
    let mut acc = q(0, 1);
    // term_i = (n+i-1)! 4^i / ((n-i)! (2i)!); term_0 = (n-1)!/n!  = 1/n
    let mut term = q(1, n);
    for i in 0..=n {
        if i > 0 {
            // term_i / term_{i-1} = (n+i-1) * 4 * (n-i+1) / ((2i)(2i-1))
            term = term * &q((n + i - 1) * 4 * (n - i + 1), (2 * i) * (2 * i - 1));
        }
        acc += &term;
        d.push(acc.clone() * &q(n, 1));
    }
    let dn = fq(&d[n as usize]);
    let mut s = fzero();
    for j in 0..n {
        let num = fq(&d[j as usize]) - &dn;
        let den = fi(j + 1).pow(k as u64);
        let t = num / &den;
        if j % 2 == 0 { s = s + &t } else { s = s - &t }
    }
    let eta = -(s / &dn);
    let f = fi(1) - &(fi(2).pow(1) / &fi(2).pow(k as u64) * &fi(1));
    eta / &f
}

use symbolica::domains::float::FloatLike;
