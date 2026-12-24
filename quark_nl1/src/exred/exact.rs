//! Exact reduction of one-loop numerators to scalar integrals with unit powers.
//! Everything is a rational number; the regulator dependence is an exact Taylor series in eps
//! truncated after eps^(MO-1). All divisors are (a/2 - eps) with a a positive integer or Gram determinants,
//! so no coefficient ever has a pole.
use crate::exred::fl::*;
use numerica::domains::integer::Integer;
use numerica::domains::rational::Rational;
use std::collections::BTreeMap;
use std::str::FromStr;

pub const MO: usize = 5; // eps^0 .. eps^4
pub type Q = Rational;
pub fn q(a: i64, b: i64) -> Q { Rational::from((a, b)) }
pub fn qi(a: i64) -> Q { Rational::from(a) }
pub fn parse_q(s: &str) -> Q {
    let (a, b) = s.split_once('/').unwrap_or((s, "1"));
    let n = Rational::from(Integer::from_str(a).unwrap()); let d = Rational::from(Integer::from_str(b).unwrap());
    &n / &d
}
thread_local! { static JIT: std::cell::Cell<u64> = const { std::cell::Cell::new(0) }; }
/// from now on every rational number that is no integer gets another last bit when it becomes a float (0: off). For the second path only.
pub fn jitter(seed: u64) { JIT.with(|j| j.set(seed)); }
fn shake<const N: usize>(r: Fl<N>) -> Fl<N> { JIT.with(|j| { let mut z = j.get(); if z == 0 { return r; } z ^= z << 13; z ^= z >> 7; z ^= z << 17; j.set(z); let u = r.shl(1 - 64 * N as i64); if z >> 40 & 1 == 0 { r + u } else { r - u } }) }
pub fn q_to_fl<const N: usize>(x: &Q) -> Fl<N> { let r = q_to_fl_plain(x); if x.is_integer() { r } else { shake(r) } }
pub fn q_to_fl_plain<const N: usize>(x: &Q) -> Fl<N> {
    if x.is_zero() { return Fl::ZERO; }
    let conv = |i: &Integer| -> Fl<N> {
        let base = Integer::from(1u64 << 62); let mut v = i.abs(); let mut l: Vec<i64> = vec![];
        while !v.is_zero() { let (a, b) = v.quot_rem(&base); l.push(b.to_i64().unwrap()); v = a; }
        let mut r = Fl::<N>::ZERO; let k = l.len(); let lo = k.saturating_sub(N + 3);
        for j in (lo..k).rev() { r = r + Fl::from_i64(l[j]).shl(62 * j as i64); }
        if i.is_negative() { -r } else { r }
    };
    conv(&x.numerator()) / conv(&x.denominator())
}

/// truncated eps series with rational coefficients
#[derive(Clone, Debug, PartialEq)]
pub struct Es(pub [Q; MO]);
impl Es {
    pub fn zero() -> Self { Es(std::array::from_fn(|_| Q::zero())) }
    pub fn cst(x: Q) -> Self { let mut r = Self::zero(); r.0[0] = x; r }
    pub fn is_zero(&self) -> bool { self.0.iter().all(|x| x.is_zero()) }
    pub fn add(&mut self, o: &Es) { for i in 0..MO { if !o.0[i].is_zero() { self.0[i] += &o.0[i]; } } }
    pub fn scale(&self, k: &Q) -> Es { Es(std::array::from_fn(|i| if self.0[i].is_zero() { Q::zero() } else { &self.0[i] * k })) }
    pub fn mul(&self, o: &Es) -> Es { let mut r = Es::zero(); for i in 0..MO { if self.0[i].is_zero() { continue; } for j in 0..MO - i { if o.0[j].is_zero() { continue; } let t = &self.0[i] * &o.0[j]; r.0[i + j] += &t; } } r }
    /// times (a + b eps)
    pub fn lin(&self, a: &Q, b: &Q) -> Es { let mut r = self.scale(a); for i in 1..MO { let t = &self.0[i - 1] * b; r.0[i] += &t; } r }
    /// divided by (a + b eps), a != 0
    pub fn divlin(&self, a: &Q, b: &Q) -> Es { assert!(!a.is_zero()); let mut r = Es::zero(); for i in 0..MO { let mut v = self.0[i].clone(); if i > 0 { let t = &r.0[i - 1] * b; v -= &t; } r.0[i] = &v / a; } r }
}

pub const NV: usize = 6;
pub type Mono = [u8; NV];
/// polynomial in up to NV variables with Es coefficients
#[derive(Clone, Debug, Default)]
pub struct Poly(pub BTreeMap<Mono, Es>);
impl Poly {
    pub fn add_term(&mut self, m: Mono, c: &Es) { if c.is_zero() { return; } let e = self.0.entry(m).or_insert_with(Es::zero); e.add(c); if e.is_zero() { self.0.remove(&m); } }
    pub fn add(&mut self, o: &Poly) { for (m, c) in &o.0 { self.add_term(*m, c); } }
    pub fn scale(&self, k: &Q) -> Poly { Poly(self.0.iter().map(|(m, c)| (*m, c.scale(k))).filter(|x| !x.1.is_zero()).collect()) }
}
/// polynomial with plain rational coefficients
#[derive(Clone, Debug, Default)]
pub struct Rp(pub BTreeMap<Mono, Q>);
impl Rp {
    pub fn cst(x: Q) -> Self { let mut r = Rp::default(); r.add_term([0; NV], &x); r }
    pub fn var(i: usize) -> Self { let mut m = [0; NV]; m[i] = 1; let mut r = Rp::default(); r.add_term(m, &qi(1)); r }
    pub fn add_term(&mut self, m: Mono, c: &Q) { if c.is_zero() { return; } let e = self.0.entry(m).or_insert_with(Q::zero); *e += c; if e.is_zero() { self.0.remove(&m); } }
    pub fn add(mut self, o: &Rp) -> Self { for (m, c) in &o.0 { self.add_term(*m, c); } self }
    pub fn scale(&self, k: &Q) -> Rp { if k.is_zero() { return Rp::default(); } Rp(self.0.iter().map(|(m, c)| (*m, c * k)).collect()) }
    pub fn mul(&self, o: &Rp) -> Rp { let mut r = Rp::default(); for (a, x) in &self.0 { for (b, y) in &o.0 { let mut m = *a; for i in 0..NV { m[i] += b[i]; } r.add_term(m, &(x * y)); } } r }
    pub fn pow(&self, n: u8) -> Rp { let mut r = Rp::cst(qi(1)); for _ in 0..n { r = r.mul(self); } r }
}

pub type V4 = [Q; 4];
thread_local! { static METRIC: std::cell::RefCell<Option<[[Q; 4]; 4]>> = const { std::cell::RefCell::new(None) }; }
/// None: components with metric +--- ; Some(G): vectors are coefficients in a basis with Gram matrix G
pub fn set_metric(g: Option<[[Q; 4]; 4]>) { METRIC.with(|m| *m.borrow_mut() = g); }
pub fn dot(a: &V4, b: &V4) -> Q { METRIC.with(|m| match &*m.borrow() {
    None => { let mut r = &a[0] * &b[0]; for i in 1..4 { let t = &a[i] * &b[i]; r -= &t; } r }
    Some(g) => { let mut r = Q::zero(); for i in 0..4 { if a[i].is_zero() { continue; } for j in 0..4 { if b[j].is_zero() || g[i][j].is_zero() { continue; } let t = &(&a[i] * &b[j]) * &g[i][j]; r += &t; } } r } }) }
pub fn vadd(a: &V4, b: &V4, k: &Q) -> V4 { std::array::from_fn(|i| { let t = &b[i] * k; &a[i] + &t }) }
pub fn vzero() -> V4 { std::array::from_fn(|_| Q::zero()) }

pub fn inverse(a: &Vec<Vec<Q>>) -> Vec<Vec<Q>> {
    let n = a.len(); let mut m: Vec<Vec<Q>> = a.iter().enumerate().map(|(i, r)| { let mut r = r.clone(); for j in 0..n { r.push(qi((i == j) as i64)); } r }).collect();
    for c in 0..n {
        let p = (c..n).find(|&r| !m[r][c].is_zero()).expect("singular Gram matrix"); m.swap(c, p);
        let iv = m[c][c].inv(); for x in m[c].iter_mut() { *x = &*x * &iv; }
        for r in 0..n { if r == c || m[r][c].is_zero() { continue; } let f = m[r][c].clone(); for k in 0..2 * n { let t = &m[c][k] * &f; m[r][k] -= &t; } }
    }
    m.into_iter().map(|r| r[n..].to_vec()).collect()
}

#[derive(Clone, Debug)]
pub struct Line { pub name: char, pub r: V4, pub m2: Q }

/// Sum over complete pairings of prod (v_i.v_j) for vectors with multiplicities n
pub fn wick(n: &mut Vec<u8>, g: &Vec<Vec<Q>>) -> Q {
    let f = match n.iter().position(|&x| x > 0) { None => return qi(1), Some(f) => f };
    n[f] -= 1; let mut s = Q::zero();
    for j in f..n.len() { if n[j] == 0 || g[f][j].is_zero() { continue; } let mult = n[j] as i64; n[j] -= 1; let w = wick(n, g); n[j] += 1; let t = &(&w * &g[f][j]) * &qi(mult); s += &t; }
    n[f] += 1; s
}

/// scalar coefficients: subset mask of the family lines -> eps series
pub type Coeffs = BTreeMap<u8, Es>;

pub struct Family {
    pub name: String, pub lines: Vec<Line>, pub vecs: [V4; 4],
    red: BTreeMap<(u8, [u8; 4]), Vec<([u8; 4], Es)>>,
}
impl Family {
    pub fn new(name: &str, lines: Vec<Line>, vecs: [V4; 4]) -> Self { Family { name: name.into(), lines, vecs, red: BTreeMap::new() } }

    /// geometry of a subset L: base line, k'.q_b as polynomials in D (variables 0..3), K'=k'_perp^2
    fn geom(&self, l: &[usize]) -> (usize, Vec<V4>, Vec<Vec<Q>>, Vec<Rp>, Rp) {
        let a = l[0]; let la = &self.lines[a];
        let qs: Vec<V4> = l[1..].iter().map(|&b| vadd(&self.lines[b].r, &la.r, &qi(-1))).collect();
        let g: Vec<Vec<Q>> = qs.iter().map(|x| qs.iter().map(|y| dot(x, y)).collect()).collect();
        let gi = if qs.is_empty() { vec![] } else { inverse(&g) };
        let kq: Vec<Rp> = l[1..].iter().enumerate().map(|(i, &b)| {
            let c = &(&self.lines[b].m2 - &la.m2) - &g[i][i];
            Rp::var(b).add(&Rp::var(a).scale(&qi(-1))).add(&Rp::cst(c)).scale(&q(1, 2)) }).collect();
        let mut kp = Rp::var(a).add(&Rp::cst(la.m2.clone()));
        for i in 0..qs.len() { for j in 0..qs.len() { kp = kp.add(&kq[i].mul(&kq[j]).scale(&(&gi[i][j] * &qi(-1)))); } }
        (a, qs, gi, kq, kp)
    }

    /// First step: polynomial in kk, kt2, kp1..kp4 over the full box -> polynomial in the four inverse propagators.
    pub fn box_step(&self, num: &Poly) -> Poly {
        let l = [0usize, 1, 2, 3]; let (a, qs, gi, kq, kp) = self.geom(&l);
        let ra = &self.lines[a].r; assert!(ra.iter().all(|x| x.is_zero()) && self.lines[a].m2.is_zero(), "first line must be massless and unshifted");
        // p_i = sum beta q + sigma_i v
        let mut v = vzero(); let mut par = vec![]; let mut perp = vec![];
        for p in &self.vecs {
            let pq: Vec<Q> = qs.iter().map(|x| dot(x, p)).collect(); let mut w = p.clone(); let mut poly = Rp::default();
            for i in 0..3 { let mut b = Q::zero(); for j in 0..3 { let t = &gi[i][j] * &pq[j]; b += &t; } w = vadd(&w, &qs[i], &(&b * &qi(-1))); poly = poly.add(&kq[i].scale(&b)); }
            if v.iter().all(|x| x.is_zero()) { v = w.clone(); } par.push(poly); perp.push(w);
        }
        assert!(!v.iter().all(|x| x.is_zero()), "no transverse direction"); let w2 = dot(&v, &v); assert!(w2.is_negative());
        const Y: usize = 4; const T: usize = 5;
        let mut sub: Vec<Rp> = vec![Rp::var(a), Rp::var(T)]; // kk = D_G, kt2
        for i in 0..4 { let j = (0..4).find(|&j| !v[j].is_zero()).unwrap(); let s = &perp[i][j] / &v[j]; assert!((0..4).all(|c| perp[i][c] == &v[c] * &s), "transverse part not one-dimensional"); sub.push(par[i].clone().add(&Rp::var(Y).scale(&s))); }
        let mut maxd = [0u8; 6]; for m in num.0.keys() { for i in 0..6 { maxd[i] = maxd[i].max(m[i]); } }
        let pw: Vec<Vec<Rp>> = (0..6).map(|i| { let mut t = vec![Rp::cst(qi(1))]; for _ in 0..maxd[i] { let n = t.last().unwrap().mul(&sub[i]); t.push(n); } t }).collect();
        let mut full = Poly::default();
        for (m, c) in &num.0 { let mut t = Rp::cst(qi(1)); for i in 0..6 { if m[i] > 0 { t = t.mul(&pw[i][m[i] as usize]); } } for (mm, x) in &t.0 { full.add_term(*mm, &c.scale(x)); } }
        // average over the (1-2 eps)-dimensional transverse space
        let mut out = Poly::default(); let mut kpow = vec![Rp::cst(qi(1))]; let mut avg: BTreeMap<(u8, u8), Es> = BTreeMap::new();
        for (m, c) in &full.0 {
            let (y, t) = (m[Y], m[T]); if y % 2 == 1 { continue; } let (aa, b) = (y / 2, t); let n = (aa + b) as usize;
            while kpow.len() <= n { let x = kpow.last().unwrap().mul(&kp); kpow.push(x); }
            let f = avg.entry((aa, b)).or_insert_with(|| {
                let mut f = Es::cst(w2.pow(aa as u64)); for i in 0..aa { f = f.scale(&q(2 * i as i64 + 1, 2)); } for i in 0..b { f = f.lin(&qi(i as i64), &qi(-1)); }
                for i in 0..n { f = f.divlin(&q(2 * i as i64 + 1, 2), &qi(-1)); } f });
            let cf = c.mul(f); if cf.is_zero() { continue; }
            for (mk, x) in &kpow[n].0 { let mut mm = *mk; for i in 0..4 { mm[i] += m[i]; } out.add_term(mm, &cf.scale(x)); }
        }
        out
    }

    /// monomial in lines outside L, sitting on the integral L -> polynomial in the lines of L
    fn outside(&mut self, mask: u8, mono: [u8; 4]) -> Vec<([u8; 4], Es)> {
        if let Some(r) = self.red.get(&(mask, mono)) { return r.clone(); }
        let l: Vec<usize> = (0..4).filter(|i| mask >> i & 1 == 1).collect(); let outs: Vec<usize> = (0..4).filter(|i| mask >> i & 1 == 0).collect();
        let (a, qs, gi, kq, kp) = self.geom(&l); let la = self.lines[a].clone(); let dperp = 4 - (l.len() as i64 - 1); // minus 2 eps
        let mut ws = vec![]; let mut sub: Vec<Rp> = vec![];
        for (oi, &j) in outs.iter().enumerate() {
            let qj = vadd(&self.lines[j].r, &la.r, &qi(-1)); let pq: Vec<Q> = qs.iter().map(|x| dot(x, &qj)).collect(); let mut w = qj.clone();
            let mut p = Rp::var(a).add(&Rp::cst(&(&la.m2 + &dot(&qj, &qj)) - &self.lines[j].m2));
            for i in 0..qs.len() { let mut b = Q::zero(); for k in 0..qs.len() { let t = &gi[i][k] * &pq[k]; b += &t; } w = vadd(&w, &qs[i], &(&b * &qi(-1))); p = p.add(&kq[i].scale(&(&b * &qi(2)))); }
            // transverse scalar products k'.w_j as fresh variables stored in slot of the outside line
            p = p.add(&Rp::var(outs[oi]).scale(&qi(2))); sub.push(p); ws.push(w);
        }
        let g: Vec<Vec<Q>> = ws.iter().map(|x| ws.iter().map(|y| dot(x, y)).collect()).collect();
        let mut t = Rp::cst(qi(1)); for (oi, &j) in outs.iter().enumerate() { t = t.mul(&sub[oi].pow(mono[j])); }
        let mut out = Poly::default(); let mut kpow = vec![Rp::cst(qi(1))];
        for (m, c) in &t.0 {
            let mut n: Vec<u8> = outs.iter().map(|&j| m[j]).collect(); let tot: u8 = n.iter().sum(); if tot % 2 == 1 { continue; } let h = (tot / 2) as usize;
            let w = wick(&mut n, &g); if w.is_zero() { continue; }
            let mut f = Es::cst(&w * c); for i in 0..h { f = f.divlin(&qi(dperp + 2 * i as i64), &qi(-2)); }
            while kpow.len() <= h { let x = kpow.last().unwrap().mul(&kp); kpow.push(x); }
            for (mk, x) in &kpow[h].0 { let mut mm = *mk; for &i in &l { mm[i] += m[i]; } out.add_term(mm, &f.scale(x)); }
        }
        let r: Vec<([u8; 4], Es)> = out.0.into_iter().map(|(m, c)| ([m[0], m[1], m[2], m[3]], c)).collect();
        self.red.insert((mask, mono), r.clone()); r
    }

    /// polynomial in the four inverse propagators over the box -> scalar coefficients
    pub fn cancel(&mut self, p: Poly) -> Coeffs {
        let mut st: Vec<Poly> = vec![Poly::default(); 16]; st[15] = p; let mut out = Coeffs::new();
        let mut order: Vec<u8> = (1..16).collect(); order.sort_by_key(|m| std::cmp::Reverse(m.count_ones()));
        for mask in order {
            let cur = std::mem::take(&mut st[mask as usize]); let mut inside = Poly::default();
            for (m, c) in &cur.0 {
                if (0..4).any(|i| mask >> i & 1 == 1 && m[i] > 0) { inside.add_term(*m, c); continue; }
                let o = [m[0], m[1], m[2], m[3]];
                for (mm, x) in self.outside(mask, o) { inside.add_term([mm[0], mm[1], mm[2], mm[3], 0, 0], &x.mul(c)); }
            }
            for (m, c) in &inside.0 {
                match (0..4).find(|&i| mask >> i & 1 == 1 && m[i] > 0) {
                    None => { assert!(m.iter().all(|&x| x == 0)); out.entry(mask).or_insert_with(Es::zero).add(c); }
                    Some(i) => { let nm = mask & !(1 << i); if nm != 0 { let mut mm = *m; mm[i] -= 1; st[nm as usize].add_term(mm, c); } }
                }
            }
        }
        // massless tadpoles vanish
        for i in 0..4 { if self.lines[i].m2.is_zero() { out.remove(&(1 << i)); } }
        out.retain(|_, c| !c.is_zero()); out
    }
    pub fn reduce(&mut self, num: &Poly) -> Coeffs { let p = self.box_step(num); self.cancel(p) }

}

pub struct Kin { pub s: Q, pub t: Q, pub h: Q, pub p: Q, pub r: Q, pub lines: BTreeMap<char, Line> }
/// s=(p1+p2)^2, t=(p3+p4)^2, h=p5^2, p=(p3+p5)^2-1, r=(p4+p5)^2-1
pub fn kinematics(p: &[V4; 4]) -> Kin {
    let one = qi(1); let m1 = qi(-1); let qq = vadd(&p[0], &p[1], &one);
    assert!(dot(&p[0], &p[0]).is_zero() && dot(&p[1], &p[1]).is_zero() && dot(&p[2], &p[2]).is_one() && dot(&p[3], &p[3]).is_one(), "mass shell");
    let p5 = vadd(&vadd(&qq, &p[2], &m1), &p[3], &m1); let h = dot(&p5, &p5); let mh = crate::masses::h(); let mh = q(mh.0, mh.1); assert!(h == &mh * &mh, "Higgs mass");
    let p34 = vadd(&p[2], &p[3], &one); let p35 = vadd(&p[2], &p5, &one); let p45 = vadd(&p[3], &p5, &one);
    let neg = |v: &V4| vadd(&vzero(), v, &m1);
    let mut lines = BTreeMap::new(); let mut put = |n: char, r: V4, m: i64| { lines.insert(n, Line { name: n, r, m2: qi(m) }); };
    put('G', vzero(), 0); put('Q', qq.clone(), 0); put('A', p[2].clone(), 1); put('B', vadd(&qq, &p[3], &m1), 1); put('C', neg(&p[3]), 1); put('D', vadd(&p[2], &qq, &m1), 1);
    Kin { s: dot(&qq, &qq), t: dot(&p34, &p34), h, p: &dot(&p35, &p35) - &one, r: &dot(&p45, &p45) - &one, lines }
}
pub fn family_lines(name: &str) -> &'static str { match name { "F0" => "GQAB", "F3" => "GABC", "F4" => "GADC", _ => panic!("family") } }
pub fn family(name: &str, k: &Kin, vecs: &[V4; 4]) -> Family { Family::new(name, family_lines(name).chars().map(|c| k.lines[&c].clone()).collect(), vecs.clone()) }
pub fn mask_name(fam: &str, mask: u8) -> String { let mut v: Vec<char> = family_lines(fam).chars().enumerate().filter(|(i, _)| mask >> i & 1 == 1).map(|x| x.1).collect(); v.sort_by_key(|c| "GQABCD".find(*c)); v.into_iter().collect() }
