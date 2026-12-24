//! Own derivation of the eleven graphs: events, colour, chains, Dirac traces with D symbolic.
//! All vectors are written in the basis p1..p4 with the exact Gram matrix of the event as metric.
use crate::tri6::exact::*;
use std::collections::HashMap;

// ---------------- event ----------------
#[derive(Clone, Debug)]
pub struct Event { pub s: Q, pub t: [Q; 4], pub orient: i64, pub gram: [[Q; 4]; 4] } // t13 t14 t23 t24
pub fn higgs() -> Q { let m = crate::masses::h(); let m = q(m.0, m.1); &m * &m }
pub fn event_from(s: Q, t: [Q; 4], orient: i64) -> Event {
    let o = qi(1); let hf = q(1, 2); let g = |x: &Q| &(&o - x) * &hf; let (a13, a14, a23, a24) = (g(&t[0]), g(&t[1]), g(&t[2]), g(&t[3])); let s2 = &s * &hf;
    // (q-p3-p4)^2 = h : s + 2 + 2 p3.p4 - 2 q.p3 - 2 q.p4 = h
    let sum = &(&(&a13 + &a14) + &a23) + &a24; let a34 = &(&(&higgs() - &s) - &qi(2)) * &hf; let a34 = &a34 + &sum; let z = Q::zero();
    let gram = [[z.clone(), s2.clone(), a13.clone(), a14.clone()], [s2, z.clone(), a23.clone(), a24.clone()], [a13, a23, o.clone(), a34.clone()], [a14, a24, a34, o]];
    Event { s, t, orient, gram }
}
pub fn parse_event(text: &str) -> Event {
    let f: Vec<&str> = text.split_whitespace().collect(); assert!(f.len() == 7 && f[0] == "NL1v1");
    event_from(parse_q(f[1]), std::array::from_fn(|i| parse_q(f[2 + i])), f[6].parse().unwrap())
}
pub fn unit(i: usize) -> V4 { std::array::from_fn(|j| qi((i == j) as i64)) }
/// select the event metric for this thread; momenta are then unit vectors
pub fn use_event(e: &Event) -> (Kin, [V4; 4]) { set_metric(Some(e.gram.clone())); let p: [V4; 4] = std::array::from_fn(unit); (kinematics(&p), p) }

// ---------------- vectors and gamma strings ----------------
/// c k + r ; par: k replaced by its four-dimensional part
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Ve { pub c: i64, pub r: V4, pub par: bool }
pub fn ve(c: i64, r: [i64; 4]) -> Ve { Ve { c, r: r.map(qi), par: false } }
/// polynomial in D with polynomials in kk, kt2, kp1..kp4 as coefficients
#[derive(Clone, Debug, Default)]
pub struct Np(pub Vec<Rp>);
impl Np {
    pub fn from(r: Rp) -> Self { Np(vec![r]) }
    pub fn acc(&mut self, o: &Np, k: &Q) { while self.0.len() < o.0.len() { self.0.push(Rp::default()); } for (i, x) in o.0.iter().enumerate() { for (m, c) in &x.0 { self.0[i].add_term(*m, &(c * k)); } } }
    pub fn mulr(&self, r: &Rp) -> Np { Np(self.0.iter().map(|x| x.mul(r)).collect()) }
    pub fn times_d(&self) -> Np { let mut v = vec![Rp::default()]; v.extend(self.0.iter().cloned()); Np(v) }
    pub fn scale(&self, k: &Q) -> Np { Np(self.0.iter().map(|x| x.scale(k)).collect()) }
}
pub fn dotp(a: &Ve, b: &Ve) -> Rp {
    let mut r = Rp::cst(dot(&a.r, &b.r)); let cc = a.c * b.c; let mut m = [0u8; NV];
    if cc != 0 { m[0] = 1; r.add_term(m, &qi(cc)); if a.par || b.par { r.add_term([0, 1, 0, 0, 0, 0], &qi(-cc)); } }
    for i in 0..4 { let mut c = &b.r[i] * &qi(a.c); c += &(&a.r[i] * &qi(b.c)); let mut m = [0u8; NV]; m[2 + i] = 1; r.add_term(m, &c); } r
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum E { V(u16), A, N }
#[derive(Clone, Debug)]
pub enum F { S(Ve, i64), A, Nu, Mu }
pub struct Tr { vs: Vec<Ve>, dots: HashMap<(u16, u16), Rp>, memo: HashMap<Vec<E>, Np>, pub n4: bool }
impl Tr {
    pub fn new(n4: bool) -> Self { Tr { vs: vec![], dots: HashMap::new(), memo: HashMap::new(), n4 } }
    fn id(&mut self, v: &Ve) -> u16 { if let Some(i) = self.vs.iter().position(|x| x == v) { i as u16 } else { self.vs.push(v.clone()); self.vs.len() as u16 - 1 } }
    fn par(&mut self, i: u16) -> u16 { let mut v = self.vs[i as usize].clone(); if v.c != 0 { v.par = true; } self.id(&v) }
    fn d(&mut self, a: u16, b: u16) -> Rp { let k = (a.min(b), a.max(b)); if let Some(r) = self.dots.get(&k) { return r.clone(); } let r = dotp(&self.vs[k.0 as usize], &self.vs[k.1 as usize]); self.dots.insert(k, r.clone()); r }
    /// trace of a gamma string divided by Tr 1
    pub fn tr(&mut self, s: &[E]) -> Np {
        if s.is_empty() { return Np::from(Rp::cst(qi(1))); } if s.len() % 2 == 1 { return Np::default(); }
        if let Some(r) = self.memo.get(s) { return r.clone(); }
        let mut out = Np::default();
        let idx = if s.contains(&E::A) { Some(E::A) } else if s.contains(&E::N) { Some(E::N) } else { None };
        if let Some(x) = idx {
            let i = s.iter().position(|y| *y == x).unwrap(); let j = s.iter().rposition(|y| *y == x).unwrap(); assert!(i < j);
            let four = x == E::N && self.n4;
            if j == i + 1 { let mut t = s[..i].to_vec(); t.extend_from_slice(&s[j + 1..]); let r = self.tr(&t); if four { out.acc(&r, &qi(4)); } else { out.acc(&r.times_d(), &qi(1)); } }
            else { // g^a X1..Xn g_a = 2 Xn X1..Xn-1 - (g^a X1..Xn-1 g_a) Xn
                let xn = s[j - 1]; let xp = match xn { E::V(v) if four => E::V(self.par(v)), _ => xn }; assert!(!(four && matches!(xn, E::A)));
                let mut t = s[..i].to_vec(); t.push(xp); t.extend_from_slice(&s[i + 1..j - 1]); t.extend_from_slice(&s[j + 1..]); let r = self.tr(&t); out.acc(&r, &qi(2));
                let mut t = s[..j - 1].to_vec(); t.push(x); t.push(xn); t.extend_from_slice(&s[j + 1..]); let r = self.tr(&t); out.acc(&r, &qi(-1));
            }
        } else {
            let id = |e: E| if let E::V(v) = e { v } else { unreachable!() };
            for j in 1..s.len() { let d = self.d(id(s[0]), id(s[j])); if d.0.is_empty() { continue; } let mut t = s[1..j].to_vec(); t.extend_from_slice(&s[j + 1..]); let r = self.tr(&t).mulr(&d); out.acc(&r, &qi(if j % 2 == 1 { 1 } else { -1 })); }
        }
        self.memo.insert(s.to_vec(), out.clone()); out
    }
    /// expand (v+m) factors; mu, nu: replacement of the two open indices
    pub fn chain(&mut self, fs: &[F], mu: &Option<Ve>, nu: &Option<Ve>) -> Np {
        let mut strs: Vec<(Q, Vec<E>)> = vec![(qi(1), vec![])];
        for f in fs {
            let e = match f { F::A => E::A, F::Mu => match mu { Some(v) => E::V(self.id(v)), None => E::N }, F::Nu => match nu { Some(v) => E::V(self.id(v)), None => E::N }, F::S(v, _) => E::V(self.id(v)) };
            let m = if let F::S(_, m) = f { *m } else { 0 }; let mut nx = vec![];
            for (c, s) in strs { if m != 0 { nx.push((&c * &qi(m), s.clone())); } let mut s = s; s.push(e); nx.push((c, s)); } strs = nx;
        }
        let mut o = Np::default(); for (c, s) in strs { let r = self.tr(&s); o.acc(&r, &(&c * &qi(4))); } o
    }
}

// ---------------- the graphs ----------------
#[derive(Clone, Debug)]
pub struct Term { pub c: i64, pub f: Vec<F>, pub nu_vec: Option<Ve> }
#[derive(Clone, Debug)]
pub enum Light { Ed, E4, Vec(Ve, Ve) } // Vec(X for the Born index, Y for the loop index)
/// Tr[(p3+1) Gamma (p4-1) Born0bar] with the light tensor
pub fn trace_terms(tr: &mut Tr, terms: &[Term], light: &Light, k: &Kin) -> Np {
    let pp = F::S(ve(0, [1, 1, 0, -1]), 1); let rr = F::S(ve(0, [-1, -1, 1, 0]), 1); let born = [(k.p.inv(), vec![F::Mu, pp]), (k.r.inv(), vec![rr, F::Mu])]; let mut o = Np::default();
    let mut pairs: Vec<(Q, Option<(Ve, Ve)>)> = vec![];
    match light { Light::Vec(x, y) => pairs.push((qi(1), Some((x.clone(), y.clone())))), _ => { tr.n4 = matches!(light, Light::E4);
        let (p1, p2) = (ve(0, [1, 0, 0, 0]), ve(0, [0, 1, 0, 0])); pairs.push((qi(4), Some((p1.clone(), p2.clone())))); pairs.push((qi(4), Some((p2, p1)))); pairs.push((&k.s * &qi(-2), None)); } }
    for t in terms { for (bc, bf) in &born { let mut f = vec![F::S(ve(0, [0, 0, 1, 0]), 1)]; f.extend(t.f.clone()); f.push(F::S(ve(0, [0, 0, 0, 1]), -1)); f.extend(bf.clone());
        for (pc, pr) in &pairs {
            let bp: Q = bc * pc; let c = &bp * &qi(t.c);
            let r = match (pr, &t.nu_vec) { (Some((x, y)), None) => tr.chain(&f, &Some(x.clone()), &Some(y.clone())), (Some((x, y)), Some(w)) => tr.chain(&f, &Some(x.clone()), &None).mulr(&dotp(w, y)),
                (None, None) => tr.chain(&f, &None, &None), (None, Some(w)) => { let mut w = w.clone(); if tr.n4 { w.par = true; } tr.chain(&f, &Some(w), &None) } };
            o.acc(&r, &c);
        } } }
    o
}
/// inverse propagator as polynomial
pub fn inv_prop(k: &Kin, l: char) -> Rp { let l = &k.lines[&l]; let mut r = Rp::var(0).add(&Rp::cst(&dot(&l.r, &l.r) - &l.m2)); for i in 0..4 { let mut m = [0u8; NV]; m[2 + i] = 1; r.add_term(m, &(&l.r[i] * &qi(2))); } r }
