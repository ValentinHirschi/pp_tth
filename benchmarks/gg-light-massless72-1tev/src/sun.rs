//! Exact SU(N) colour algebra for general N. A colour expression is a sum of products of traces of generators,
//! Tr(T^a T^b ...), with coefficients that are Laurent polynomials in N over the Gaussian rationals (GMP).
//! Summed adjoint indices are removed with the Fierz identities
//!   Tr(A T^i B T^i)     = 1/2 Tr(A) Tr(B) - 1/(2N) Tr(A B)
//!   Tr(A T^i) Tr(B T^i) = 1/2 Tr(A B)     - 1/(2N) Tr(A) Tr(B)
//! with Tr() = N and Tr(T^a) = 0. Normalisation Tr(T^a T^b) = delta/2, f^{abc} = -2i Tr([T^a,T^b] T^c).
use crate::exact::q;
use std::collections::BTreeMap;
use symbolica::domains::rational::Rational;

pub type G = (Rational, Rational);
fn gmul(a: &G, b: &G) -> G {
    let mut re = &a.0 * &b.0;
    re += &(-(&a.1 * &b.1));
    let mut im = &a.0 * &b.1;
    im += &(&a.1 * &b.0);
    (re, im)
}
fn gzero(a: &G) -> bool {
    a.0.is_zero() && a.1.is_zero()
}

/// Laurent polynomial in N: power -> Gaussian rational
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Lp(pub BTreeMap<i32, G>);
impl Lp {
    pub fn constant(c: G) -> Lp {
        let mut m = BTreeMap::new();
        if !gzero(&c) {
            m.insert(0, c);
        }
        Lp(m)
    }
    pub fn add_assign(&mut self, o: &Lp) {
        for (p, c) in &o.0 {
            let e = self.0.entry(*p).or_insert_with(|| (q(0, 1), q(0, 1)));
            e.0 += &c.0;
            e.1 += &c.1;
            if gzero(e) {
                self.0.remove(p);
            }
        }
    }
    pub fn mul(&self, o: &Lp) -> Lp {
        let mut out = Lp::default();
        for (p1, c1) in &self.0 {
            for (p2, c2) in &o.0 {
                let mut t = BTreeMap::new();
                t.insert(p1 + p2, gmul(c1, c2));
                out.add_assign(&Lp(t));
            }
        }
        out
    }
    /// multiply by c N^k
    pub fn times(&self, c: &G, k: i32) -> Lp {
        Lp(self.0.iter().map(|(p, x)| (p + k, gmul(x, c))).filter(|(_, x)| !gzero(x)).collect())
    }
    pub fn conj(&self) -> Lp {
        Lp(self.0.iter().map(|(p, x)| (*p, (x.0.clone(), -x.1.clone()))).collect())
    }
    pub fn is_zero(&self) -> bool {
        self.0.is_empty()
    }
    /// exact value at integer N
    pub fn at(&self, n: i64) -> G {
        let mut re = q(0, 1);
        let mut im = q(0, 1);
        for (p, c) in &self.0 {
            let mut f = q(1, 1);
            for _ in 0..p.unsigned_abs() {
                f = if *p >= 0 { &f * &q(n, 1) } else { &f * &q(1, n) };
            }
            re += &(&c.0 * &f);
            im += &(&c.1 * &f);
        }
        (re, im)
    }
    pub fn show(&self) -> String {
        if self.0.is_empty() {
            return "0".into();
        }
        self.0.iter().map(|(p, c)| format!("({}+{}i)N^{}", c.0, c.1, p)).collect::<Vec<_>>().join(" + ")
    }
}

pub type Key = Vec<Vec<u16>>;
fn canon(t: &[u16]) -> Vec<u16> {
    if t.is_empty() {
        return vec![];
    }
    (0..t.len()).map(|i| [&t[i..], &t[..i]].concat()).min().unwrap()
}
fn key_of(trs: &[Vec<u16>]) -> Key {
    let mut k: Key = trs.iter().map(|t| canon(t)).collect();
    k.sort();
    k
}

#[derive(Clone, Debug, Default)]
pub struct Expr(pub BTreeMap<Key, Lp>);
impl Expr {
    pub fn add_term(&mut self, trs: &[Vec<u16>], c: &Lp) {
        let k = key_of(trs);
        let e = self.0.entry(k.clone()).or_default();
        e.add_assign(c);
        if e.is_zero() {
            self.0.remove(&k);
        }
    }
    pub fn tr(w: &[u16]) -> Expr {
        let mut e = Expr::default();
        e.add_term(&[w.to_vec()], &Lp::constant((q(1, 1), q(0, 1))));
        e
    }
    /// f^{abc} = -2i [Tr(abc) - Tr(bac)]
    pub fn f(a: u16, b: u16, c: u16) -> Expr {
        let mut e = Expr::default();
        e.add_term(&[vec![a, b, c]], &Lp::constant((q(0, 1), q(-2, 1))));
        e.add_term(&[vec![b, a, c]], &Lp::constant((q(0, 1), q(2, 1))));
        e
    }
    pub fn mul(&self, o: &Expr) -> Expr {
        let mut out = Expr::default();
        for (k1, c1) in &self.0 {
            for (k2, c2) in &o.0 {
                let trs: Vec<Vec<u16>> = k1.iter().chain(k2.iter()).cloned().collect();
                out.add_term(&trs, &c1.mul(c2));
            }
        }
        out
    }
    /// complex conjugate for Hermitian generators: Tr(T^a T^b ...)^* = Tr(... T^b T^a)
    pub fn conj(&self) -> Expr {
        let mut out = Expr::default();
        for (k, c) in &self.0 {
            let trs: Vec<Vec<u16>> = k.iter().map(|t| t.iter().rev().cloned().collect()).collect();
            out.add_term(&trs, &c.conj());
        }
        out
    }
    pub fn relabel(&self, f: &dyn Fn(u16) -> u16) -> Expr {
        let mut out = Expr::default();
        for (k, c) in &self.0 {
            let trs: Vec<Vec<u16>> = k.iter().map(|t| t.iter().map(|x| f(*x)).collect()).collect();
            out.add_term(&trs, c);
        }
        out
    }
}

/// Remove every label that appears twice. Bounded work: panics (fail closed) above `max_steps` expansions.
pub fn contract(e: &Expr, max_steps: usize) -> Expr {
    let mut todo: Vec<(Vec<Vec<u16>>, Lp)> = e.0.iter().map(|(k, c)| (k.clone(), c.clone())).collect();
    let mut out = Expr::default();
    let half = (q(1, 2), q(0, 1));
    let mhalf = (q(-1, 2), q(0, 1));
    let one = (q(1, 1), q(0, 1));
    let mut steps = 0usize;
    while let Some((trs, c)) = todo.pop() {
        steps += 1;
        assert!(steps <= max_steps, "colour contraction exceeded {max_steps} steps");
        let mut npow = 0;
        let mut rest: Vec<Vec<u16>> = vec![];
        let mut zero = false;
        for t in trs {
            match t.len() {
                0 => npow += 1,
                1 => {
                    zero = true;
                    break;
                }
                _ => rest.push(t),
            }
        }
        if zero {
            continue;
        }
        let c = if npow != 0 { c.times(&one, npow) } else { c };
        let mut cnt: BTreeMap<u16, u32> = BTreeMap::new();
        for t in &rest {
            for x in t {
                *cnt.entry(*x).or_insert(0) += 1;
            }
        }
        assert!(cnt.values().all(|n| *n <= 2), "index used more than twice");
        let Some((&rep, _)) = cnt.iter().find(|(_, n)| **n == 2) else {
            out.add_term(&rest, &c);
            continue;
        };
        let pos: Vec<(usize, usize)> =
            rest.iter().enumerate().flat_map(|(i, t)| t.iter().enumerate().filter(move |(_, x)| **x == rep).map(move |(j, _)| (i, j))).collect();
        let ((i1, j1), (i2, j2)) = (pos[0], pos[1]);
        if i1 == i2 {
            let t = &rest[i1];
            let a: Vec<u16> = [&t[j2 + 1..], &t[..j1]].concat();
            let b: Vec<u16> = t[j1 + 1..j2].to_vec();
            let others: Vec<Vec<u16>> = rest.iter().enumerate().filter(|(k, _)| *k != i1).map(|(_, x)| x.clone()).collect();
            let mut t1 = vec![a.clone(), b.clone()];
            t1.extend(others.iter().cloned());
            todo.push((t1, c.times(&half, 0)));
            let mut t2 = vec![[a, b].concat()];
            t2.extend(others);
            todo.push((t2, c.times(&mhalf, -1)));
        } else {
            let u1: Vec<u16> = [&rest[i1][j1 + 1..], &rest[i1][..j1]].concat();
            let u2: Vec<u16> = [&rest[i2][j2 + 1..], &rest[i2][..j2]].concat();
            let others: Vec<Vec<u16>> = rest.iter().enumerate().filter(|(k, _)| *k != i1 && *k != i2).map(|(_, x)| x.clone()).collect();
            let mut t1 = vec![[u1.clone(), u2.clone()].concat()];
            t1.extend(others.iter().cloned());
            todo.push((t1, c.times(&half, 0)));
            let mut t2 = vec![u1, u2];
            t2.extend(others);
            todo.push((t2, c.times(&mhalf, -1)));
        }
    }
    out
}

pub struct ExactColour {
    /// C^{a1 a2 a3} reduced to traces of the free labels only
    pub c_reduced_terms: usize,
    /// sum over a1 a2 a3 of |C|^2 as a Laurent polynomial in N
    pub norm: Lp,
    /// f and d projections: C^{abc} f^{abc} and C^{abc} d^{abc} (Laurent polynomials in N)
    pub proj_f: Lp,
    pub proj_d: Lp,
}

/// words: traces and f-triples with labels; labels "a1","a2","a3" are free.
pub fn exact_colour(traces: &[Vec<String>], fs: &[Vec<String>]) -> ExactColour {
    let mut names: Vec<String> = vec!["a1".into(), "a2".into(), "a3".into()];
    for w in traces.iter().chain(fs.iter()) {
        for x in w {
            if !names.contains(x) {
                names.push(x.clone());
            }
        }
    }
    let id = |x: &str| names.iter().position(|y| y == x).unwrap() as u16;
    let mut c = Expr::default();
    c.add_term(&[], &Lp::constant((q(1, 1), q(0, 1))));
    for w in fs {
        c = c.mul(&Expr::f(id(&w[0]), id(&w[1]), id(&w[2])));
    }
    for w in traces {
        let ws: Vec<u16> = w.iter().map(|x| id(x)).collect();
        c = c.mul(&Expr::tr(&ws));
    }
    let cr = contract(&c, 5_000_000);
    // |C|^2: C * conj(C), free labels shared (contracted)
    let n2 = contract(&cr.mul(&cr.conj()), 5_000_000);
    let norm = n2.0.get(&Vec::<Vec<u16>>::new()).cloned().unwrap_or_default();
    assert!(n2.0.keys().all(|k| k.is_empty()), "uncontracted labels in |C|^2");
    let (a1, a2, a3) = (0u16, 1u16, 2u16);
    let fx = Expr::f(a1, a2, a3);
    let mut dx = Expr::default();
    dx.add_term(&[vec![a1, a2, a3]], &Lp::constant((q(2, 1), q(0, 1))));
    dx.add_term(&[vec![a2, a1, a3]], &Lp::constant((q(2, 1), q(0, 1))));
    let pf = contract(&cr.mul(&fx.conj()), 5_000_000);
    let pd = contract(&cr.mul(&dx.conj()), 5_000_000);
    ExactColour {
        c_reduced_terms: cr.0.len(),
        norm,
        proj_f: pf.0.get(&Vec::<Vec<u16>>::new()).cloned().unwrap_or_default(),
        proj_d: pd.0.get(&Vec::<Vec<u16>>::new()).cloned().unwrap_or_default(),
    }
}
