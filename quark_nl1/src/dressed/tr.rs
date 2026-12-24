//! Own trace engine for one closed trace with one pair of contracted d-dimensional indices.
//! Contraction by gamma^a X v gamma_a = 2 v X - (gamma^a X gamma_a) v, then the trace of slashed vectors by the
//! recursion over the partner of the first vector, with a table of all sub-traces already computed.
use crate::dressed::numer::*;
use numerica::domains::rational::Rational;
use std::collections::HashMap;

/// one factor of a chain: slashed vector plus mass, or one end of the contracted pair
#[derive(Clone)]
pub enum E {
    S(V5, i64),
    G,
}
pub struct Tr<'a> {
    kin: &'a Kin,
    vecs: Vec<V5>,
    dots: HashMap<(u8, u8), Poly>,
    memo: HashMap<Vec<u8>, Poly>,
}
/// coefficient (without d, times d) and string of vectors
type Term = (Rational, Rational, Vec<u8>);
impl<'a> Tr<'a> {
    pub fn new(kin: &'a Kin) -> Self {
        Tr { kin, vecs: vec![], dots: HashMap::new(), memo: HashMap::new() }
    }
    fn id(&mut self, v: &V5) -> u8 {
        if let Some(i) = self.vecs.iter().position(|x| x == v) {
            return i as u8;
        }
        self.vecs.push(v.clone());
        (self.vecs.len() - 1) as u8
    }
    fn dot(&mut self, a: u8, b: u8) -> Poly {
        let k = (a.min(b), a.max(b));
        if let Some(p) = self.dots.get(&k) {
            return p.clone();
        }
        let p = dot5(self.kin, &self.vecs[k.0 as usize], &self.vecs[k.1 as usize]);
        self.dots.insert(k, p.clone());
        p
    }
    /// Tr(v1 .. vn)/4
    fn tr(&mut self, s: &[u8]) -> Poly {
        if s.is_empty() {
            return Poly::c(q(1));
        }
        if s.len() % 2 == 1 {
            return Poly::default();
        }
        if let Some(p) = self.memo.get(s) {
            return p.clone();
        }
        let mut r = Poly::default();
        // equal neighbours: v v = v^2
        if let Some(i) = (0..s.len() - 1).find(|&i| s[i] == s[i + 1]) {
            let mut t = s[..i].to_vec();
            t.extend_from_slice(&s[i + 2..]);
            r = self.dot(s[i], s[i]).mul(&self.tr(&t));
        } else {
            for k in 1..s.len() {
                let d = self.dot(s[0], s[k]);
                if d.is_zero() {
                    continue;
                }
                let t: Vec<u8> = (1..s.len()).filter(|&i| i != k).map(|i| s[i]).collect();
                let x = d.mul(&self.tr(&t));
                r.add(&if k % 2 == 1 { x } else { x.scale(&q(-1)) });
            }
        }
        self.memo.insert(s.to_vec(), r.clone());
        r
    }
    /// gamma^a s gamma_a
    fn sandwich(s: &[u8]) -> Vec<Term> {
        if s.is_empty() {
            return vec![(q(0), q(1), vec![])];
        }
        let n = s.len() - 1;
        let mut first = vec![s[n]];
        first.extend_from_slice(&s[..n]);
        let mut r = vec![(q(2), q(0), first)];
        for (a, b, mut t) in Self::sandwich(&s[..n]) {
            t.push(s[n]);
            r.push((a.neg(), b.neg(), t));
        }
        r
    }
    /// Tr of a product, (part without d, coefficient of d)
    pub fn trace(&mut self, f: &[E]) -> (Poly, Poly) {
        let mut sums: HashMap<Vec<u8>, (Rational, Rational)> = HashMap::new();
        // choice slash or mass in every factor
        let mut strings: Vec<(Rational, Vec<Option<u8>>)> = vec![(q(4), vec![])];
        for x in f {
            match x {
                E::G => strings.iter_mut().for_each(|s| s.1.push(None)),
                E::S(v, m) => {
                    let i = self.id(v);
                    let mut more: Vec<(Rational, Vec<Option<u8>>)> = vec![];
                    if *m != 0 {
                        more = strings.iter().map(|(c, s)| (c * &q(*m), s.clone())).collect();
                    }
                    strings.iter_mut().for_each(|s| s.1.push(Some(i)));
                    strings.extend(more);
                }
            }
        }
        for (c, s) in strings {
            let g: Vec<usize> = (0..s.len()).filter(|&i| s[i].is_none()).collect();
            let vec = |r: std::ops::Range<usize>| -> Vec<u8> { s[r].iter().map(|x| x.unwrap()).collect() };
            let terms: Vec<Term> = match g[..] {
                [] => vec![(q(1), q(0), vec(0..s.len()))],
                [a, b] => Self::sandwich(&vec(a + 1..b))
                    .into_iter()
                    .map(|(x, y, t)| {
                        let mut u = vec(0..a);
                        u.extend(t);
                        u.extend(vec(b + 1..s.len()));
                        (x, y, u)
                    })
                    .collect(),
                _ => panic!("one contracted pair expected"),
            };
            for (x, y, t) in terms {
                if t.len() % 2 == 0 {
                    let e = sums.entry(t).or_insert_with(|| (q(0), q(0)));
                    e.0 += &(&x * &c);
                    e.1 += &(&y * &c);
                }
            }
        }
        let (mut r0, mut r1) = (Poly::default(), Poly::default());
        let mut keys: Vec<Vec<u8>> = sums.keys().cloned().collect();
        keys.sort();
        for t in keys {
            let (x, y) = &sums[&t];
            if x.is_zero() && y.is_zero() {
                continue;
            }
            let v = self.tr(&t);
            r0.add(&v.scale(x));
            r1.add(&v.scale(y));
        }
        (r0, r1)
    }
}
