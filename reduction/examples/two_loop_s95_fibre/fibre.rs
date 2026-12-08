use super::expression::{Arena, Expr};
use super::outer::*;
use rug::Rational as Q;
use std::collections::BTreeMap;
pub type Integral = [i16; 11];
pub type Directions = [u8; 4];
pub type Block = [u8; 6]; // powers of A, B and the four v_i=2u.p_i
type Source = BTreeMap<Block, Poly>;
pub struct Fibre {
    pub arena: Arena,
    pub d: Expr,
    pub long: [Poly; 4],
    pub gram: [[Expr; 4]; 4],
    pub factors: [Vec<(Option<usize>, Poly)>; 5],
    wick: BTreeMap<Directions, Vec<Poly>>,
    beta: BTreeMap<(i32, i32, usize, usize), Expr>,
}
impl Fibre {
    pub fn new(h: Q) -> Self {
        let mut a = Arena::new();
        let [d, s, t13, t14, t23, t24] = std::array::from_fn(|i| a.var(i));
        let half = a.constant(Q::from((1, 2)));
        let h = a.constant(h);
        let oa = a.sub(1, t13);
        let ob = a.sub(1, t14);
        let oc = a.sub(1, t23);
        let oe = a.sub(1, t24);
        let mut tt = a.plus_int(h, 2);
        for t in [s, t13, t14, t23, t24] {
            tt = a.sub(tt, t);
        }
        let p2_t = a.product(oc, half);
        let p2_tb = a.product(oe, half);
        let p1_t = a.product(oa, half);
        let p1_tb = a.product(ob, half);
        let tt = a.product(tt, half);
        let hs = a.product(s, half);
        let gram = [
            [0, p2_t, p2_tb, hs],
            [p2_t, 1, tt, p1_t],
            [p2_tb, tt, 1, p1_tb],
            [hs, p1_t, p1_tb, 0],
        ];
        let [t, t1, t2, t3, t4] = std::array::from_fn(atom);
        let l0 = diff(&t3, &t, &mut a);
        let mut l1 = diff(&t2, &t4, &mut a);
        add(&mut l1, ZERO, oa, &mut a);
        let mut l2 = diff(&t3, &t1, &mut a);
        let neg = a.neg(oe);
        add(&mut l2, ZERO, neg, &mut a);
        let l3 = diff(&t, &t4, &mut a);
        let mut zout = diff(&scalar(s), &l0, &mut a);
        for w in zout.values_mut() {
            *w = a.product(*w, half);
        }
        // D4=B+v_p2+2K.p2, D6=A+v_p1, X=(v_t+1-t13)/2,
        // Y=(v_tb+1-t14)/2, Z=(s-2K.p2)/2.
        let factors = [
            vec![
                (Some(1), scalar(1)),
                (Some(2), scalar(1)),
                (None, l0.clone()),
            ],
            vec![(Some(0), scalar(1)), (Some(5), scalar(1))],
            vec![(Some(3), scalar(half)), (None, scalar(p1_t))],
            vec![(Some(4), scalar(half)), (None, scalar(p1_tb))],
            vec![(None, zout)],
        ];
        Self {
            arena: a,
            d,
            long: [l0, l1, l2, l3],
            gram,
            factors,
            wick: BTreeMap::from([([0; 4], vec![scalar(1)])]),
            beta: BTreeMap::new(),
        }
    }
    pub fn expand_source(&mut self, n: &Integral) -> Result<Source, String> {
        let mask = n[..8]
            .iter()
            .enumerate()
            .fold(0u16, |m, (i, &x)| m | (u16::from(x > 0) << i));
        if mask != 215 || n[8..].iter().any(|&x| x > 0) {
            return Err(format!("invalid physical S95 source {n:?}"));
        }
        let mut result = Source::from([([0; 6], scalar(1))]);
        for (i, &line) in [3, 5, 8, 9, 10].iter().enumerate() {
            for _ in 0..-n[line] {
                let mut next = Source::new();
                for (key, poly) in result {
                    for (slot, mult) in &self.factors[i] {
                        let mut k = key;
                        if let Some(j) = slot {
                            k[*j] += 1;
                        }
                        let v = product(&poly, mult, &mut self.arena);
                        add_scaled(next.entry(k).or_default(), &v, 1, &mut self.arena);
                    }
                }
                result = next;
            }
        }
        Ok(result)
    }
    fn paired(&mut self, ns: Directions) -> Vec<Poly> {
        if let Some(v) = self.wick.get(&ns) {
            return v.clone();
        }
        let mut left = ns;
        let i = left.iter().position(|&z| z > 0).unwrap();
        left[i] -= 1;
        let mut buckets = vec![Poly::new(); usize::from(ns.iter().sum::<u8>()) / 2 + 1];
        let singles = self.paired(left);
        for (m, p) in singles.iter().enumerate() {
            buckets[m] = product(&self.long[i], p, &mut self.arena);
        }
        for j in 0..4 {
            let copies = left[j];
            if copies == 0 {
                continue;
            }
            let mut rest = left;
            rest[j] -= 1;
            let paired = self.paired(rest);
            let c = self.arena.int(i32::from(copies));
            let weight = self.arena.product(c, self.gram[i][j]);
            for (m, p) in paired.iter().enumerate() {
                add_scaled(&mut buckets[m + 1], p, weight, &mut self.arena);
            }
        }
        self.wick.insert(ns, buckets.clone());
        buckets
    }
    fn rising(&mut self, x: Expr, n: usize) -> Expr {
        let mut w = 1;
        for i in 0..n {
            let factor = self.arena.plus_int(x, i as i32);
            w = self.arena.product(w, factor);
        }
        w
    }
    fn gamma(&mut self, a: i32, b: i32, m: usize, t: usize) -> Expr {
        let key = (a, b, m, t);
        if let Some(&z) = self.beta.get(&key) {
            return z;
        }
        let half = self.arena.constant(Q::from((1, 2)));
        let hd = self.arena.product(self.d, half);
        let mut w = 1;
        let mut current = [1, 1];
        let caps = [a, b];
        for j in 0..2 {
            while current[j] < caps[j] {
                let n = current[0] + current[1];
                let base = self.arena.int(n);
                let v = self.arena.sub(base, hd);
                let q = self.arena.plus_int(self.d, -n - 1);
                let x = self.arena.plus_int(hd, -current[j] - 1);
                let k = self.arena.int(current[j]);
                let numerator = self.arena.product(v, q);
                let denominator = self.arena.product(x, k);
                let ratio = self.arena.ratio(numerator, denominator);
                w = self.arena.product(w, ratio);
                current[j] += 1;
            }
        }
        let two = self.arena.int(2);
        for j in 1..=m {
            let z = self.arena.int(a + b - j as i32);
            let z = self.arena.sub(z, hd);
            let q = self.arena.ratio(two, z);
            w = self.arena.product(w, q);
        }
        let al = self.arena.plus_int(hd, -a);
        let be = self.arena.plus_int(hd, -b);
        let ab = self.arena.plus_int(self.d, -a - b);
        let v = self.rising(al, m + t);
        let u = self.rising(be, m);
        let den = self.rising(ab, 2 * m + t);
        let both = self.arena.product(v, u);
        let ratio = self.arena.ratio(both, den);
        w = self.arena.product(w, ratio);
        if t % 2 == 1 {
            w = self.arena.neg(w);
        }
        self.beta.insert(key, w);
        w
    }
    pub fn reduce(&mut self, n: &Integral) -> Result<Poly, String> {
        let source = self.expand_source(n)?;
        let mut out = Poly::new();
        for (k, prefactor) in source {
            let (a, b) = (
                i32::from(n[4]) - i32::from(k[0]),
                i32::from(n[2]) - i32::from(k[1]),
            );
            if a <= 0 || b <= 0 {
                continue;
            }
            let directions = [k[2], k[3], k[4], k[5]];
            let degree = usize::from(directions.iter().sum::<u8>());
            for (m, x) in self.paired(directions).into_iter().enumerate() {
                let t = degree - 2 * m;
                let w = self.gamma(a, b, m, t);
                let product = product(&prefactor, &x, &mut self.arena);
                let exponents = [
                    (a + b - 2 - m as i32) as i8,
                    n[6] as i8,
                    n[7] as i8,
                    n[0] as i8,
                    n[1] as i8,
                ];
                for (q, c) in product {
                    let power = std::array::from_fn(|i| exponents[i] - q[i]);
                    let coeff = self.arena.product(w, c);
                    add(&mut out, power, coeff, &mut self.arena);
                }
            }
        }
        Ok(out)
    }
}
