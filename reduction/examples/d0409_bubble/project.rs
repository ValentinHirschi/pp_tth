//! Split q into its components parallel and perpendicular to k. Integrate the traceless transverse tensors.
use super::algebra::*;
use rug::Rational as Q;
use std::{collections::BTreeMap, rc::Rc};
pub type Outer = [i8; 5]; // original integer powers in X,T1,T2,T3,T4 after factoring B(1,1;X).
pub type Expansion = BTreeMap<Outer, Vec<Q>>;
pub type Directions = [u8; 4]; // p2,pt,ptbar,p1.
pub struct Chart {
    pub gram: [[Q; 4]; 4],
    pub offset: [Q; 4],
    pub longitudinal: [Polynomial; 4],
}
impl Chart {
    pub fn new(x: &[Q; 6]) -> Self {
        let [h, s, t13, t14, t23, t24] = x;
        let q1 = Q::from(1);
        let half = |a: Q| a / 2;
        let om = |a: &Q| half(q1.clone() - a);
        let tt = half(h.clone() + 2 - s - t13 - t14 - t23 - t24);
        let sc = half(s.clone());
        let g = [
            [Q::new(), om(t23), om(t24), sc.clone()],
            [om(t23), q1.clone(), tt.clone(), om(t13)],
            [om(t24), tt, q1.clone(), om(t14)],
            [sc, om(t13), om(t14), Q::new()],
        ];
        let offset = std::array::from_fn(|i| g[3][i].clone() * 2);
        let (xx, t1, t2, t3, t4) = (atom(0, 1), atom(1, 1), atom(2, 1), atom(3, 1), atom(4, 1));
        let sp = term(ZERO, s.clone());
        let shift = term(ZERO, t14.clone() + t24 - 2);
        let longitudinal = [
            sum(&[(&t3, 1), (&t4, -1), (&sp, -1)]),
            sum(&[(&t2, 1), (&xx, -1)]),
            sum(&[(&t3, 1), (&t1, -1), (&shift, 1)]),
            sum(&[(&t4, 1), (&xx, -1)]),
        ];
        Self {
            gram: g,
            offset,
            longitudinal,
        }
    }
}
type Blocks = Vec<Polynomial>;
pub struct Projector {
    caps: [i8; 2],
    means: [Polynomial; 4],
    covariance: [[Polynomial; 4]; 4],
    cache: BTreeMap<Directions, Rc<Blocks>>,
}
impl Projector {
    pub fn new(caps: [i8; 2], chart: &Chart) -> Self {
        let (xx, a, b) = (atom(0, 1), atom(5, 1), atom(6, 1));
        let w = sum(&[(&b, 1), (&a, -1), (&xx, -1)]);
        let inverse = atom(0, -1);
        let f = |x: &Polynomial, y: &Polynomial| product(x, y, caps);
        let qperp = sum(&[
            (&a, 1),
            (&scal(&f(&f(&w, &w), &inverse), Q::from((1, 4))), -1),
        ]);
        let wx = scal(&f(&w, &inverse), Q::from((1, 2)));
        let means = std::array::from_fn(|i| {
            sum(&[
                (&f(&wx, &chart.longitudinal[i]), 1),
                (&term(ZERO, chart.offset[i].clone()), -1),
            ])
        });
        let covariance = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let dot = scal(&term(ZERO, chart.gram[i][j].clone()), Q::from(4));
                let longitudinal = f(&f(&chart.longitudinal[i], &chart.longitudinal[j]), &inverse);
                f(&sum(&[(&dot, 1), (&longitudinal, -1)]), &qperp)
            })
        });
        Self {
            caps,
            means,
            covariance,
            cache: [([0; 4], Rc::new(vec![term(ZERO, Q::from(1))]))].into(),
        }
    }
    fn moments(&mut self, ns: Directions) -> Rc<Blocks> {
        if let Some(v) = self.cache.get(&ns) {
            return Rc::clone(v);
        }
        let i = ns.iter().position(|&n| n != 0).unwrap();
        let mut left = ns;
        left[i] -= 1;
        let singles = self.moments(left);
        let mut result = vec![Polynomial::new(); usize::from(ns.iter().sum::<u8>()) / 2 + 1];
        for (m, terms) in singles.iter().enumerate() {
            result[m] = product(&self.means[i], terms, self.caps);
        }
        for j in 0..4 {
            let count = left[j];
            if count == 0 {
                continue;
            }
            let mut rest = left;
            rest[j] -= 1;
            let pairs = self.moments(rest);
            for (m, old) in pairs.iter().enumerate() {
                add_into(
                    &mut result[m + 1],
                    &product(&self.covariance[i][j], old, self.caps),
                    &Q::from(count),
                );
            }
        }
        let ans = Rc::new(result);
        self.cache.insert(ns, Rc::clone(&ans));
        ans
    }
    pub fn expand(&mut self, ns: Directions) -> Expansion {
        let moments = self.moments(ns);
        let max = moments.len() - 1;
        let mut result = Expansion::new();
        for (m, terms) in moments.iter().enumerate() {
            for (k, c) in terms {
                let [a, b] = [self.caps[0] - k[5], self.caps[1] - k[6]];
                let mut poly = match (a, b) {
                    (1, 1) => vec![c.clone()],
                    (2, 1) | (1, 2) => vec![c.clone() * 3, -c.clone()],
                    (2, 2) => vec![c.clone() * 18, c.clone() * -9, c.clone()],
                    (3, 1) | (1, 3) => {
                        vec![c.clone() * 6, c.clone() * Q::from((-7, 2)), c.clone() / 2]
                    }
                    _ => unreachable!(),
                };
                for j in m..max {
                    linear(&mut poly, 2 * j as i32 - 1);
                }
                let mut outer: Outer = std::array::from_fn(|i| 1 - k[i]);
                outer[0] += a + b - 2;
                let target = result
                    .entry(outer)
                    .or_insert_with(|| vec![Q::new(); max + 3]);
                for (i, v) in poly.into_iter().enumerate() {
                    target[i] += v;
                }
            }
        }
        clean(&mut result);
        result
    }
}
pub fn clean(v: &mut Expansion) {
    for m in v.values_mut() {
        while m.last().is_some_and(|v| *v == 0) {
            m.pop();
        }
    }
    v.retain(|_, m| !m.is_empty());
}
pub fn combine(a: &mut Expansion, b: &Expansion) {
    for (k, v) in b {
        let t = a.entry(*k).or_default();
        t.resize(t.len().max(v.len()), Q::new());
        for (i, c) in v.iter().enumerate() {
            t[i] += c;
        }
    }
    clean(a);
}
