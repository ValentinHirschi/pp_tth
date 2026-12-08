//! Fixed-chart transverse moments, evaluated independently of the full-space
//! pairing representation used to construct the unrestricted coefficient circuit.
use super::fibre::Integral;
use crate::{algebra, feynman, project};
use rug::{Rational as Q, ops::Pow};
use std::collections::BTreeMap;
type Key = [i8; 5];
type NBlock = [u8; 6];
type Polynomial = BTreeMap<Key, Q>;
fn num(p: i32) -> Polynomial {
    Polynomial::from([([0; 5], Q::from(p))])
}
fn atom(j: usize) -> Polynomial {
    let mut n = [0; 5];
    n[j] = 1;
    Polynomial::from([(n, Q::from(1))])
}
fn sum(dst: &mut Polynomial, src: &Polynomial, f: &Q) {
    for (k, c) in src {
        *dst.entry(*k).or_default() += c.clone() * f;
    }
    dst.retain(|_, v| v != &0);
}
fn prod(x: &Polynomial, y: &Polynomial) -> Polynomial {
    let mut out = Polynomial::new();
    for (a, c) in x {
        for (b, e) in y {
            let k = std::array::from_fn(|i| a[i] + b[i]);
            *out.entry(k).or_default() += c.clone() * e;
        }
    }
    out.retain(|_, v| v != &0);
    out
}
pub fn chart95(v: &[Q; 6]) -> project::Chart {
    use algebra::*;
    let mut c = project::Chart::new(v);
    let [_, _, t13, _, _, t24] = v;
    let (t, t1, t2, t3, t4) = (atom(0, 1), atom(1, 1), atom(2, 1), atom(3, 1), atom(4, 1));
    c.longitudinal = [
        sum(&[(&t3, 1), (&t, -1)]),
        sum(&[(&t2, 1), (&t4, -1), (&term(ZERO, Q::from(1) - t13), 1)]),
        sum(&[(&t3, 1), (&t1, -1), (&term(ZERO, t24.clone() - 1), 1)]),
        sum(&[(&t, 1), (&t4, -1)]),
    ];
    c.offset = std::array::from_fn(|_| Q::new());
    c
}
pub struct Checker {
    chart: project::Chart,
    values: [Q; 6],
    pub dimension: Q,
    projectors: BTreeMap<[i8; 2], project::Projector>,
    tensor: BTreeMap<([i8; 2], [u8; 4]), Polynomial>,
    source_cache: BTreeMap<[i16; 5], BTreeMap<NBlock, Polynomial>>,
    pub outer: [Q; 5],
    beta: feynman::Test,
    scalar: BTreeMap<Integral, Q>,
}
impl Checker {
    pub fn new(c: [Q; 6], d: Q, outer: [Q; 5]) -> Self {
        let chart = chart95(&c);
        let beta = feynman::Test::new(d.clone(), outer.clone(), &chart);
        Self {
            chart,
            values: c,
            dimension: d,
            projectors: BTreeMap::new(),
            tensor: BTreeMap::new(),
            source_cache: BTreeMap::new(),
            outer,
            beta,
            scalar: BTreeMap::new(),
        }
    }
    fn source(&mut self, n: &Integral) -> BTreeMap<NBlock, Polynomial> {
        let powers = [n[3], n[5], n[8], n[9], n[10]];
        if let Some(x) = self.source_cache.get(&powers) {
            return x.clone();
        }
        let [_, s, t13, t14, _, _] = &self.values;
        let half = Q::from((1, 2));
        let mut hp = num(1);
        hp.insert([0; 5], half.clone());
        let mut c = num(1);
        let mut b = num(1);
        c.insert([0; 5], (Q::from(1) - t13) / 2);
        b.insert([0; 5], (Q::from(1) - t14) / 2);
        let mut k = atom(3);
        sum(&mut k, &atom(0), &Q::from(-1));
        let mut z = Polynomial::from([([0; 5], s.clone() / 2)]);
        sum(&mut z, &k, &(-half));
        let enumerate = [
            vec![(Some(1usize), num(1)), (Some(2), num(1)), (None, k)],
            vec![(Some(0), num(1)), (Some(5), num(1))],
            vec![(Some(3), hp.clone()), (None, c)],
            vec![(Some(4), hp), (None, b)],
            vec![(None, z)],
        ];
        let mut rows = BTreeMap::from([([0u8; 6], num(1))]);
        for (i, p) in powers.into_iter().enumerate() {
            for _ in 0..-p {
                let mut next = BTreeMap::<NBlock, Polynomial>::new();
                for (k, o) in rows {
                    for (slot, y) in &enumerate[i] {
                        let mut kk = k;
                        if let Some(j) = slot {
                            kk[*j] += 1;
                        }
                        sum(next.entry(kk).or_default(), &prod(&o, y), &Q::from(1));
                    }
                }
                rows = next;
            }
        }
        self.source_cache.insert(powers, rows.clone());
        rows
    }
    fn angular(&mut self, caps: [i8; 2], dir: [u8; 4]) -> Result<Polynomial, String> {
        if let Some(p) = self.tensor.get(&(caps, dir)) {
            return Ok(p.clone());
        }
        if ![[1, 1], [2, 1], [1, 2], [2, 2], [3, 1], [1, 3]].contains(&caps) {
            return Err(format!(
                "physical transverse control saw unexpected inner dots {caps:?}"
            ));
        }
        let z = self
            .projectors
            .entry(caps)
            .or_insert_with(|| project::Projector::new(caps, &self.chart))
            .expand(dir);
        let rank = usize::from(dir.iter().sum::<u8>());
        let div = (0..rank / 2).fold(Q::from(1), |v, j| {
            v * (self.dimension.clone() + 2 * j as i32 - 1)
        });
        let p: Polynomial = z
            .into_iter()
            .map(|(k, co)| {
                let w = co
                    .iter()
                    .rev()
                    .fold(Q::new(), |v, c| v * &self.dimension + c)
                    / &div;
                // The projector reports (1,1,1,1,1) as its unit physical prefactor.
                let key = std::array::from_fn(|i| 1 - k[i]);
                (key, w)
            })
            .filter(|(_, c)| c != &0)
            .collect();
        self.tensor.insert((caps, dir), p.clone());
        Ok(p)
    }
    pub fn row(&mut self, n: &Integral) -> Result<Polynomial, String> {
        let mut out = Polynomial::new();
        for (k, f) in self.source(n) {
            let caps = [n[4] as i8 - k[0] as i8, n[2] as i8 - k[1] as i8];
            if caps.iter().any(|&i| i <= 0) {
                continue;
            }
            let dir = [k[2], k[3], k[4], k[5]];
            let tensor = self.angular(caps, dir)?;
            let base = [0, n[6] as i8, n[7] as i8, n[0] as i8, n[1] as i8];
            for (mon, w) in prod(&f, &tensor) {
                let p = std::array::from_fn(|j| base[j] - mon[j]);
                *out.entry(p).or_default() += w;
            }
        }
        out.retain(|_, w| w != &0);
        Ok(out)
    }
    fn factor(&self, p: &Polynomial) -> Q {
        p.iter()
            .map(|(key, w)| {
                self.outer
                    .iter()
                    .zip(key)
                    .fold(w.clone(), |v, (x, &j)| v * x.clone().pow(i32::from(j)))
            })
            .sum()
    }
    pub fn beta_value(&mut self, n: Integral) -> Q {
        if let Some(v) = self.scalar.get(&n) {
            return v.clone();
        }
        if n[2] <= 0 || n[4] <= 0 {
            return Q::new();
        }
        let mut val = Q::new();
        for (k, f) in self.source(&n) {
            let caps = [n[4] as i8 - k[0] as i8, n[2] as i8 - k[1] as i8];
            if caps.iter().any(|i| *i <= 0) {
                continue;
            }
            let dir = [k[2], k[3], k[4], k[5]];
            let pref = self.factor(&f);
            val += pref * self.beta.expected(dir, caps);
        }
        for (j, &i) in [6, 7, 0, 1].iter().enumerate() {
            val /= self.outer[j + 1].clone().pow(i32::from(n[i]));
        }
        self.scalar.insert(n, val.clone());
        val
    }
    pub fn at_outer(&self, row: &Polynomial) -> Q {
        row.iter()
            .map(|(k, w)| {
                self.outer
                    .iter()
                    .zip(k)
                    .fold(w.clone(), |v, (x, &j)| v * x.clone().pow(-i32::from(j)))
            })
            .sum()
    }
}
