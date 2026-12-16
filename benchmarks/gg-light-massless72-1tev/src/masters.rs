//! Massless two-loop single-scale masters in closed form, exact in Q[pi, zeta_odd] after factoring
//! exp(-g gamma_E eps). Euclidean value at -s = 1, D = 4 - 2 eps, measure d^Dk/(i pi^{D/2}) per loop.
//!   bubble   G2(a,b)     = G(a+b-D/2) G(D/2-a) G(D/2-b) / (G(a) G(b) G(D-a-b))
//!   triangle T3(a1,a2,a3) = G(a-D/2) G(D/2-a1-a2) G(D/2-a2-a3) / (G(a1) G(a3) G(D-a)), a2 between the light-like legs
//! Exponents are pairs (n, m) = n + m eps.
use crate::exact::*;
use std::collections::HashMap;

#[derive(Clone, Debug)]
pub struct MSer {
    pub s: XSer,
    pub g: i32, // value = exp(-g gamma_E eps) * s
}
impl MSer {
    pub fn mul(&self, o: &MSer) -> MSer {
        MSer { s: self.s.mul(&o.s), g: self.g + o.g }
    }
    pub fn exact_eq(&self, o: &MSer) -> bool {
        if self.g != o.g {
            return false;
        }
        let hi = self.s.hi.min(o.s.hi);
        let lo = self.s.lo.min(o.s.lo);
        (lo..=hi).all(|k| self.s.get(k) == o.s.get(k))
    }
}

type P2 = (i64, i64);
const HALF_D: P2 = (2, -1);
const FULL_D: P2 = (4, -2);
fn padd2(a: P2, b: P2) -> P2 {
    (a.0 + b.0, a.1 + b.1)
}
fn psub2(a: P2, b: P2) -> P2 {
    (a.0 - b.0, a.1 - b.1)
}

pub struct Bank {
    pub k: i32, // relative depth of Gamma series
    bern: Vec<rational_alias::Q>,
    g1: HashMap<i64, XSer>,
    cache: HashMap<Vec<([i64; 4], P2)>, Option<MSer>>,
}
mod rational_alias {
    pub type Q = symbolica::domains::rational::Rational;
}

impl Bank {
    pub fn new(k: i32) -> Bank {
        Bank { k, bern: bernoulli(2 * (k as usize) + 4), g1: HashMap::new(), cache: HashMap::new() }
    }
    /// Gamma(1 + m eps) * exp(+m gamma eps) = exp(sum_{j>=2} (-1)^j zeta(j) m^j eps^j / j), to order k
    fn gamma1(&mut self, m: i64) -> XSer {
        if let Some(x) = self.g1.get(&m) {
            return x.clone();
        }
        let mut l = XSer::new(1, self.k + 4);
        for j in 2..=(self.k + 4) {
            let sgn = if j % 2 == 0 { 1 } else { -1 };
            let z = zeta_t(j as usize, &self.bern);
            l.set(j, z.scale(&(q(sgn, 1) * &q(m, 1).pow(j as u64) / &q(j as i64, 1))));
        }
        let e = l.exp(self.k + 4);
        self.g1.insert(m, e.clone());
        e
    }
    fn lin(c0: i64, c1: i64) -> XSer {
        let mut x = XSer::new(0, BIG);
        x.set(0, T::rat(q(c0, 1)));
        x.set(1, T::rat(q(c1, 1)));
        x
    }
    fn inv_lin(&self, c0: i64, c1: i64) -> XSer {
        // 1/(c0 + c1 eps)
        if c0 == 0 {
            let mut x = XSer::new(-1, BIG);
            x.set(-1, T::rat(q(1, c1)));
            return x;
        }
        let hi = self.k + 6;
        let mut x = XSer::new(0, hi);
        for j in 0..=hi {
            x.set(j, T::rat(q(1, c0) * &q(-c1, c0).pow(j as u64)));
        }
        x
    }
    /// Gamma(n + m eps)
    pub fn gamma(&mut self, n: i64, m: i64) -> MSer {
        if m == 0 {
            assert!(n >= 1, "Gamma at a non-positive integer");
            let mut f = q(1, 1);
            for j in 1..n {
                f *= &q(j, 1);
            }
            return MSer { s: XSer::constant(T::rat(f)), g: 0 };
        }
        let mut s = self.gamma1(m);
        if n >= 1 {
            for j in 1..n {
                s = s.mul(&Self::lin(j, m));
            }
        } else {
            for j in n..=0 {
                s = s.mul(&self.inv_lin(j, m));
            }
        }
        MSer { s, g: m as i32 } // Gamma(1+m eps) = exp(-m gamma eps) * core
    }
    pub fn rgamma(&mut self, n: i64, m: i64) -> Option<MSer> {
        if m == 0 && n <= 0 {
            return None; // 1/Gamma(non-positive integer) = 0
        }
        let g = self.gamma(n, m);
        Some(MSer { s: g.s.inverse(), g: -g.g })
    }
    fn gprod(&mut self, num: &[P2], den: &[P2]) -> Option<MSer> {
        let mut r = MSer { s: XSer::constant(T::rat(q(1, 1))), g: 0 };
        for &(n, m) in den {
            if m == 0 && n <= 0 {
                return None;
            }
        }
        for &(n, m) in num {
            r = r.mul(&self.gamma(n, m));
        }
        for &(n, m) in den {
            r = r.mul(&self.rgamma(n, m)?);
        }
        Some(r)
    }
    pub fn g2(&mut self, a: P2, b: P2) -> Option<MSer> {
        self.gprod(
            &[psub2(padd2(a, b), HALF_D), psub2(HALF_D, a), psub2(HALF_D, b)],
            &[a, b, psub2(FULL_D, padd2(a, b))],
        )
    }
    pub fn t3(&mut self, a1: P2, a2: P2, a3: P2) -> Option<MSer> {
        let a = padd2(padd2(a1, a2), a3);
        self.gprod(
            &[psub2(a, HALF_D), psub2(psub2(HALF_D, a1), a2), psub2(psub2(HALF_D, a2), a3)],
            &[a1, a3, psub2(FULL_D, a)],
        )
    }
    fn ext_sq(e: &[i64; 4]) -> i64 {
        e[2] * e[3]
    }
    fn neg(e: &[i64; 4]) -> [i64; 4] {
        [-e[0], -e[1], -e[2], -e[3]]
    }
    /// one-loop massless integral; offsets with zero loop part; loop momentum enters every propagator as +l
    fn one_loop(&mut self, items: &[([i64; 4], P2)]) -> Result<Option<MSer>, String> {
        let mut offs: Vec<[i64; 4]> = vec![];
        let mut pw: Vec<P2> = vec![];
        for (e, p) in items {
            if let Some(i) = offs.iter().position(|x| x == e) {
                pw[i] = padd2(pw[i], *p);
            } else {
                offs.push(*e);
                pw.push(*p);
            }
        }
        let keep: Vec<usize> = (0..offs.len()).filter(|&i| pw[i] != (0, 0)).collect();
        let offs: Vec<[i64; 4]> = keep.iter().map(|&i| offs[i]).collect();
        let pw: Vec<P2> = keep.iter().map(|&i| pw[i]).collect();
        let sub = |a: &[i64; 4], b: &[i64; 4]| [a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]];
        match offs.len() {
            0 | 1 => Ok(None),
            2 => {
                let d = sub(&offs[0], &offs[1]);
                if Self::ext_sq(&d) == 0 {
                    return Ok(None);
                }
                if Self::ext_sq(&d) != 1 {
                    return Err(format!("bubble with Q^2 != s: {d:?}"));
                }
                Ok(self.g2(pw[0], pw[1]))
            }
            3 => {
                for mid in 0..3 {
                    let o: Vec<usize> = (0..3).filter(|&i| i != mid).collect();
                    let dq = sub(&offs[o[0]], &offs[o[1]]);
                    let d1 = sub(&offs[mid], &offs[o[0]]);
                    let d2 = sub(&offs[mid], &offs[o[1]]);
                    let l1 = d1[2].abs() + d1[3].abs();
                    let l2 = d2[2].abs() + d2[3].abs();
                    if Self::ext_sq(&dq) == 1 && Self::ext_sq(&d1) == 0 && Self::ext_sq(&d2) == 0 && l1 == 1 && l2 == 1 {
                        return Ok(self.t3(pw[o[0]], pw[mid], pw[o[1]]));
                    }
                }
                Err(format!("unsupported one-loop kinematics {offs:?}"))
            }
            _ => Err(format!("one-loop with more than three propagators {offs:?}")),
        }
    }
    /// two-loop master from propagators [(k1, k2, p1, p2), power]; None = scaleless (zero)
    pub fn two_loop(&mut self, props_in: &[([i64; 4], P2)]) -> Result<Option<MSer>, String> {
        let mut key: Vec<([i64; 4], P2)> = props_in.iter().filter(|(_, p)| *p != (0, 0)).cloned().collect();
        key.sort();
        if let Some(c) = self.cache.get(&key) {
            return Ok(c.clone());
        }
        let r = self.two_loop_uncached(&key)?;
        self.cache.insert(key, r.clone());
        Ok(r)
    }
    fn two_loop_uncached(&mut self, props: &[([i64; 4], P2)]) -> Result<Option<MSer>, String> {
        for (_, p) in props {
            if p.1 == 0 && p.0 < 0 {
                return Err("numerator in a master".into());
            }
        }
        for a in -1..=1i64 {
            for b in -1..=1i64 {
                for c in -1..=1i64 {
                    for d in -1..=1i64 {
                        let det = a * d - b * c;
                        if det != 1 && det != -1 {
                            continue;
                        }
                        let tr: Vec<([i64; 4], P2)> = props
                            .iter()
                            .map(|(qq, p)| {
                                let l1 = qq[0] * a + qq[1] * c;
                                let l2 = qq[0] * b + qq[1] * d;
                                ([l1, l2, qq[2], qq[3]], *p)
                            })
                            .collect();
                        let inner: Vec<([i64; 4], P2)> = tr.iter().filter(|(x, _)| x[1] != 0).cloned().collect();
                        let outer: Vec<([i64; 4], P2)> = tr.iter().filter(|(x, _)| x[1] == 0).cloned().collect();
                        if inner.iter().any(|(x, _)| x[1].abs() != 1) || outer.iter().any(|(x, _)| x[0].abs() > 1) {
                            continue;
                        }
                        let inner: Vec<([i64; 4], P2)> =
                            inner.into_iter().map(|(x, p)| (if x[1] == 1 { x } else { Self::neg(&x) }, p)).collect();
                        if inner.iter().all(|(x, _)| x[0] == 0) {
                            if outer.iter().any(|(x, _)| x[0] == 0) {
                                continue;
                            }
                            let i2items: Vec<([i64; 4], P2)> = inner.iter().map(|(x, p)| ([0, 0, x[2], x[3]], *p)).collect();
                            let i2 = self.one_loop(&i2items)?;
                            let o: Vec<([i64; 4], P2)> = outer
                                .iter()
                                .map(|(x, p)| (if x[0] == 1 { *x } else { Self::neg(x) }, *p))
                                .map(|(x, p)| ([0, 0, x[2], x[3]], p))
                                .collect();
                            let i1 = self.one_loop(&o)?;
                            return Ok(match (i1, i2) {
                                (Some(x), Some(y)) => Some(x.mul(&y)),
                                _ => None,
                            });
                        }
                        let mut kinds: Vec<([i64; 4], P2)> = vec![];
                        for (x, p) in &inner {
                            if let Some(e) = kinds.iter_mut().find(|(y, _)| y == x) {
                                e.1 = padd2(e.1, *p);
                            } else {
                                kinds.push((*x, *p));
                            }
                        }
                        if kinds.len() == 1 {
                            return Ok(None);
                        }
                        if kinds.len() != 2 {
                            continue;
                        }
                        let (qa, pa) = kinds[0];
                        let (qb, pb) = kinds[1];
                        let g = self.g2(pa, pb);
                        let newp = psub2(padd2(pa, pb), HALF_D);
                        let diff = [qa[0] - qb[0], 0, qa[2] - qb[2], qa[3] - qb[3]];
                        let mut allo = outer.clone();
                        allo.push((diff, newp));
                        if allo.iter().all(|(x, _)| x[0] == 0) {
                            continue;
                        }
                        for (x, _) in allo.iter().filter(|(x, _)| x[0] == 0) {
                            if Self::ext_sq(x) == 0 {
                                return Ok(None);
                            }
                            if Self::ext_sq(x) != 1 {
                                return Err(format!("constant propagator with Q^2 != s {x:?}"));
                            }
                        }
                        let o: Vec<([i64; 4], P2)> = allo
                            .iter()
                            .filter(|(x, _)| x[0] != 0)
                            .map(|(x, p)| (if x[0] == 1 { *x } else { Self::neg(x) }, *p))
                            .map(|(x, p)| ([0, 0, x[2], x[3]], p))
                            .collect();
                        let i1 = self.one_loop(&o)?;
                        return Ok(match (g, i1) {
                            (Some(x), Some(y)) => Some(x.mul(&y)),
                            _ => None,
                        });
                    }
                }
            }
        }
        Err(format!("no nested or factorised form for {props:?}"))
    }
}
