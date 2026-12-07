use super::poly::{Poly, add, eval, exact, gcd, mul, one};
use rug::Rational as Q;
#[derive(Clone)]
pub struct Frac {
    pub n: Poly,
    pub d: Poly,
}
impl Frac {
    pub fn new(n: Poly, d: Poly) -> Self {
        assert!(!d.is_empty());
        if n.is_empty() {
            return Self::zero();
        }
        let g = gcd(&n, &d);
        let mut n = exact(&n, &g).unwrap();
        let mut d = exact(&d, &g).unwrap();
        let scale = d.last().unwrap().clone();
        for x in n.iter_mut().chain(d.iter_mut()) {
            *x /= &scale;
        }
        Self { n, d }
    }
    pub fn zero() -> Self {
        Self {
            n: vec![],
            d: one(),
        }
    }
    pub fn one() -> Self {
        Self { n: one(), d: one() }
    }
    pub fn q(q: Q) -> Self {
        Self::new(if q == 0 { vec![] } else { vec![q] }, one())
    }
    pub fn is_zero(&self) -> bool {
        self.n.is_empty()
    }
    pub fn product(&self, other: &Self) -> Self {
        Self::new(mul(&self.n, &other.n), mul(&self.d, &other.d))
    }
    pub fn quotient(&self, other: &Self) -> Self {
        assert!(!other.is_zero());
        Self::new(mul(&self.n, &other.d), mul(&self.d, &other.n))
    }
    pub fn plus(&self, other: &Self) -> Self {
        if self.is_zero() {
            return other.clone();
        }
        if other.is_zero() {
            return self.clone();
        }
        let mut n = mul(&self.n, &other.d);
        add(&mut n, &mul(&other.n, &self.d));
        Self::new(n, mul(&self.d, &other.d))
    }
    pub fn minus(&self, other: &Self) -> Self {
        self.plus(&other.product(&Self::q(Q::from(-1))))
    }
    pub fn at(&self, e: &Q) -> Q {
        eval(&self.n, e) / eval(&self.d, e)
    }
    pub fn pole(&self) -> usize {
        self.d.iter().position(|x| *x != 0).unwrap()
    }
}
