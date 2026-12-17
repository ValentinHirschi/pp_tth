//! Multiprecision helpers over `numerica::domains::float::Float`: complex numbers, truncated
//! epsilon series and the mathematical constants needed by the elementary cells.
use numerica::domains::float::{Float, FloatLike, Real, RoundingDirection};
use numerica::domains::rational::Rational;

pub type F = Float;

/// Number of series coefficients kept: epsilon^0 .. epsilon^3 of the Feynman-parameter
/// integral J(eps), which gives Laurent orders -1 .. +2 of the cell after Gamma(1+eps)/eps.
pub const NS: usize = 4;

pub fn fr(q: &Rational, prec: u32) -> F {
    Float::from_rational_round(q, prec, RoundingDirection::Nearest)
}
pub fn fi(v: i64, prec: u32) -> F {
    fr(&Rational::new(v, 1), prec)
}
pub fn fq(n: i64, d: i64, prec: u32) -> F {
    fr(&Rational::new(n, d), prec)
}
pub fn abs(x: &F) -> F {
    x.norm()
}
pub fn maxf(a: F, b: F) -> F {
    if a < b { b } else { a }
}
/// 2^-k at precision prec
pub fn pow2m(k: u32, prec: u32) -> F {
    fi(2, prec).pow(k as u64).inv()
}

#[derive(Clone, Debug)]
pub struct C {
    pub re: F,
    pub im: F,
}

impl C {
    pub fn zero(prec: u32) -> C {
        C { re: fi(0, prec), im: fi(0, prec) }
    }
    pub fn real(re: F) -> C {
        let im = re.zero();
        C { re, im }
    }
    pub fn new(re: F, im: F) -> C {
        C { re, im }
    }
    pub fn add(&self, o: &C) -> C {
        C { re: self.re.clone() + &o.re, im: self.im.clone() + &o.im }
    }
    pub fn sub(&self, o: &C) -> C {
        C { re: self.re.clone() - &o.re, im: self.im.clone() - &o.im }
    }
    pub fn mul(&self, o: &C) -> C {
        C {
            re: self.re.clone() * &o.re - self.im.clone() * &o.im,
            im: self.re.clone() * &o.im + self.im.clone() * &o.re,
        }
    }
    pub fn scale(&self, x: &F) -> C {
        C { re: self.re.clone() * x, im: self.im.clone() * x }
    }
    /// max(|re|, |im|)
    pub fn mag(&self) -> F {
        maxf(abs(&self.re), abs(&self.im))
    }
    pub fn set_prec(&mut self, prec: u32) {
        self.re.set_prec(prec);
        self.im.set_prec(prec);
    }
}

/// Truncated power series in epsilon with complex coefficients, length NS.
#[derive(Clone, Debug)]
pub struct Ser(pub Vec<C>);

impl Ser {
    pub fn zero(prec: u32) -> Ser {
        Ser(vec![C::zero(prec); NS])
    }
    pub fn one(prec: u32) -> Ser {
        let mut s = Ser::zero(prec);
        s.0[0].re = fi(1, prec);
        s
    }
    /// gamma + delta*eps (real)
    pub fn lin(gamma: F, delta: F) -> Ser {
        let prec = gamma.prec();
        let mut s = Ser::zero(prec);
        s.0[0].re = gamma;
        s.0[1].re = delta;
        s
    }
    /// 1/(gamma + delta*eps) = (1/gamma) sum_k (-delta/gamma)^k eps^k (real)
    pub fn lin_inv(gamma: &F, delta: &F) -> Ser {
        let prec = gamma.prec();
        let g = gamma.inv();
        let r = -(delta.clone() * &g);
        let mut s = Ser::zero(prec);
        let mut c = g;
        for k in 0..NS {
            s.0[k].re = c.clone();
            c = c * &r;
        }
        s
    }
    pub fn add(&self, o: &Ser) -> Ser {
        Ser(self.0.iter().zip(&o.0).map(|(a, b)| a.add(b)).collect())
    }
    pub fn sub(&self, o: &Ser) -> Ser {
        Ser(self.0.iter().zip(&o.0).map(|(a, b)| a.sub(b)).collect())
    }
    pub fn mul(&self, o: &Ser) -> Ser {
        let prec = self.0[0].re.prec();
        let mut out = Ser::zero(prec);
        for i in 0..NS {
            for j in 0..NS - i {
                out.0[i + j] = out.0[i + j].add(&self.0[i].mul(&o.0[j]));
            }
        }
        out
    }
    pub fn scale(&self, x: &F) -> Ser {
        Ser(self.0.iter().map(|a| a.scale(x)).collect())
    }
    pub fn scale_c(&self, x: &C) -> Ser {
        Ser(self.0.iter().map(|a| a.mul(x)).collect())
    }
    /// exp of a series whose constant term is zero (checked)
    pub fn exp0(&self) -> Ser {
        assert!(self.0[0].re.is_fully_zero() && self.0[0].im.is_fully_zero(), "exp0 needs zero constant term");
        let prec = self.0[0].re.prec();
        let mut out = Ser::zero(prec);
        out.0[0].re = fi(1, prec);
        for n in 1..NS {
            let mut acc = C::zero(prec);
            for k in 1..=n {
                acc = acc.add(&self.0[k].mul(&out.0[n - k]).scale(&fi(k as i64, prec)));
            }
            out.0[n] = acc.scale(&fi(n as i64, prec).inv());
        }
        out
    }
    pub fn mag(&self) -> F {
        let mut m = self.0[0].mag();
        for c in &self.0[1..] {
            m = maxf(m, c.mag());
        }
        m
    }
}

/// Constants at one working precision.
#[derive(Clone, Debug)]
pub struct Consts {
    pub prec: u32,
    pub pi: F,
    pub euler: F,
    pub ln2: F,
    pub zeta2: F,
    pub zeta3: F,
    /// Gamma(1+eps) = sum_k gamma1[k] eps^k, k = 0..3
    pub gamma1: Vec<F>,
}

/// zeta(3) = (5/2) sum_{n>=1} (-1)^(n+1) / (n^3 binom(2n,n)), terms decrease by about 1/4.
pub fn zeta3(prec: u32) -> F {
    let mut sum = fi(0, prec);
    let mut binom = fi(1, prec); // binom(2n, n), n = 0
    let tiny = pow2m(prec + 8, prec);
    for n in 1..(prec as i64 + 64) {
        // binom(2n,n) = binom(2n-2,n-1) * (2n)(2n-1)/n^2
        binom = binom * &fq((2 * n) * (2 * n - 1), n * n, prec);
        let n3 = fi(n * n * n, prec);
        let term = (n3 * &binom).inv();
        if n % 2 == 1 {
            sum = sum + &term;
        } else {
            sum = sum - &term;
        }
        if term < tiny {
            break;
        }
    }
    sum * &fq(5, 2, prec)
}

impl Consts {
    pub fn new(prec: u32) -> Consts {
        let one = fi(1, prec);
        let pi = one.pi();
        let euler = one.euler();
        let ln2 = fi(2, prec).log();
        let zeta2 = pi.clone() * &pi / &fi(6, prec);
        let zeta3 = zeta3(prec);
        // log Gamma(1+eps) = -gamma eps + zeta2/2 eps^2 - zeta3/3 eps^3
        let mut l = Ser::zero(prec);
        l.0[1].re = -euler.clone();
        l.0[2].re = zeta2.clone() / &fi(2, prec);
        l.0[3].re = -(zeta3.clone() / &fi(3, prec));
        let g = l.exp0();
        let gamma1 = g.0.iter().map(|c| c.re.clone()).collect();
        Consts { prec, pi, euler, ln2, zeta2, zeta3, gamma1 }
    }
    /// log Gamma(1 - k eps) - log Gamma(1) as a series (k real factor), k = 1 or 2.
    pub fn lgamma_one_minus(&self, k: i64) -> Ser {
        let p = self.prec;
        let kk = fi(k, p);
        let mut l = Ser::zero(p);
        // log Gamma(1-x) = gamma x + zeta2/2 x^2 + zeta3/3 x^3
        l.0[1].re = self.euler.clone() * &kk;
        l.0[2].re = self.zeta2.clone() / &fi(2, p) * &kk * &kk;
        l.0[3].re = self.zeta3.clone() / &fi(3, p) * &kk * &kk * &kk;
        l
    }
    /// log Gamma(3/2 - eps) - log Gamma(3/2) = sum_{k>=1} psi^(k-1)(3/2) (-eps)^k / k!
    pub fn lgamma_three_halves_minus(&self) -> Ser {
        let p = self.prec;
        let psi0 = fi(2, p) - &self.euler - &(fi(2, p) * &self.ln2);
        let psi1 = fi(3, p) * &self.zeta2 - &fi(4, p);
        let psi2 = -(fi(2, p) * &(fi(7, p) * &self.zeta3 - &fi(8, p)));
        let mut l = Ser::zero(p);
        l.0[1].re = -psi0;
        l.0[2].re = psi1 / &fi(2, p);
        l.0[3].re = -(psi2 / &fi(6, p));
        l
    }
    /// log Gamma(1/2 + eps) - log Gamma(1/2) = sum_k psi^(k-1)(1/2) eps^k / k!
    pub fn lgamma_half_plus(&self) -> Ser {
        let p = self.prec;
        let psi0 = -(self.euler.clone() + &(fi(2, p) * &self.ln2));
        let psi1 = fi(3, p) * &self.zeta2;
        let psi2 = -(fi(14, p) * &self.zeta3);
        let mut l = Ser::zero(p);
        l.0[1].re = psi0;
        l.0[2].re = psi1 / &fi(2, p);
        l.0[3].re = psi2 / &fi(6, p);
        l
    }
    /// Cell from the Feynman-parameter integral: Gamma(1+eps)/eps * J(eps).
    /// Returns Laurent coefficients for eps^-1 .. eps^2 (NS entries).
    pub fn cell_from_j(&self, j: &Ser) -> Vec<C> {
        let p = self.prec;
        (0..NS)
            .map(|n| {
                let mut acc = C::zero(p);
                for k in 0..=n {
                    acc = acc.add(&j.0[n - k].scale(&self.gamma1[k]));
                }
                acc
            })
            .collect()
    }
}
