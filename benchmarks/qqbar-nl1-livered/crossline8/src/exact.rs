//! Exact layer: numerica Rational, exact four-vectors as integer combinations of the external momenta p1..p4,
//! exact Minkowski products through the exact Gram matrix, and a verified single rounding Rational -> binary64.
pub use numerica::domains::integer::Integer;
pub use numerica::domains::rational::Rational;
use sha2::{Digest, Sha256};

pub fn q(n: i64) -> Rational {
    Rational::from(n)
}
pub fn qq(n: i64, d: i64) -> Rational {
    Rational::new(Integer::from(n), Integer::from(d))
}
pub fn rz() -> Rational {
    Rational::zero()
}

/// canonical "NUM/DEN" string of an exact rational (DEN > 0, reduced, "/1" kept)
pub fn rstr(x: &Rational) -> String {
    format!("{}/{}", x.numerator(), x.denominator())
}

pub fn sha_hex(b: &[u8]) -> String {
    let mut h = Sha256::new();
    h.update(b);
    h.finalize().iter().map(|x| format!("{x:02x}")).collect()
}

fn ex(f: f64) -> Rational {
    Rational::try_from(f).expect("finite binary64")
}

/// nearest binary64 (ties to even), verified exactly against both neighbours
pub fn round1(x: &Rational) -> f64 {
    if x.is_zero() {
        return 0.0;
    }
    let mut f = x.to_f64();
    if !f.is_finite() {
        panic!("rational out of binary64 range");
    }
    loop {
        let d0 = (x.clone() - &ex(f)).abs();
        let up = f.next_up();
        let dn = f.next_down();
        let du = (x.clone() - &ex(up)).abs();
        let dd = (x.clone() - &ex(dn)).abs();
        if du < d0 {
            f = up;
            continue;
        }
        if dd < d0 {
            f = dn;
            continue;
        }
        if du == d0 && f.to_bits() & 1 == 1 {
            return up;
        }
        if dd == d0 && f.to_bits() & 1 == 1 {
            return dn;
        }
        return f;
    }
}

/// exact four-vector: integer combination of p1, p2, p3, p4 (p5 = p1 + p2 - p3 - p4)
pub type XV = [i64; 4];
pub const P5: XV = [1, 1, -1, -1];

pub fn xadd(a: &XV, b: &XV) -> XV {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]]
}
pub fn xsub(a: &XV, b: &XV) -> XV {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]]
}
pub fn xscl(a: &XV, s: i64) -> XV {
    [a[0] * s, a[1] * s, a[2] * s, a[3] * s]
}
pub fn xunit(i: usize) -> XV {
    let mut v = [0; 4];
    v[i] = 1;
    v
}

/// exact Gram matrix G_ij = p_i.p_j (GeV^2) of p1..p4
#[derive(Clone, Debug)]
pub struct Gram {
    pub g: [[Rational; 4]; 4],
}
impl Gram {
    pub fn dot(&self, a: &XV, b: &XV) -> Rational {
        let mut s = rz();
        for i in 0..4 {
            if a[i] == 0 {
                continue;
            }
            for j in 0..4 {
                if b[j] == 0 {
                    continue;
                }
                s = s + &(self.g[i][j].clone() * &q(a[i] * b[j]));
            }
        }
        s
    }
}
