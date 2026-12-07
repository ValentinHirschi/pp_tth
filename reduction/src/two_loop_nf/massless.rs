//! Covariant tensor reduction of signed numerator pinches in the massless kite.
use super::{IndexAt, IndexRules, MASSLESS_PRODUCT, MASSLESS_SUNRISE, Powers, Row, Sector, Zp};
use std::collections::BTreeMap;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
use symbolica::domains::{Field, Ring, RingOps};
use symbolica::prelude::Integer;

pub(super) type Polynomial = BTreeMap<[i16; 5], Zp>;
pub(super) fn variable(f: &Zp64, axis: usize, power: i16) -> Polynomial {
    let mut n = [0; 5];
    n[axis] = power;
    Polynomial::from([(n, f.one())])
}
pub(super) fn plus(f: &Zp64, a: &Polynomial, b: &Polynomial, scale: Zp) -> Polynomial {
    let mut result = a.clone();
    for (k, v) in b {
        f.add_mul_assign(result.entry(*k).or_insert_with(|| f.zero()), &scale, v);
    }
    result.retain(|_, v| !f.is_zero(v));
    result
}
pub(super) fn times(f: &Zp64, a: &Polynomial, b: &Polynomial) -> Polynomial {
    let mut result = Polynomial::new();
    for (x, u) in a {
        for (y, v) in b {
            let key = std::array::from_fn(|i| x[i] + y[i]);
            f.add_mul_assign(result.entry(key).or_insert_with(|| f.zero()), u, v);
        }
    }
    result.retain(|_, v| !f.is_zero(v));
    result
}
fn power(f: &Zp64, base: &Polynomial, n: u16) -> Polynomial {
    let mut r = Polynomial::from([([0; 5], f.one())]);
    for _ in 0..n {
        r = times(f, &r, base);
    }
    r
}
fn scalar_power(f: &Zp64, mut v: Zp, n: i16) -> Result<Zp, String> {
    if n < 0 {
        if f.is_zero(&v) {
            return Err("vanishing tensor Gram invariant".into());
        }
        v = f.inv(&v);
    }
    Ok(f.pow(&v, u64::from(n.unsigned_abs())))
}
/// A=u², B=(u-P)², C=k², E=(k+q)² and s=q². Average
/// (A+Q² ± 2u.Q)^r over the D−1 directions orthogonal to P.
fn moment(f: &Zp64, d: Zp, r: u16, central: bool) -> Result<Polynomial, String> {
    let one = f.one();
    let half = f.inv(&f.to_element(2));
    let quarter = f.mul(&half, &half);
    let a = variable(f, 0, 1);
    let b = variable(f, 1, 1);
    let c = variable(f, 2, 1);
    let e = variable(f, 3, 1);
    let s = variable(f, 4, 1);
    let (p2, inv_p2, q2, u, sign) = if central {
        (
            &s,
            variable(f, 4, -1),
            &c,
            plus(f, &plus(f, &c, &s, one), &e, f.neg(&one)),
            f.neg(&one),
        )
    } else {
        (
            &c,
            variable(f, 2, -1),
            &s,
            plus(f, &plus(f, &e, &c, f.neg(&one)), &s, f.neg(&one)),
            one,
        )
    };
    let z = plus(f, &plus(f, &a, p2, one), &b, f.neg(&one));
    let projection = times(f, &times(f, &z, &u), &inv_p2);
    let centre = plus(f, &plus(f, &a, q2, one), &projection, f.mul(&sign, &half));
    let v2 = plus(
        f,
        &plus(f, &Polynomial::new(), &a, f.to_element(4)),
        &times(f, &times(f, &z, &z), &inv_p2),
        f.neg(&one),
    );
    let w2 = plus(
        f,
        q2,
        &times(f, &times(f, &u, &u), &inv_p2),
        f.neg(&quarter),
    );
    let transverse = times(f, &v2, &w2);
    let mut result = Polynomial::new();
    let mut weight = one;
    for j in 0..=r / 2 {
        let term = times(f, &power(f, &centre, r - 2 * j), &power(f, &transverse, j));
        result = plus(f, &result, &term, weight);
        if j < r / 2 {
            // C(r,2j+2)(2j+1)!! divided by its j counterpart.
            let top = f.mul(
                &f.to_element(u64::from(r - 2 * j)),
                &f.to_element(u64::from(r - 2 * j - 1)),
            );
            let angular = f.add(&f.sub(&d, &one), &f.to_element(u64::from(2 * j)));
            let den = f.mul(&f.to_element(u64::from(2 * j + 2)), &angular);
            if f.is_zero(&den) {
                return Err("singular transverse bubble moment".into());
            }
            weight = f.mul(&weight, &f.div(&top, &den));
        }
    }
    Ok(result)
}

impl IndexAt<'_> {
    pub(super) fn signed_massless_pinch(&mut self, n: Powers) -> Result<Row, String> {
        let f = self.field.clone();
        let s = self.point[1];
        let [mut a, mut b, mut c, mut d, e] = n;
        let central = e <= 0;
        if central && [a, b, c, d].iter().any(|&x| x <= 0)
            || !central && (a <= 0 && b <= 0 || c <= 0 && d <= 0)
        {
            self.zero_integrals += 1;
            return Ok(Row::new());
        }
        if !central {
            if c > 0 && d > 0 {
                std::mem::swap(&mut a, &mut c);
                std::mem::swap(&mut b, &mut d);
            }
            if d > 0 {
                std::mem::swap(&mut a, &mut b);
                std::mem::swap(&mut c, &mut d);
            }
            if c <= 0 || d > 0 {
                return Err(format!("no two-propagator tensor subloop in {n:?}"));
            }
        }
        let r = if central {
            e.unsigned_abs()
        } else {
            d.unsigned_abs()
        };
        let moments = moment(&f, self.point[0], r, central)?;
        let shifted = f.sub(&f.to_element(2), &f.div(&self.point[0], &f.to_element(2)));
        let mut result = f.zero();
        for ([i, j, h, t, external], coeff) in moments {
            let (inner_a, inner_b) = if central {
                (a - i, b - j)
            } else {
                (c - i, e - j)
            };
            if inner_a <= 0 || inner_b <= 0 {
                continue;
            }
            let inner = self.bubble_steps(
                f.one(),
                f.one(),
                inner_a - 1,
                inner_b - 1,
                if central { s } else { f.one() },
            )?;
            let outer = if central {
                if c - h <= 0 || d - t <= 0 {
                    continue;
                }
                self.bubble_steps(f.one(), f.one(), c - h - 1, d - t - 1, s)?
            } else {
                if b - t <= 0 {
                    continue;
                }
                self.bubble_steps(
                    shifted,
                    f.one(),
                    a - h + inner_a + inner_b - 2,
                    b - t - 1,
                    s,
                )?
            };
            let term = f.mul(&f.mul(&inner, &outer), &scalar_power(&f, s, external)?);
            f.add_mul_assign(&mut result, &term, &coeff);
        }
        if f.is_zero(&result) {
            Ok(Row::new())
        } else {
            Ok(Row::from([(
                if central {
                    MASSLESS_PRODUCT
                } else {
                    MASSLESS_SUNRISE
                },
                result,
            )]))
        }
    }
}

/// (B(s)^2, off-shell massless sunset), in the five-propagator routing
/// k²,(k+q)²,l²,(l+q)²,(k−l)². Reversing q matches the minus-p routing.
pub struct MasslessKite {
    rules: IndexRules,
}
impl MasslessKite {
    pub fn new() -> Result<Self, String> {
        Ok(Self {
            rules: IndexRules::new(&Sector::Kite { massive: false }.source(None))?,
        })
    }
    pub const fn basis() -> [Powers; 2] {
        [MASSLESS_PRODUCT, MASSLESS_SUNRISE]
    }
    pub fn sample(
        &self,
        prime: u64,
        d: u64,
        s: u64,
        targets: &[Powers],
    ) -> Result<Vec<[u64; 2]>, String> {
        if !(3..(1u64 << 63)).contains(&prime)
            || !Integer::from(prime).is_prime(0)
            || d >= prime
            || s == 0
            || s >= prime
        {
            return Err("expected a prime field and regular canonical d,s".into());
        }
        let f = Zp64::new(prime);
        let mut index = IndexAt::new(
            Sector::Kite { massive: false },
            &self.rules,
            f.clone(),
            [f.to_element(d), f.to_element(s)],
        );
        targets
            .iter()
            .map(|&n| {
                let v = index.reduce(n)?;
                Ok(Self::basis().map(|k| v.get(&k).map_or(0, |y| f.from_element(y))))
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn central_linear_and_quadratic_numerator_factorized_bubble_moments() -> Result<(), String> {
        let oracle = MasslessKite::new()?;
        let prime = 1009;
        let (d, s) = (11, 19);
        let f = Zp64::new(prime);
        let v = oracle.sample(
            prime,
            d,
            s,
            &[[1, 1, 1, 1, -1], [1, 1, 1, 1, -2], [0, 1, 1, 1, -1]],
        )?;
        let e = |x| f.to_element(x);
        assert_eq!(v[0], [f.from_element(&f.neg(&f.div(&e(s), &e(2)))), 0]);
        assert_eq!(
            v[1],
            [f.from_element(&f.div(&e(d * s * s), &e(4 * (d - 1)))), 0]
        );
        assert_eq!(v[2], [0, 0]);
        Ok(())
    }
}
