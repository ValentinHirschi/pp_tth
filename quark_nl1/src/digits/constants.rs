//! The mathematical constants of the assembly against a second calculation with exact fractions.
use crate::assembly::num::*;

/// Euler-Maclaurin for zeta(s), n terms, m Bernoulli corrections
fn em(s: i64, n: i64, m: usize) -> Q {
    let mut b: Vec<Q> = vec![qi(1)];
    for i in 1..=2 * m as i64 {
        let mut c = qi(1);
        let mut t = zero();
        for j in 0..i {
            t = &t + &(&c * &b[j as usize]);
            c = &(&c * &qi(i + 1 - j)) / &qi(j + 1);
        }
        b.push(&t.neg() / &qi(i + 1));
    }
    let p = |x: i64, k: i64| {
        let mut r = qi(1);
        for _ in 0..k {
            r = &r / &qi(x);
        }
        r
    };
    let mut z = zero();
    for k in 1..n {
        z = &z + &p(k, s);
    }
    z = &(&z + &(&p(n, s - 1) / &qi(s - 1))) + &(&p(n, s) / &qi(2));
    let mut f = qi(s);
    let mut fact = qi(2);
    for j in 1..=m as i64 {
        z = &z + &(&(&(&b[2 * j as usize] / &fact) * &f) * &p(n, s + 2 * j - 1));
        f = &(&f * &qi(s + 2 * j - 1)) * &qi(s + 2 * j);
        fact = &(&fact * &qi(2 * j + 1)) * &qi(2 * j + 2);
    }
    z
}

pub(super) fn agree(n: usize) -> Result<bool, String> {
    let at = |n: i64| {
        let mut s = zero();
        let mut t = q(1, n);
        let mut k = 1;
        for _ in 0..200 {
            s = &s + &(&t / &qi(k));
            t = &t * &q(-1, n * n);
            k += 2;
        }
        s
    }; // Gauss: 48 atan(1/18)+32 atan(1/57)-20 atan(1/239)
    let p = &(&(&at(18) * &qi(48)) + &(&at(57) * &qi(32))) - &(&at(239) * &qi(20));
    let tol = pow10((n + 10) as u32).inv();
    let close = |a: &Q, b: &Q| (a - b).abs() <= tol;
    let [z2, z3, z4] = [2, 3, 4].map(|s| em(s, 70, 66));
    // Test the Gamma function quotients of the program too. With the Euler term cancelled,
    // exp(gamma e) Gamma(1+e) has these three nontrivial coefficients.
    let gamma = crate::assembly::consts::gprod(&[(1, 1)], &[], 1);
    Ok(close(pi(), &p)
        && close(&zeta(2), &z2)
        && close(&zeta(3), &z3)
        && close(&zeta(4), &z4)
        && close(&gamma.at(2)?.re.v, &(&z2 / &qi(2)))
        && close(&gamma.at(3)?.re.v, &(&z3 / &qi(-3)))
        && close(
            &gamma.at(4)?.re.v,
            &(&(&z4 / &qi(4)) + &(&(&z2 * &z2) / &qi(8))),
        ))
}

#[test]
fn agrees_at_tightest_threshold() {
    assert!(agree(super::MAX).unwrap());
}
