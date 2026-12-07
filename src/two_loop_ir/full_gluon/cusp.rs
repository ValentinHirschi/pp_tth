//! Timelike two-loop cusp and three-parton function on β=η−iπ, η>0.
//! MPFR resolves cancellations at the Coulomb threshold. The rearrangement
//! in coth(η)−1 retains the power-suppressed terms at high energy.
use super::{C64, CA, CUSP1};
use rug::{Complex, Float, float::Constant};

/// Li₃(exp(−u)), u>0. Expand in x for small x, and in log(x) near x=1
/// (Jonquière's expansion has convergence radius 2π).
fn trilog(u: &Float, x: &Float, z2: &Float, z3: &Float) -> Float {
    let bits = u.prec();
    let small = Float::with_val(bits, 1) >> bits;
    if u >= &0.5 {
        let mut sum = x.clone();
        let mut power = x.clone();
        for k in 2u32.. {
            power *= x;
            let k = u64::from(k);
            let term = power.clone() / (k * k * k);
            sum += &term;
            if term < small {
                break;
            }
        }
        return sum;
    }
    let mut sum = z3.clone() - u.clone() * z2;
    let mut series = u.clone().square() / 2u32;
    sum += series.clone() * (Float::with_val(bits, 1.5) - u.clone().ln());
    let neg_u = -u.clone();
    for k in 3i32.. {
        series *= &neg_u;
        series /= k;
        if k == 3 || k % 2 == 0 {
            let term = Float::with_val(bits, 3 - k).zeta() * &series;
            sum += &term;
            if term.abs() < small {
                break;
            }
        }
    }
    sum
}

/// (γ₁,cusp(β), g(β)). γ₁ multiplies (αs/(4π))².
pub(super) fn timelike(eta: f64) -> (C64, C64) {
    let bits = 160 + 2 * (-eta.log2()).max(0.).ceil() as u32;
    let u = Float::with_val(bits, 2. * eta);
    let x = (-u.clone()).exp();
    let one_minus_x = -(-u.clone()).exp_m1();
    let log = one_minus_x.clone().ln();
    let t = (x.clone() * 2u32) / one_minus_x;
    let pi = Float::with_val(bits, Constant::Pi);
    let z2 = pi.clone().square() / 6u32;
    let z3 = Float::with_val(bits, Float::zeta_u(3));
    let li2 = x.clone().li2();
    let li3 = trilog(&u, &x, &z2, &z3);
    let b = Complex::with_val(bits, (eta, -pi));
    let b2 = b.clone().square();
    let b3 = b2.clone() * &b / 3u32;
    let blog = b.clone() * &log * 2u32;
    let f1 = b.clone() * &li2 + &li3 - &z3 + b.clone() * &z2 + &b3;
    let f2 = -blog.clone() + &li2 - (b.clone() + 1u32) * &z2 - &b2 - &b3;
    let base = (b.clone() + 1u32) * &li2 + &li3 - &blog;
    let f = base + (f1.clone() * 2u32 + f2) * &t + f1 * t.clone().square();
    let g0 = blog - &li2;
    let g = g0.clone() + (b2 + g0 + &z2) * &t;
    let cusp = b * (t + 1u32) * CUSP1 + f * (8. * CA);
    let convert = |v: Complex| C64::new(v.real().to_f64(), v.imag().to_f64());
    (convert(cusp), convert(g))
}
