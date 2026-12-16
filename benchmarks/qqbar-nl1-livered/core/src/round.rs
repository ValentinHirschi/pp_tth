//! Certified binary64 rounding of exact (or enclosed) rationals, no decimal intermediate.
use crate::util::*;
use numerica::domains::float::{Float, RealLike, RoundingDirection};
use numerica::domains::rational::Rational;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Mode {
    NearestEven,
    TowardZero,
}

/// exact rational of a finite binary64
pub fn q_of(f: f64) -> Rational {
    Rational::try_from(f).expect("finite binary64")
}

/// round x to binary64 in `mode` via Numerica (MPFR-backed) at 53 bits, then verify independently by exact
/// neighbour comparison. Returns (value, |x - value| / |x|) or an error for overflow/subnormal range.
pub fn round(x: &Rational, mode: Mode) -> Result<f64, String> {
    if x.is_zero() {
        return Ok(0.0);
    }
    let dir = match mode {
        Mode::NearestEven => RoundingDirection::Nearest,
        Mode::TowardZero => {
            if x.is_negative() { RoundingDirection::Up } else { RoundingDirection::Down }
        }
    };
    let f = Float::from_rational_round(x, 53, dir).to_f64();
    if !f.is_finite() || f == 0.0 || f.abs() < f64::MIN_POSITIVE {
        return Err(format!("out of normal binary64 range: {x}"));
    }
    // independent exact verification
    let fq = q_of(f);
    let (up, dn) = (q_of(f.next_up()), q_of(f.next_down()));
    let d0 = (&fq - x).abs();
    match mode {
        Mode::NearestEven => {
            let (du, dd) = ((&up - x).abs(), (&dn - x).abs());
            if du < d0 || dd < d0 {
                return Err("rounding verification failed: not nearest".into());
            }
            if (du == d0 || dd == d0) && f.to_bits() & 1 == 1 {
                return Err("rounding verification failed: tie not to even".into());
            }
        }
        Mode::TowardZero => {
            let away = q_of(if x.is_negative() { f.next_down() } else { f.next_up() });
            if fq.abs() > x.abs() || !(away.abs() > x.abs()) || (fq.is_negative() != x.is_negative()) {
                return Err("rounding verification failed: toward zero".into());
            }
        }
    }
    Ok(f)
}

/// relative distance (as f64) of x to the nearest binary64 rounding boundary (midpoint for nearest,
/// representable value for toward-zero); used to certify that an enclosure cannot change the bits
pub fn boundary_margin(x: &Rational, f: f64, mode: Mode) -> f64 {
    if x.is_zero() {
        return f64::INFINITY;
    }
    let fq = q_of(f);
    let half = rq(1, 2);
    let bounds: Vec<Rational> = match mode {
        Mode::NearestEven => vec![&(&fq + &q_of(f.next_up())) * &half, &(&fq + &q_of(f.next_down())) * &half],
        Mode::TowardZero => vec![fq.clone(), q_of(if x.is_negative() { f.next_down() } else { f.next_up() })],
    };
    let ax = x.abs();
    bounds.iter().map(|b| ((b - x).abs() / &ax).to_f64()).fold(f64::INFINITY, f64::min)
}
