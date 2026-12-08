//! Independent rational Gram and Cayley evaluation in the native momentum basis.
use rug::Rational;

pub fn radicands(native: &[Rational; 6]) -> [Rational; 4] {
    let [h, s, a, b, c, d] = native.clone();
    let v12: Rational = s.clone() + &a + &c - 2 - &h;
    let v23: Rational = s.clone() + &b + &d - 2 - &h;
    let v34: Rational = a.clone() - 1;
    let v15: Rational = d.clone() - 1;
    let h12: Rational = h.clone() + v12;
    let h23: Rational = h.clone() + v23;
    let first: Rational = h12.clone() * &h23 - s.clone() * &h;
    let second: Rational = first.clone() + s.clone() * 4;
    let r: Rational = h23.clone() - &v15;
    let other: Rational = h12.clone() - &v34;
    let r2: Rational = h23.clone().square() * other.clone().square()
        - 2 * h23.clone() * ((h.clone() - 2) * other - 2 * v15.clone()) * &s
        + h.clone() * (h.clone() - 4) * s.clone().square();
    let r3: Rational = h12.clone().square() * r.clone().square()
        - 2 * h12 * ((h.clone() - 2) * r - 2 * v34) * &s
        + h.clone() * (h.clone() - 4) * s.clone().square();
    let [ta, tb, tc, td] =
        [a.clone(), b.clone(), c.clone(), d.clone()].map(|t| Rational::from(1) - t);
    let pair: Rational = h + 2 - &s - a - b - c - d;
    let zero = Rational::from(0);
    let two = Rational::from(2);
    let matrix = [
        [zero.clone(), s.clone(), ta.clone(), tb.clone()],
        [s, zero, tc.clone(), td.clone()],
        [ta, tc, two.clone(), pair.clone()],
        [tb, td, pair, two],
    ];
    let mut determinant = Rational::from(0);
    for i in 0..4 {
        for j in 0..4 {
            for k in 0..4 {
                if i == j || i == k || j == k {
                    continue;
                }
                let l = 6 - i - j - k;
                let permutation = [i, j, k, l];
                let inversions = permutation
                    .iter()
                    .enumerate()
                    .map(|(t, n)| permutation[t + 1..].iter().filter(|v| *v < n).count())
                    .sum::<usize>();
                let term = matrix[0][i].clone() * &matrix[1][j] * &matrix[2][k] * &matrix[3][l];
                if inversions % 2 == 0 {
                    determinant += term;
                } else {
                    determinant -= term;
                }
            }
        }
    }
    [first * second, determinant, r3, r2]
}

/// A massless bubble followed by one beta integral evaluates two members of
/// the closure independently of the supplied boundary and its differential
/// equations. T1[1] has one massive on-shell line. T1[4] is the massless
/// sunset at timelike external invariant s, continued with log(-s-i0).
pub fn gamma_controls(mt: &Rational, s: &Rational, bits: u32) -> [Vec<rug::Complex>; 2] {
    use rug::{Complex, Float, float::Constant};
    [true, false].map(|on_shell| {
        let scale = if on_shell { mt } else { s };
        let mut first = Float::with_val(bits, scale).ln();
        first += Float::with_val(bits, Constant::Euler);
        first *= -2;
        let phase = if on_shell {
            Float::with_val(bits, 0)
        } else {
            Float::with_val(bits, Constant::Pi) * 2
        };
        let mut log = vec![
            Complex::with_val(bits, 0),
            Complex::with_val(bits, (first, phase)),
        ];
        for n in 2u32..=4 {
            let coefficient = if on_shell {
                (-1i64).pow(n) + (-2i64).pow(n) + 2 + 4i64.pow(n) - 2i64.pow(n) - 3i64.pow(n)
            } else {
                (-2i64).pow(n) + 3 - 3i64.pow(n)
            };
            let z = Float::with_val(bits, n).zeta() * coefficient / n;
            log.push(Complex::with_val(bits, z));
        }
        let mut value = vec![Complex::with_val(bits, if on_shell { 1. } else { -0.5 })];
        for n in 1..=4 {
            let mut v = Complex::with_val(bits, 0);
            for k in 1..=n {
                v += Complex::with_val(bits, &log[k] * &value[n - k]) * k as i32;
            }
            value.push(v / n as i32);
        }
        value
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn native_r2_and_r3_are_related_by_simultaneous_beam_and_top_exchange() {
        let fixture: serde_json::Value = serde_json::from_str(include_str!(
            "../../benchmarks/two-loop-D0409-matched-masters.json"
        ))
        .unwrap();
        let x: [Rational; 6] = fixture["native_event"]["coordinates"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_str().unwrap().parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        let [h, s, a, b, c, d] = x.clone();
        let r = radicands(&x);
        let crossed = radicands(&[h, s, d, c, b, a]);
        assert_eq!(r[3], crossed[2]);
        assert_eq!(r[2], crossed[3]);
        assert_eq!(r[1], crossed[1]);
        assert!(r[3] > 0 && r[1] < 0);
        println!(
            "{}",
            serde_json::json!({"sqrtR2_radicand":r[3].to_string(),"sqrtR2_positive_real":rug::Float::with_val(300,&r[3]).sqrt().to_string(),"sqrtD5_positive_imaginary":rug::Float::with_val(300,-r[1].clone()).sqrt().to_string()})
        );
    }
}
