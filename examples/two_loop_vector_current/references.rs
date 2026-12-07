use super::{C64, Result};
use rug::{Float, float::Constant};
use std::array;

// Independent evaluation of the fully reduced [B²,S/s] correlator,
// directly at finite D. Interpolate ε times this function to extract its
// Laurent coefficients without using the connected kite or its expansion.
fn fixed_regulator(e: &Float) -> Float {
    let bits = e.prec();
    let d: Float = Float::with_val(bits, 4) - e.clone() * 2i32;
    let half: Float = Float::with_val(bits, &d) / 2i32;
    let g = |a: Float, b: Float| {
        let ab = a.clone() + &b;
        (ab.clone() - &half).gamma() * (half.clone() - &a).gamma() * (half.clone() - &b).gamma()
            / (a.gamma() * b.gamma() * (d.clone() - ab).gamma())
    };
    let b = g(Float::with_val(bits, 1), Float::with_val(bits, 1));
    let p = b.clone() * &b;
    let u = b * g(Float::with_val(bits, 1), e.clone());
    let a: Float = -(d.clone().square() - d.clone() * 7i32 + 16i32) / (d.clone() - 4i32);
    let c = (d.clone() - 3) * (d.clone().square() - d.clone() * 4 + 8) * 4
        / (d.clone() - 4i32).square();
    let scale = (Float::with_val(bits, Constant::Euler) * e * 2i32).exp();
    (d.clone() - 2) * 2 / (d - 1) * (a * p + c * u) * scale * e
}

pub(super) fn fit(bits: u32, shift: u32) -> [f64; 4] {
    const M: usize = 9;
    let x: [Float; M] = array::from_fn(|j| Float::with_val(bits, 1) / (1u64 << (j as u32 + shift)));
    let mut y = x.each_ref().map(fixed_regulator);
    for k in 1..M {
        for i in (k..M).rev() {
            y[i] = (y[i].clone() - &y[i - 1]) / (x[i].clone() - &x[i - k]);
        }
    }
    let mut coeff = vec![y[M - 1].clone()];
    for j in (0..M - 1).rev() {
        let mut next = vec![Float::new(bits); coeff.len() + 1];
        next[0] = y[j].clone();
        for (k, v) in coeff.iter().enumerate() {
            next[k] -= v * &x[j];
            next[k + 1] += v;
        }
        coeff = next;
    }
    array::from_fn(|i| coeff[i].to_f64())
}

// Euclidean {γa,γb}=2δab in D=4,6,8. Products are evaluated using
// explicit Jordan–Wigner Clifford matrices; normalize their trace to 4.
fn slash(v: &[f64], x: &[C64]) -> Vec<C64> {
    let mut out = vec![C64::default(); x.len()];
    for (basis, amp) in x.iter().enumerate() {
        for (j, pair) in v.chunks_exact(2).enumerate() {
            let bit = 1usize << j;
            let before = if (basis & (bit - 1)).count_ones() % 2 == 0 {
                1.
            } else {
                -1.
            };
            let after = if basis & bit == 0 { 1. } else { -1. };
            out[basis ^ bit] += *amp * C64::new(pair[0], after * pair[1]) * before;
        }
    }
    out
}
fn trace(vectors: &[&[f64]]) -> f64 {
    let n = 1 << (vectors[0].len() / 2);
    let mut tr = 0.;
    for i in 0..n {
        let mut basis = vec![C64::default(); n];
        basis[i] = C64::new(1., 0.);
        for v in vectors.iter().rev() {
            basis = slash(v, &basis);
        }
        tr += basis[i].re;
    }
    tr * 4. / n as f64
}
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
pub(super) fn trace_check() -> Result<f64> {
    let mut worst = 0.0_f64;
    for d in [4usize, 6, 8] {
        let basis = (0..d)
            .map(|j| (0..d).map(|i| f64::from(i == j)).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        let k = (0..d)
            .map(|i| ((2 * i + 1) as f64).cos())
            .collect::<Vec<_>>();
        let l = (0..d)
            .map(|i| ((3 * i + 2) as f64).sin())
            .collect::<Vec<_>>();
        let p = (0..d)
            .map(|i| ((5 * i + 3) as f64).sin())
            .collect::<Vec<_>>();
        let upper = k.iter().zip(&p).map(|(a, b)| a - b).collect::<Vec<_>>();
        let lower = l.iter().zip(&p).map(|(a, b)| a - b).collect::<Vec<_>>();
        let mut actual = [0.; 4];
        for a in &basis {
            for m in &basis {
                actual[0] += trace(&[m, &k, a, &l, m, &lower, a, &upper]);
                actual[1] += trace(&[m, &k, a, &l, a, &k, m, &upper]);
            }
            actual[2] += trace(&[&p, &k, a, &l, &p, &lower, a, &upper]);
            actual[3] += trace(&[&p, &k, a, &l, a, &k, &p, &upper]);
        }
        let (a, b, c, e) = (
            dot(&k, &k),
            dot(&upper, &upper),
            dot(&l, &l),
            dot(&lower, &lower),
        );
        let (kl, kl2, k_k, l_l, k_l, l_k) = (
            dot(&k, &l),
            dot(&upper, &lower),
            dot(&k, &upper),
            dot(&l, &lower),
            dot(&k, &lower),
            dot(&l, &upper),
        );
        let d = d as f64;
        let expected = [
            4. * (d - 2.) * (-(d - 4.) * (kl * kl2 + k_k * l_l) + (d - 8.) * k_l * l_k),
            4. * (d - 2.).powi(2) * (2. * kl * k_k - a * l_k),
            4. * (2. - d) * (a * c * kl2 - a * e * l_k - b * c * k_l + b * e * kl),
            4. * (2. - d) * (a * (a - b) * l_k - 2. * b * dot(&k, &p) * kl),
        ];
        for (v, w) in actual.into_iter().zip(expected) {
            let error = (v - w).abs() / (1. + w.abs());
            worst = worst.max(error);
            if !error.is_finite() || error > 5e-12 {
                return Err(format!("D={d} Dirac trace {v} != {w}").into());
            }
        }
    }
    Ok(worst)
}
