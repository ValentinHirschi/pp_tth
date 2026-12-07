//! Bare transverse gluon form factors, per T_F and before the loop measure.

/// Equal-mass quark vacuum polarization in the ordered basis A0, B0(s).
/// Rows are Taylor powers ε⁰ through ε⁴ at D=4−2ε with s in units of m².
pub fn massive_vacuum_coefficients(s: f64) -> Result<[[f64; 2]; 5], String> {
    if !s.is_finite() || s <= 0. {
        return Err("the timelike vacuum polarization requires positive finite s/m²".into());
    }
    Ok(std::array::from_fn(|n| {
        let inv_dminus1 = (2.0_f64 / 3.).powi(n as i32) / 3.;
        let ratio = if n == 0 {
            2. * inv_dminus1
        } else {
            -inv_dminus1
        };
        [4. * ratio / s, -2. * ratio - 8. * inv_dminus1 / s]
    }))
}

/// Gauge-completed massive self-energy plus three-gluon triangle when H
/// radiates from the open top line. Columns are A0, B0(s), C0(0,0,s).
/// The D-dimensional coefficients are 12(D−2)/[(D−1)s],
/// 2(D−4)/[(D−2)(D−1)]−24/[(D−1)s], and −8/(D−2), in units m²=1.
pub fn open_line_top_coefficients(s: f64) -> Result<[[f64; 3]; 5], String> {
    if !s.is_finite() || s <= 0. {
        return Err("the massive gluon form factor requires positive finite s/m²".into());
    }
    let inverse = |n: usize| (2.0_f64 / 3.).powi(n as i32) / 3.;
    Ok(std::array::from_fn(|n| {
        let x = inverse(n);
        let ratio = if n == 0 { 2. * x } else { -x };
        let massless = -2. * (0..n).map(inverse).sum::<f64>();
        [12. * ratio / s, massless - 24. * x / s, -4.]
    }))
}
