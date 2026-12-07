use super::{controls::Result, integrals};
use pp_tth::{
    amplitude::C64, two_loop::double_polarization::closed_higgs::ClosedHiggsComptonMasters,
};
use std::{array, f64::consts::PI};
const EULER: f64 = 0.577_215_664_901_532_9;
const ZETA3: f64 = 1.202_056_903_159_594_2;
// The off-shell triangle is below all massive thresholds. The second
// integration supplies a direct unprojected Hgg numerator in addition
// to the scalar corner. x0+x1+x2=1 and F=1−t x1 x2−h x0 x2.
fn integrate(t: [f64; 2], h: f64, n: usize) -> ([[f64; 6]; 4], [[f64; 3]; 2]) {
    let rule = integrals::gauss_rule(n);
    let mut cells = [[0.; 6]; 4];
    let mut f = [[0.; 3]; 2];
    let z2 = PI * PI / 12.;
    let gamma = [
        1.,
        -EULER,
        EULER * EULER / 2. + z2,
        -EULER.powi(3) / 6. - EULER * z2 - ZETA3 / 3.,
    ];
    for n in 0..4 {
        cells[n][0] = gamma[..=n].iter().sum();
    }
    for (col, v) in [(1, h), (2, t[0]), (4, t[1])] {
        cells[0][col] = 1.;
        for &(x, w) in &rule {
            let l = -EULER - (-v * x * (1. - x)).ln_1p();
            for (i, value) in [l, l * l / 2. + z2, l.powi(3) / 6. + l * z2 - ZETA3 / 3.]
                .into_iter()
                .enumerate()
            {
                cells[i + 1][col] += w * value;
            }
        }
    }
    for a in 0..2 {
        for &(x0, w0) in &rule {
            for &(y, w1) in &rule {
                let x2 = (1. - x0) * y;
                let x1 = (1. - x0) * (1. - y);
                let delta = -t[a] * x1 * x2 - h * x0 * x2;
                let l = -EULER - delta.ln_1p();
                let weight = w0 * w1 * (1. - x0) / (1. + delta);
                for (i, value) in [1., l, l * l / 2. + z2].into_iter().enumerate() {
                    cells[i + 1][3 + 2 * a] -= weight * value;
                    // Shifting l→k−(x1+x2)p−x2 r in the unreduced trace
                    // leaves 1−4x0x2 on r^μ p^ν. The two colour traces
                    // contribute equally and the closed-loop sign reverses C0.
                    f[a][i] += weight * 8. * (1. - 4. * x0 * x2) * value;
                }
            }
        }
    }
    (cells, f)
}

pub(super) fn scalar_input(
    t: [f64; 2],
    h: f64,
) -> Result<(ClosedHiggsComptonMasters, [[f64; 3]; 2])> {
    let mut old = integrate(t, h, 24);
    for n in [48, 96, 192, 384] {
        let (v, f) = integrate(t, h, n);
        let err = array::from_fn(|i| array::from_fn(|j| (v[i][j] - old.0[i][j]).abs()));
        if v.iter()
            .flatten()
            .zip(err.iter().flatten())
            .all(|(z, e)| *e < 2e-12 * (1. + z.abs()))
            && f.iter()
                .flatten()
                .zip(old.1.iter().flatten())
                .all(|(v, w)| (v - w).abs() < 2e-12 * (1. + v.abs()))
        {
            return Ok((
                ClosedHiggsComptonMasters::independent(
                    t,
                    h,
                    v.map(|r| r.map(|x| C64::new(x, 0.))),
                    err,
                ),
                f,
            ));
        }
        old = (v, f);
    }
    Err("below-threshold Compton quadrature failed convergence".into())
}
