use pp_tth::{amplitude::C64, two_loop::double_polarization::MasslessBubbleSpectrum};
use std::f64::consts::PI;
const EULER: f64 = 0.577_215_664_901_532_9;
const ZETA3: f64 = 1.202_056_903_159_594_2;

/// Direct expansion of Γ(ε) Γ(1−ε)² (−s−i0)^−ε / Γ(2−2ε).
pub(super) fn light_bubble(s: f64) -> MasslessBubbleSpectrum {
    let l = C64::new(2. - EULER - s.abs().ln(), if s > 0. { PI } else { 0. });
    let k2 = 2. - PI * PI / 12.;
    let k3 = (8. - 7. * ZETA3) / 3.;
    MasslessBubbleSpectrum::from_coefficients(
        s,
        [
            C64::new(1., 0.),
            l,
            l * l * 0.5 + k2,
            l * l * l / 6. + l * k2 + k3,
        ],
        [0.; 4],
    )
    .expect("analytic off-shell bubble")
}
