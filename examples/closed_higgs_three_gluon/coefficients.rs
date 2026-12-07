use super::massless_bubble::light_bubble;
use pp_tth::{
    amplitude::{C64, GG_COLOUR_GRAM, GgBorn, LightQuarkProjection, colour_inner_product},
    contraction::{ColourHelicities, MasterProjection, RawAmplitude},
};
use std::{array, f64::consts::PI};
use symbolica_amflow::LaurentExpansion;

pub(super) const ZERO: C64 = C64::new(0., 0.);
const EULER: f64 = 0.577_215_664_901_532_9;
// One-loop window ε^-3 through ε^1 includes possible spurious reduction poles.
pub(super) const FIRST: i32 = -3;
pub(super) const LAST: i32 = 1;
pub(super) const LENGTH: usize = (LAST - FIRST + 1) as usize;
pub(super) type Amplitude = [ColourHelicities; LENGTH];

pub(super) fn norm(z: C64) -> f64 {
    z.re.hypot(z.im)
}
pub(super) fn series(
    bank: &MasterProjection<'_>,
    measurements: &[LaurentExpansion],
    mt: f64,
    last: i32,
) -> Result<RawAmplitude, String> {
    pp_tth::two_loop::closed_higgs_three_gluon::massive_series(
        bank,
        measurements,
        mt,
        mt * mt,
        last,
    )
}

/// Per-flavour transverse light vacuum, ε^-1 through ε^3. Retain its
/// independently reconstructed rational D dependence before convolution.
pub(super) fn bubbles(virtualities: [f64; 4]) -> Result<[[C64; 5]; 4], String> {
    let projection = LightQuarkProjection::prepare()?;
    let rational = projection.dimensional_coefficients();
    let scale = [
        1.,
        EULER,
        EULER.powi(2) / 2.,
        EULER.powi(3) / 6.,
        EULER.powi(4) / 24.,
    ];
    let tf_loop = 0.5 / (16. * PI * PI);
    let mut out = [[ZERO; 5]; 4];
    for (i, &x) in virtualities.iter().enumerate() {
        let [r0, r1, r2, r3] = light_bubble(x).coefficients;
        // log(εB) coefficient at order k>=2 is
        // (2^k + ((-1)^k+2-2^k) zeta(k))/k.
        let l2 = 2. - PI.powi(2) / 12.;
        let l3 = (8. - 7. * 1.202_056_903_159_594_2) / 3.;
        let l4 = 4. - 13. * PI.powi(4) / 360.;
        let raw = [
            r0,
            r1,
            r2,
            r3,
            r1 * r1 * r1 * r1 / 24. + r1 * r1 * (l2 / 2.) + r1 * l3 + (l4 + l2 * l2 / 2.),
        ];
        for n in 0..5 {
            for j in 0..=n {
                for k in 0..=n - j {
                    out[i][n] += raw[n - j - k] * (tf_loop * rational[j] * scale[k]);
                }
            }
        }
        let pole = -0.5 / (12. * PI * PI);
        let finite = C64::new(5. / 3. - x.abs().ln(), if x > 0. { PI } else { 0. }) * pole;
        if norm(out[i][0] - pole) > 1e-14 || norm(out[i][1] - finite) > 1e-14 {
            return Err(format!(
                "wrong light vacuum pole/finite for x={x}: {:?}",
                out[i]
            ));
        }
    }
    Ok(out)
}

pub(super) fn empty() -> Amplitude {
    [[[ZERO; 3]; 16]; LENGTH]
}

pub(super) fn add(sum: &mut Amplitude, term: &Amplitude) {
    for (left, right) in sum
        .iter_mut()
        .flatten()
        .flatten()
        .zip(term.iter().flatten().flatten())
    {
        *left += *right;
    }
}
pub(super) fn product(input: &Amplitude, bubble: &[C64; 5]) -> Amplitude {
    // Output ε^-4,…,ε^0 with every contributing Laurent order available.
    array::from_fn(|n| {
        array::from_fn(|h| {
            array::from_fn(|c| (0..=n).fold(ZERO, |z, j| z + input[n - j][h][c] * bubble[j]))
        })
    })
}

pub(super) fn octet(v: [C64; 3]) -> C64 {
    (v[0] - v[1]) * 0.5
}
pub(super) fn max_norm(rows: &ColourHelicities) -> f64 {
    rows.iter().flatten().map(|v| norm(*v)).fold(0., f64::max)
}
pub(super) fn max_octet(rows: &ColourHelicities) -> f64 {
    rows.iter().map(|v| norm(octet(*v))).fold(0., f64::max)
}
pub(super) fn interference(born: &GgBorn, rows: &ColourHelicities) -> [C64; 17] {
    let mut out = [ZERO; 17];
    for (i, (row, h)) in rows.iter().zip(&born.helicities).enumerate() {
        let v = octet(*row);
        let [a, b] = h.amplitudes;
        out[i] = colour_inner_product(&[a, b, ZERO], &GG_COLOUR_GRAM, &[v, -v, ZERO]) * 2.;
        out[16] += out[i];
    }
    out
}
