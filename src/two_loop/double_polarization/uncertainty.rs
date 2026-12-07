//! Absolute errors for a bilinear function of light and massive scalar
//! measurements. Each variation is one complex input cell times its bound.
//! The same cell is combined coherently before taking its norm. The
//! independent light–heavy products retain the full quadratic remainder.
use super::{
    C64, GG_COLOUR_GRAM, GgBorn, MasslessBubbleSpectrum, QqBorn, Simple, ZERO,
    colour_inner_product, factor,
};
use serde::Serialize;
use std::{array, sync::Arc};

pub(super) type Weights<const N: usize> = [[C64; N]; 6];

#[derive(Clone, Debug, Default, Serialize)]
pub struct ScalarErrorBounds {
    pub hv_interference: [f64; 6],
    pub cdr_interference: [f64; 6],
    /// For gg this applies to either of the two ordered amplitudes.
    pub helicity_amplitude: [[f64; 6]; 16],
    pub helicity_interference: [[f64; 6]; 16],
}

pub(super) fn light_variations<const N: usize>(
    inputs: [&MasslessBubbleSpectrum; N],
    dimensions: [&[f64; 5]; N],
    scale: [f64; 4],
) -> Vec<[Simple; N]> {
    let mut variations = Vec::new();
    for k in 0..N {
        if inputs[..k]
            .iter()
            .any(|p| Arc::ptr_eq(&p.source, &inputs[k].source))
        {
            continue;
        }
        for j in 0..4 {
            if inputs[k].source.errors[j] == 0. {
                continue;
            }
            variations.push(array::from_fn(|i| {
                if !Arc::ptr_eq(&inputs[k].source, &inputs[i].source) {
                    return [ZERO; 4];
                }
                let coefficient = array::from_fn(|p| [dimensions[i][p]]);
                factor(&coefficient, &inputs[i].variation(j).map(|v| [v]), scale)
            }));
        }
    }
    variations
}

pub(super) fn heavy_variations<const M: usize, const N: usize>(
    dimensions: &[[[f64; M]; N]; 4],
    errors: &[[f64; M]; 4],
    scale: [f64; 4],
) -> Vec<[Simple; N]> {
    let mut variations = Vec::new();
    for (n, row) in errors.iter().enumerate() {
        for (j, &err) in row.iter().enumerate() {
            if err == 0. {
                continue;
            }
            variations.push(array::from_fn(|i| {
                array::from_fn(|p| {
                    if p < n {
                        return ZERO;
                    }
                    C64::new(
                        (0..=p - n)
                            .map(|k| dimensions[k][i][j] * scale[p - n - k])
                            .sum::<f64>()
                            * err,
                        0.,
                    )
                })
            }));
        }
    }
    variations
}

fn dot<const N: usize>(a: &[C64; N], b: &[C64; N]) -> C64 {
    a.iter().zip(b).fold(ZERO, |z, (v, w)| z + *v * *w)
}
pub(super) struct SpinBasis<const N: usize> {
    amplitudes: [[C64; N]; 16],
    overlaps: [[C64; N]; 16],
    cdr: [[C64; N]; 3],
}
impl SpinBasis<3> {
    pub(super) fn qq(b: &QqBorn) -> Self {
        let amplitudes = array::from_fn(|i| {
            let h = &b.helicities[i];
            [
                h.amplitude,
                h.heavy_triangle_currents[0],
                h.heavy_triangle_currents[1],
            ]
        });
        let overlaps =
            array::from_fn(|i| amplitudes[i].map(|v| v * b.helicities[i].amplitude.conj() * 4.));
        let hv = array::from_fn(|j| overlaps.iter().fold(ZERO, |a, h| a + h[j]));
        let eps = [
            C64::new(2. * b.cdr_spin_colour_sum_eps, 0.),
            C64::new(2. * b.cdr_born_triangle_metric_eps, 0.),
            ZERO,
        ];
        Self {
            amplitudes,
            overlaps,
            cdr: [hv, eps, [ZERO; 3]],
        }
    }
}
impl SpinBasis<1> {
    pub(super) fn gg(b: &GgBorn) -> Result<Self, String> {
        let amplitudes = array::from_fn(|i| [b.helicities[i].light_quark_current]);
        let overlaps = array::from_fn(|i| {
            let t = b.helicities[i].amplitudes;
            let j = amplitudes[i][0];
            [colour_inner_product(&[t[0], t[1], ZERO], &GG_COLOUR_GRAM, &[j, -j, ZERO]) * 2.]
        });
        let cdr = b.cdr_commutator_interference()?.map(|v| [v]);
        Ok(Self {
            amplitudes,
            overlaps,
            cdr,
        })
    }
}
impl SpinBasis<2> {
    pub(super) fn gg_compton(b: &GgBorn, amplitudes: [[C64; 2]; 16]) -> Result<Self, String> {
        let overlaps: [[C64; 2]; 16] = array::from_fn(|i| {
            let [x, y] = b.helicities[i].amplitudes;
            amplitudes[i]
                .map(|j| colour_inner_product(&[x, y, ZERO], &GG_COLOUR_GRAM, &[j, j, ZERO]) * 2.)
        });
        let hv = array::from_fn(|i| overlaps.iter().fold(ZERO, |sum, v| sum + v[i]));
        let [eps, eps2] = b.closed_higgs_compton_evanescent()?;
        Ok(Self {
            amplitudes,
            overlaps,
            cdr: [hv, eps, eps2],
        })
    }
}
impl<const N: usize> SpinBasis<N> {
    pub(super) fn cdr_sum(&self, weights: &Weights<N>, count: f64) -> [C64; 6] {
        array::from_fn(|n| {
            (0..=n.min(2)).fold(ZERO, |a, k| a + dot(&self.cdr[k], &weights[n - k])) * count
        })
    }
    fn add_response(&self, out: &mut ScalarErrorBounds, weights: &Weights<N>, count: f64) {
        let cdr = self.cdr_sum(weights, count);
        for (n, w) in weights.iter().enumerate() {
            out.hv_interference[n] += dot(&self.cdr[0], w).norm_squared().sqrt() * count;
            out.cdr_interference[n] += cdr[n].norm_squared().sqrt();
            for i in 0..16 {
                out.helicity_amplitude[i][n] +=
                    dot(&self.amplitudes[i], w).norm_squared().sqrt() * count;
                out.helicity_interference[i][n] +=
                    dot(&self.overlaps[i], w).norm_squared().sqrt() * count;
            }
        }
    }
    pub(super) fn bounds<L: Copy, H: Copy>(
        &self,
        light: L,
        heavy: H,
        light_directions: &[L],
        heavy_directions: &[H],
        count: f64,
        combine: impl Fn(L, H) -> Weights<N>,
    ) -> ScalarErrorBounds {
        let mut out = ScalarErrorBounds::default();
        if count == 0. {
            return out;
        }
        for &l in light_directions {
            self.add_response(&mut out, &combine(l, heavy), count);
            for &h in heavy_directions {
                self.add_response(&mut out, &combine(l, h), count);
            }
        }
        for &h in heavy_directions {
            self.add_response(&mut out, &combine(light, h), count);
        }
        out
    }
}
