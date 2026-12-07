//! Complete coefficient of two closed massless-quark traces at order g_s⁶ y_t.
//! The quark channel multiplies the tree by P². Gluon fusion multiplies the
//! transverse commutator current by P W, where W contains the two orientations
//! of the fermion triangle and the polarization on the tree three-gluon vertex.
//! Both factors use the same Feynman-prescribed massless bubble at s12.
use super::{
    C64, Channel, GG_COLOUR_GRAM, GgBorn, LOOP, MasslessBubbleSpectrum, MixedFermionProjection,
    POWERS, QqBorn, ScalarErrorBounds, Simple, ZERO, bubble_factor, colour_inner_product, finite,
    light_variations, product, scale,
};
use crate::amplitude::evanescent_spin_states;
use serde::Serialize;
use std::array;

type Series = [C64; 6];

/// The Born and commutator coefficients include T_F² and both loop factors.
/// They are always for unit n_l². Individual amplitudes and sums below carry n_l².
#[derive(Debug, Serialize)]
pub struct CurrentWeights {
    pub born: Series,
    pub commutator: Series,
}

#[derive(Debug, Serialize)]
#[serde(bound(serialize = "[C64; N]: Serialize"))]
pub struct LightSquaredHelicity<const N: usize> {
    pub helicities: [i8; 4],
    pub bare_amplitude: [[C64; N]; 6],
    pub renormalized_amplitude: [[C64; N]; 6],
    pub bare_interference: Series,
    pub renormalized_interference: Series,
}

/// The single qq̄ component is the octet. The two gg components multiply
/// TᵃTᵇ and TᵇTᵃ. Interferences are signed, unaveraged 2⟨M₀|M₂⟩.
#[derive(Debug, Serialize)]
#[serde(bound(serialize = "[C64; N]: Serialize"))]
pub struct LightSquaredResult<const N: usize> {
    pub epsilon_powers: [i32; 6],
    pub n_light: u32,
    pub bare_weights_per_nl_squared: CurrentWeights,
    pub renormalized_weights_per_nl_squared: CurrentWeights,
    pub helicities: [LightSquaredHelicity<N>; 16],
    pub bare_interference: Series,
    pub renormalized_interference: Series,
    pub cdr_bare_interference: Series,
    pub cdr_renormalized_interference: Series,
    pub bare_scalar_abs_errors: ScalarErrorBounds,
    pub renormalized_scalar_abs_errors: ScalarErrorBounds,
}

struct State<const N: usize> {
    helicities: [i8; 4],
    born: [C64; N],
    commutator: [C64; N],
    overlap: [C64; 2],
}

struct Projection<const N: usize> {
    states: [State<N>; 16],
    // CDR Born–Born and Born–commutator overlaps, powers ε⁰ through ε².
    cdr: [[C64; 2]; 3],
}

fn gg_overlaps(born: [C64; 2], j: C64) -> [C64; 2] {
    let b = [born[0], born[1], ZERO];
    [
        colour_inner_product(&b, &GG_COLOUR_GRAM, &b) * 2.,
        colour_inner_product(&b, &GG_COLOUR_GRAM, &[j, -j, ZERO]) * 2.,
    ]
}

fn spin_sum(cdr: &[[C64; 2]; 3], w: &CurrentWeights, count: f64) -> Series {
    array::from_fn(|n| {
        (0..=2.min(n)).fold(ZERO, |v, k| {
            v + cdr[k][0] * w.born[n - k] + cdr[k][1] * w.commutator[n - k]
        }) * count
    })
}

/// Each underlying complex source cell can vary inside its measured absolute
/// error disk. Combine both occurrences before taking absolute values, including
/// the diagonal and each symmetrized off-diagonal quadratic response.
fn responses(a: Simple, b: Simple, changes: &[[Simple; 2]]) -> Vec<Series> {
    let add = |x: Series, y: Series| array::from_fn(|k| x[k] + y[k]);
    let mut rows = Vec::new();
    for (i, [da, db]) in changes.iter().enumerate() {
        rows.push(add(product(*da, b), product(a, *db)));
        rows.push(product(*da, *db));
        for [other_a, other_b] in &changes[..i] {
            rows.push(add(product(*da, *other_b), product(*other_a, *db)));
        }
    }
    rows
}

impl<const N: usize> Projection<N> {
    fn uncertainties(
        &self,
        channel: Channel,
        responses: &[Series],
        count: f64,
    ) -> ScalarErrorBounds {
        let mut output = ScalarErrorBounds::default();
        let index = usize::from(channel == Channel::Gg);
        for response in responses {
            for n in 0..6 {
                let delta = response[n] * count;
                output.hv_interference[n] += (self.cdr[0][index] * delta).norm_squared().sqrt();
                let cdr: C64 =
                    (0..=n.min(2)).fold(ZERO, |v, k| v + self.cdr[k][index] * response[n - k]);
                output.cdr_interference[n] += cdr.norm_squared().sqrt() * count;
                for (h, state) in self.states.iter().enumerate() {
                    let amp = if index == 0 {
                        &state.born
                    } else {
                        &state.commutator
                    };
                    let size = amp
                        .iter()
                        .map(|v| (*v * delta).norm_squared().sqrt())
                        .fold(0., f64::max);
                    output.helicity_amplitude[h][n] += size;
                    output.helicity_interference[h][n] +=
                        (state.overlap[index] * delta).norm_squared().sqrt();
                }
            }
        }
        output
    }
}

pub struct LightSquaredProjection {
    polarization: [f64; 5],
    completed_vertex: [f64; 5],
}

impl LightSquaredProjection {
    /// Read the two independently reconstructed dimensional trace factors.
    pub fn prepare() -> Result<Self, String> {
        let fit = MixedFermionProjection::prepare()?;
        Ok(Self {
            polarization: fit.light,
            completed_vertex: fit.light_gluon,
        })
    }

    /// Unit g_s and Htt, five-flavour MS-bar coupling and on-shell top.
    pub fn qqbar(
        &self,
        born: &QqBorn,
        bubble: &MasslessBubbleSpectrum,
        mu_squared: f64,
        n_light: u32,
    ) -> Result<LightSquaredResult<1>, String> {
        let states = array::from_fn(|i| {
            let h = &born.helicities[i];
            State {
                helicities: h.helicities,
                born: [h.amplitude],
                commutator: [ZERO],
                overlap: [C64::new(2. * h.colour_sum, 0.), ZERO],
            }
        });
        let cdr = [
            [C64::new(2. * born.spin_colour_sum, 0.), ZERO],
            [C64::new(2. * born.cdr_spin_colour_sum_eps, 0.), ZERO],
            [ZERO; 2],
        ];
        self.evaluate(
            Channel::Qqbar,
            born.top_mass,
            born.s_hat,
            bubble,
            mu_squared,
            n_light,
            Projection { states, cdr },
        )
    }

    pub fn gg(
        &self,
        born: &GgBorn,
        bubble: &MasslessBubbleSpectrum,
        mu_squared: f64,
        n_light: u32,
    ) -> Result<LightSquaredResult<2>, String> {
        let states = array::from_fn(|i| {
            let h = &born.helicities[i];
            State {
                helicities: h.helicities,
                born: h.amplitudes,
                commutator: [h.light_quark_current, -h.light_quark_current],
                overlap: gg_overlaps(h.amplitudes, h.light_quark_current),
            }
        });
        let mut cdr = [[ZERO; 2]; 3];
        for h in &states {
            for (v, w) in cdr[0].iter_mut().zip(h.overlap) {
                *v += w;
            }
        }
        for h in evanescent_spin_states(born.phase_space_point())? {
            let v = gg_overlaps(h.amplitudes, h.light_current);
            for (k, multiplicity) in h.weights.into_iter().enumerate() {
                for (dst, w) in cdr[k + 1].iter_mut().zip(v) {
                    *dst += w * multiplicity;
                }
            }
        }
        self.evaluate(
            Channel::Gg,
            born.top_mass,
            born.s_hat,
            bubble,
            mu_squared,
            n_light,
            Projection { states, cdr },
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn evaluate<const N: usize>(
        &self,
        channel: Channel,
        mt: f64,
        s_hat: f64,
        bubble: &MasslessBubbleSpectrum,
        mu_squared: f64,
        n_light: u32,
        spin: Projection<N>,
    ) -> Result<LightSquaredResult<N>, String> {
        let second = if channel == Channel::Qqbar {
            &self.polarization
        } else {
            &self.completed_vertex
        };
        let k = scale(mt, mu_squared)?;
        let x = s_hat / mt.powi(2);
        let a = bubble_factor(&self.polarization, bubble, x, k)?;
        let b = bubble_factor(second, bubble, x, k)?;
        let changes = light_variations([bubble, bubble], [&self.polarization, second], k);
        let c = LOOP * (4. / 3.);
        let (mut r_a, mut r_b) = (a, b);
        let mut born_uv = [ZERO; 6];
        if channel == Channel::Qqbar {
            r_a[0].re += c;
            r_b[0].re += c;
        } else {
            r_a[0].re += 2. * c;
            born_uv[2].re = c * c;
        }
        let weights = |w, tree| match channel {
            Channel::Qqbar => CurrentWeights {
                born: w,
                commutator: [ZERO; 6],
            },
            Channel::Gg => CurrentWeights {
                born: tree,
                commutator: w,
            },
        };
        let bare = weights(product(a, b), [ZERO; 6]);
        let ren = weights(product(r_a, r_b), born_uv);
        let count = f64::from(n_light).powi(2);
        let helicities = array::from_fn(|h| {
            let state = &spin.states[h];
            let amplitude = |w: &CurrentWeights| {
                array::from_fn(|n| {
                    array::from_fn(|j| {
                        (state.born[j] * w.born[n] + state.commutator[j] * w.commutator[n]) * count
                    })
                })
            };
            let interfere = |w: &CurrentWeights| {
                array::from_fn(|n| {
                    (state.overlap[0] * w.born[n] + state.overlap[1] * w.commutator[n]) * count
                })
            };
            LightSquaredHelicity {
                helicities: state.helicities,
                bare_amplitude: amplitude(&bare),
                renormalized_amplitude: amplitude(&ren),
                bare_interference: interfere(&bare),
                renormalized_interference: interfere(&ren),
            }
        });
        let bare_interference = array::from_fn(|n| {
            helicities
                .iter()
                .fold(ZERO, |v, h| v + h.bare_interference[n])
        });
        let renormalized_interference = array::from_fn(|n| {
            helicities
                .iter()
                .fold(ZERO, |v, h| v + h.renormalized_interference[n])
        });
        let cdr_bare_interference = spin_sum(&spin.cdr, &bare, count);
        let cdr_renormalized_interference = spin_sum(&spin.cdr, &ren, count);
        if ![
            &bare_interference,
            &renormalized_interference,
            &cdr_bare_interference,
            &cdr_renormalized_interference,
        ]
        .into_iter()
        .flatten()
        .all(finite)
        {
            return Err("non-finite double-light projection".into());
        }
        let bare_scalar_abs_errors = spin.uncertainties(channel, &responses(a, b, &changes), count);
        let renormalized_scalar_abs_errors =
            spin.uncertainties(channel, &responses(r_a, r_b, &changes), count);
        Ok(LightSquaredResult {
            epsilon_powers: POWERS,
            n_light,
            bare_weights_per_nl_squared: bare,
            renormalized_weights_per_nl_squared: ren,
            helicities,
            bare_interference,
            renormalized_interference,
            cdr_bare_interference,
            cdr_renormalized_interference,
            bare_scalar_abs_errors,
            renormalized_scalar_abs_errors,
        })
    }
}
