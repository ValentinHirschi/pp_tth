//! Complete n_l² coefficient of the NNLO double virtual for qq̄, gg → tt̄H
//! with one massive top. Both NNLO pieces come from one set of one-loop
//! light factors: the vacuum polarization P and the Ward-completed
//! light vertex W, built from the same measured massless bubble.
//!
//! One loop, per n_l:   qq̄  L = P M₀           (renormalized: (P+z) M₀)
//!                      gg   L = W J_c          (renormalized: W J_c + z M₀)
//! Two loops, per n_l²: qq̄  M₂ = P² M₀         (renormalized: (P+z)² M₀)
//!                      gg   M₂ = P W J_c       (renormalized: (P+2z) W J_c + z² M₀)
//!
//! The double virtual per n_l² is 2 Re⟨M₀|M₂⟩ + ⟨L|L⟩. The second term is
//! the complete n_l² part of |M₁|² because M₁ is linear in n_l.
//! M₂ is taken unchanged from [`LightSquaredProjection`]; the module checks
//! that its weights equal the product of the factors used here for L.
//!
//! Minimal MS-bar infrared subtraction (Becher–Neubert Z, five-flavour α_s at
//! the same μ): the n_l parts of Z are colour diagonal, Z₁[n_l]=c/ε in gg and
//! zero in qq̄, and Z₂[n_l²]−Z₁[n_l]²=0 with c=(4/3)T_F/(16π²). Hence the
//! hard amplitudes are H₁=W J_c, H₂=(P+z) W J_c in gg and the finite
//! renormalized amplitudes in qq̄.
use super::{
    C64, GG_COLOUR_GRAM, GgBorn, LOOP, MasslessBubbleSpectrum, MixedFermionProjection, POWERS,
    QqBorn, Simple, ZERO, bubble_factor, colour_inner_product, finite, light_variations,
    product, scale,
    light_squared::{LightSquaredProjection, LightSquaredResult},
};
use crate::amplitude::evanescent_spin_states;
use serde::Serialize;
use std::array;

type Series = [C64; 6];
type Real = [f64; 6];

/// Coefficients of M₀ and of the commutator current J_c (gg only),
/// at ε⁻¹, ε⁰, ε¹, ε². Includes T_F and 1/(16π²).
#[derive(Clone, Copy, Debug, Serialize)]
pub struct OneLoopLightWeights {
    pub born: Simple,
    pub commutator: Simple,
}

/// Same, for a two-loop amplitude at ε⁻⁴ … ε¹.
#[derive(Clone, Copy, Debug, Serialize)]
pub struct TwoLoopLightWeights {
    pub born: Series,
    pub commutator: Series,
}

#[derive(Clone, Copy, Debug, Default, Serialize)]
pub struct SpinSums<T> {
    /// Four-dimensional external helicities, summed over all 16.
    pub hv: T,
    /// Dimensionally continued external polarization sums.
    pub cdr: T,
}

/// All values are per n_l², unaveraged, summed over spins and colours,
/// in the native normalization of [`NlSquaredDoubleVirtual::normalization`].
#[derive(Debug, Serialize)]
pub struct DoubleVirtualPieces {
    /// Complex 2⟨M₀|M₂⟩. The physical contribution is its real part.
    pub born_two_loop_complex: SpinSums<Series>,
    /// 2 Re⟨M₀|M₂⟩.
    pub born_two_loop: SpinSums<Real>,
    /// ⟨M₁|M₁⟩ restricted to n_l², with coefficientwise conjugation at real ε.
    pub one_loop_squared: SpinSums<Real>,
    /// Signed sum of the two lines above.
    pub double_virtual: SpinSums<Real>,
    /// Largest |Im| of the Hermitian one-loop square before taking the real part.
    pub one_loop_squared_max_imaginary: f64,
}

#[derive(Debug, Serialize)]
pub struct ErrorBounds {
    /// Propagated measured-bubble error of 2⟨M₀|M₂⟩ (from LightSquaredProjection).
    pub born_two_loop: SpinSums<Real>,
    /// Coherent linear plus full quadratic response of ⟨L|L⟩ to the same cells.
    pub one_loop_squared: SpinSums<Real>,
    /// Linear sum of both, without assuming any cancellation between them.
    pub double_virtual: SpinSums<Real>,
}

#[derive(Debug, Serialize)]
#[serde(bound(serialize = "[C64; N]: Serialize"))]
pub struct HelicityRow<const N: usize> {
    pub helicities: [i8; 4],
    /// One-loop n_l coefficient in the ordered colour basis, ε⁻¹ … ε².
    pub light_bare: [[C64; N]; 4],
    pub light_renormalized: [[C64; N]; 4],
    pub one_loop_squared_bare: Real,
    pub one_loop_squared_renormalized: Real,
    pub born_two_loop_bare: Series,
    pub born_two_loop_renormalized: Series,
    pub hard_one_loop_squared: Real,
    pub hard_born_two_loop: Series,
}

#[derive(Debug, Serialize)]
#[serde(bound(serialize = "[C64; N]: Serialize"))]
pub struct NlSquaredDoubleVirtual<const N: usize> {
    pub channel: &'static str,
    pub epsilon_powers: [i32; 6],
    pub normalization: &'static str,
    pub top_mass: f64,
    pub s_hat: f64,
    pub mu_squared: f64,
    pub born_hv: f64,
    pub one_loop_light_bare: OneLoopLightWeights,
    pub one_loop_light_renormalized: OneLoopLightWeights,
    pub two_loop_bare: TwoLoopLightWeights,
    pub two_loop_renormalized: TwoLoopLightWeights,
    pub hard_one_loop: OneLoopLightWeights,
    pub hard_two_loop: TwoLoopLightWeights,
    /// Bare (unrenormalized) amplitudes.
    pub bare: DoubleVirtualPieces,
    /// 5F MS-bar α_s with the top decoupled; on-shell top mass, Yukawa and residue.
    pub renormalized: DoubleVirtualPieces,
    /// Minimally IR-subtracted hard pieces of the renormalized result.
    pub hard: DoubleVirtualPieces,
    pub bare_errors: ErrorBounds,
    pub renormalized_errors: ErrorBounds,
    pub hard_errors: ErrorBounds,
    /// Z₁ coefficient of n_l / ε and Z₂ coefficient of n_l² / ε².
    pub ir_z1_nl_over_eps: f64,
    pub ir_z2_nl2_over_eps2: f64,
    /// max |LightSquaredProjection weight − product of the factors used for L|.
    pub single_source_max_weight_difference: f64,
    pub helicities: Vec<HelicityRow<N>>,
}

#[derive(Clone, Copy, Default)]
struct Overlaps {
    bb: C64,
    bj: C64,
    jb: C64,
    jj: C64,
}

impl Overlaps {
    fn add(&mut self, o: &Overlaps, w: f64) {
        self.bb += o.bb * w;
        self.bj += o.bj * w;
        self.jb += o.jb * w;
        self.jj += o.jj * w;
    }
}

struct State<const N: usize> {
    helicities: [i8; 4],
    born: [C64; N],
    commutator: [C64; N],
    o: Overlaps,
}

struct Spin<const N: usize> {
    states: Vec<State<N>>,
    /// CDR overlaps at ε⁰, ε¹, ε².
    cdr: [Overlaps; 3],
}

fn gg_overlaps(b: [C64; 2], j: C64) -> Overlaps {
    let b = [b[0], b[1], ZERO];
    let j = [j, -j, ZERO];
    let ip = |x: &[C64; 3], y: &[C64; 3]| colour_inner_product(x, &GG_COLOUR_GRAM, y);
    Overlaps {
        bb: ip(&b, &b),
        bj: ip(&b, &j),
        jb: ip(&j, &b),
        jj: ip(&j, &j),
    }
}

/// Σ_{i+j=n} conj(a_i) b_j with real-ε conjugation, at ε⁻⁴ … ε¹.
fn conj_product(a: Simple, b: Simple) -> Series {
    product(a.map(|z| z.conj()), b)
}

fn square(l: &OneLoopLightWeights, o: &Overlaps) -> Series {
    let (b, c) = (l.born, l.commutator);
    let terms = [
        (conj_product(b, b), o.bb),
        (conj_product(b, c), o.bj),
        (conj_product(c, b), o.jb),
        (conj_product(c, c), o.jj),
    ];
    array::from_fn(|n| terms.iter().fold(ZERO, |v, (s, w)| v + s[n] * *w))
}

fn interference(w: &TwoLoopLightWeights, o: &Overlaps) -> Series {
    array::from_fn(|n| (o.bb * w.born[n] + o.bj * w.commutator[n]) * 2.)
}

fn cdr_sum(cdr: &[Overlaps; 3], f: impl Fn(&Overlaps) -> Series) -> Series {
    let mut out = [ZERO; 6];
    for (k, o) in cdr.iter().enumerate() {
        let v = f(o);
        for n in k..6 {
            out[n] += v[n - k];
        }
    }
    out
}

fn re(s: &Series) -> Real {
    s.map(|z| z.re)
}
fn add(a: &Real, b: &Real) -> Real {
    array::from_fn(|n| a[n] + b[n])
}
fn shift_born(s: Simple, v: f64) -> Simple {
    let mut s = s;
    s[0].re += v;
    s
}

/// Prepared once: the same reconstructed dimension weights as M₂.
pub struct LightSquaredDoubleVirtual {
    two_loop: LightSquaredProjection,
    polarization: [f64; 5],
    completed_vertex: [f64; 5],
}

impl LightSquaredDoubleVirtual {
    pub fn prepare() -> Result<Self, String> {
        let fit = MixedFermionProjection::prepare()?;
        Ok(Self {
            two_loop: LightSquaredProjection::prepare()?,
            polarization: fit.light,
            completed_vertex: fit.light_gluon,
        })
    }

    pub fn qqbar(
        &self,
        born: &QqBorn,
        bubble: &MasslessBubbleSpectrum,
        mu_squared: f64,
    ) -> Result<NlSquaredDoubleVirtual<1>, String> {
        let m2 = self.two_loop.qqbar(born, bubble, mu_squared, 1)?;
        let states = born
            .helicities
            .iter()
            .map(|h| State {
                helicities: h.helicities,
                born: [h.amplitude],
                commutator: [ZERO],
                o: Overlaps {
                    bb: C64::new(h.colour_sum, 0.),
                    ..Default::default()
                },
            })
            .collect();
        let bb = |v: f64| Overlaps {
            bb: C64::new(v, 0.),
            ..Default::default()
        };
        let cdr = [
            bb(born.spin_colour_sum),
            bb(born.cdr_spin_colour_sum_eps),
            Overlaps::default(),
        ];
        self.evaluate(
            "qqbar",
            born.top_mass,
            born.s_hat,
            born.spin_colour_sum,
            bubble,
            mu_squared,
            Spin { states, cdr },
            m2,
        )
    }

    pub fn gg(
        &self,
        born: &GgBorn,
        bubble: &MasslessBubbleSpectrum,
        mu_squared: f64,
    ) -> Result<NlSquaredDoubleVirtual<2>, String> {
        let m2 = self.two_loop.gg(born, bubble, mu_squared, 1)?;
        let states: Vec<State<2>> = born
            .helicities
            .iter()
            .map(|h| State {
                helicities: h.helicities,
                born: h.amplitudes,
                commutator: [h.light_quark_current, -h.light_quark_current],
                o: gg_overlaps(h.amplitudes, h.light_quark_current),
            })
            .collect();
        let mut cdr = [Overlaps::default(); 3];
        for s in &states {
            cdr[0].add(&s.o, 1.);
        }
        for e in evanescent_spin_states(born.phase_space_point())? {
            let o = gg_overlaps(e.amplitudes, e.light_current);
            for (k, w) in e.weights.into_iter().enumerate() {
                cdr[k + 1].add(&o, w);
            }
        }
        self.evaluate(
            "gg",
            born.top_mass,
            born.s_hat,
            born.spin_colour_sum,
            bubble,
            mu_squared,
            Spin { states, cdr },
            m2,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn evaluate<const N: usize>(
        &self,
        channel: &'static str,
        mt: f64,
        s_hat: f64,
        born_hv: f64,
        bubble: &MasslessBubbleSpectrum,
        mu_squared: f64,
        spin: Spin<N>,
        m2: LightSquaredResult<N>,
    ) -> Result<NlSquaredDoubleVirtual<N>, String> {
        let gg = channel == "gg";
        let k = scale(mt, mu_squared)?;
        let x = s_hat / mt.powi(2);
        let p = bubble_factor(&self.polarization, bubble, x, k)?;
        let second = if gg {
            &self.completed_vertex
        } else {
            &self.polarization
        };
        let w = bubble_factor(second, bubble, x, k)?;
        let c = LOOP * (4. / 3.);
        let zero = [ZERO; 4];
        let one = |born, commutator| OneLoopLightWeights { born, commutator };
        let two = |born, commutator| TwoLoopLightWeights { born, commutator };
        let (l_bare, l_ren, h1) = if gg {
            (
                one(zero, w),
                one(shift_born(zero, c), w),
                one(zero, w),
            )
        } else {
            (one(p, zero), one(shift_born(p, c), zero), one(shift_born(p, c), zero))
        };
        // Two-loop weights exactly as LightSquaredProjection forms them.
        let (m_bare, m_ren, h2) = if gg {
            let mut z2 = [ZERO; 6];
            z2[2].re = c * c;
            (
                two([ZERO; 6], product(p, w)),
                two(z2, product(shift_born(p, 2. * c), w)),
                two([ZERO; 6], product(shift_born(p, c), w)),
            )
        } else {
            let r = shift_born(p, c);
            (
                two(product(p, p), [ZERO; 6]),
                two(product(r, r), [ZERO; 6]),
                two(product(r, r), [ZERO; 6]),
            )
        };
        let mut single_source = 0_f64;
        for (mine, theirs) in [
            (&m_bare, &m2.bare_weights_per_nl_squared),
            (&m_ren, &m2.renormalized_weights_per_nl_squared),
        ] {
            for n in 0..6 {
                single_source = single_source
                    .max((mine.born[n] - theirs.born[n]).norm_squared().sqrt())
                    .max((mine.commutator[n] - theirs.commutator[n]).norm_squared().sqrt());
            }
        }
        if single_source > 64. * f64::EPSILON * c * c {
            return Err(format!("two-loop weights are not the product of the one-loop factors: {single_source:e}"));
        }

        let pieces = |l: &OneLoopLightWeights, m: &TwoLoopLightWeights| {
            let b2_hv = spin
                .states
                .iter()
                .fold([ZERO; 6], |acc, s| {
                    let v = interference(m, &s.o);
                    array::from_fn(|n| acc[n] + v[n])
                });
            let sq_hv = spin.states.iter().fold([ZERO; 6], |acc, s| {
                let v = square(l, &s.o);
                array::from_fn(|n| acc[n] + v[n])
            });
            let b2_cdr = cdr_sum(&spin.cdr, |o| interference(m, o));
            let sq_cdr = cdr_sum(&spin.cdr, |o| square(l, o));
            let imag = sq_hv
                .iter()
                .chain(&sq_cdr)
                .map(|z| z.im.abs())
                .fold(0., f64::max);
            let b2 = SpinSums {
                hv: re(&b2_hv),
                cdr: re(&b2_cdr),
            };
            let sq = SpinSums {
                hv: re(&sq_hv),
                cdr: re(&sq_cdr),
            };
            DoubleVirtualPieces {
                born_two_loop_complex: SpinSums {
                    hv: b2_hv,
                    cdr: b2_cdr,
                },
                double_virtual: SpinSums {
                    hv: add(&b2.hv, &sq.hv),
                    cdr: add(&b2.cdr, &sq.cdr),
                },
                born_two_loop: b2,
                one_loop_squared: sq,
                one_loop_squared_max_imaginary: imag,
            }
        };
        let bare = pieces(&l_bare, &m_bare);
        let renormalized = pieces(&l_ren, &m_ren);
        let hard = pieces(&h1, &h2);
        // Cross-check against the independent spin loop of LightSquaredProjection.
        let mut spin_check = 0_f64;
        for (mine, theirs) in [
            (&bare.born_two_loop_complex.hv, &m2.bare_interference),
            (&bare.born_two_loop_complex.cdr, &m2.cdr_bare_interference),
            (&renormalized.born_two_loop_complex.hv, &m2.renormalized_interference),
            (&renormalized.born_two_loop_complex.cdr, &m2.cdr_renormalized_interference),
        ] {
            for n in 0..6 {
                spin_check = spin_check.max((mine[n] - theirs[n]).norm_squared().sqrt());
            }
        }
        if spin_check > 1e-12 * c * c * born_hv {
            return Err(format!("spin sums disagree with LightSquaredProjection: {spin_check:e}"));
        }

        // Error bounds of ⟨L|L⟩ from the same measured bubble cells.
        let changes = light_variations([bubble], [second], k);
        let l_errors = |l: &OneLoopLightWeights| {
            let dl: Vec<OneLoopLightWeights> = changes
                .iter()
                .map(|[d]| if gg { one(zero, *d) } else { one(*d, zero) })
                .collect();
            let cross = |a: &OneLoopLightWeights, b: &OneLoopLightWeights, o: &Overlaps| {
                let (x, y) = (square2(a, b, o), square2(b, a, o));
                array::from_fn::<_, 6, _>(|n| x[n].norm_squared().sqrt() + y[n].norm_squared().sqrt())
            };
            let mut hv = [0.; 6];
            let mut cdr = [0.; 6];
            let hv_o = spin.states.iter().fold(Overlaps::default(), |mut a, s| {
                a.add(&s.o, 1.);
                a
            });
            let mut accumulate = |a: &OneLoopLightWeights, b: &OneLoopLightWeights, half: bool| {
                let f = if half { 0.5 } else { 1. };
                let v = cross(a, b, &hv_o);
                for n in 0..6 {
                    hv[n] += v[n] * f;
                }
                let mut sum = [0.; 6];
                for (kk, o) in spin.cdr.iter().enumerate() {
                    let v = cross(a, b, o);
                    for n in kk..6 {
                        sum[n] += v[n - kk];
                    }
                }
                for n in 0..6 {
                    cdr[n] += sum[n] * f;
                }
            };
            for (i, d) in dl.iter().enumerate() {
                accumulate(l, d, false);
                accumulate(d, d, true);
                for e in &dl[..i] {
                    accumulate(d, e, false);
                }
            }
            SpinSums { hv, cdr }
        };
        let bounds = |sq: SpinSums<Real>, b2: SpinSums<Real>| ErrorBounds {
            double_virtual: SpinSums {
                hv: add(&sq.hv, &b2.hv),
                cdr: add(&sq.cdr, &b2.cdr),
            },
            born_two_loop: b2,
            one_loop_squared: sq,
        };
        let m2_bounds = |e: &super::ScalarErrorBounds| SpinSums {
            hv: e.hv_interference,
            cdr: e.cdr_interference,
        };
        let bare_errors = bounds(l_errors(&l_bare), m2_bounds(&m2.bare_scalar_abs_errors));
        let renormalized_errors = bounds(
            l_errors(&l_ren),
            m2_bounds(&m2.renormalized_scalar_abs_errors),
        );
        // H₂ uses the same cells as M₂; take the renormalized M₂ bound, which
        // differs from H₂ only by error-free counterterm multiples of L.
        let hard_errors = bounds(
            l_errors(&h1),
            SpinSums {
                hv: renormalized_errors.born_two_loop.hv,
                cdr: renormalized_errors.born_two_loop.cdr,
            },
        );

        let helicities = spin
            .states
            .iter()
            .map(|s| {
                let amp = |l: &OneLoopLightWeights| {
                    array::from_fn(|n| {
                        array::from_fn(|j| s.born[j] * l.born[n] + s.commutator[j] * l.commutator[n])
                    })
                };
                HelicityRow {
                    helicities: s.helicities,
                    light_bare: amp(&l_bare),
                    light_renormalized: amp(&l_ren),
                    one_loop_squared_bare: re(&square(&l_bare, &s.o)),
                    one_loop_squared_renormalized: re(&square(&l_ren, &s.o)),
                    born_two_loop_bare: interference(&m_bare, &s.o),
                    born_two_loop_renormalized: interference(&m_ren, &s.o),
                    hard_one_loop_squared: re(&square(&h1, &s.o)),
                    hard_born_two_loop: interference(&h2, &s.o),
                }
            })
            .collect();
        let all_finite = [&bare, &renormalized, &hard].iter().all(|p| {
            p.double_virtual.hv.iter().chain(&p.double_virtual.cdr).all(|v| v.is_finite())
                && p.born_two_loop_complex.hv.iter().all(finite)
        });
        if !all_finite {
            return Err("non-finite n_l² double virtual".into());
        }
        Ok(NlSquaredDoubleVirtual {
            channel,
            epsilon_powers: POWERS,
            normalization: "per n_l^2; g_s=1, Htt vertex y_t/sqrt2=1, 1/(16pi^2) and S_eps=(4pi)^eps exp(-eps gamma_E) per loop, mu^(2eps) per loop; unaveraged spin/colour sums in units of the inverse squared momentum unit; multiply by (16pi^2)^2 for the coefficient of (alpha_s/4pi)^2 and by n_l^2=25 for five light flavours",
            top_mass: mt,
            s_hat,
            mu_squared,
            born_hv,
            one_loop_light_bare: l_bare,
            one_loop_light_renormalized: l_ren,
            two_loop_bare: m_bare,
            two_loop_renormalized: m_ren,
            hard_one_loop: h1,
            hard_two_loop: h2,
            bare,
            renormalized,
            hard,
            bare_errors,
            renormalized_errors,
            hard_errors,
            ir_z1_nl_over_eps: if gg { c } else { 0. },
            ir_z2_nl2_over_eps2: if gg { c * c } else { 0. },
            single_source_max_weight_difference: single_source,
            helicities,
        })
    }
}

/// Σ conj(a)·b over the four colour/current overlaps.
fn square2(a: &OneLoopLightWeights, b: &OneLoopLightWeights, o: &Overlaps) -> Series {
    let terms = [
        (conj_product(a.born, b.born), o.bb),
        (conj_product(a.born, b.commutator), o.bj),
        (conj_product(a.commutator, b.born), o.jb),
        (conj_product(a.commutator, b.commutator), o.jj),
    ];
    array::from_fn(|n| terms.iter().fold(ZERO, |v, (s, w)| v + s[n] * *w))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn conjugate_square_is_hermitian_and_positive_at_real_regulator() {
        let a = [
            C64::new(0.3, 0.),
            C64::new(-1.2, 0.7),
            C64::new(0.4, -2.),
            C64::new(1.5, 0.25),
        ];
        let l = OneLoopLightWeights {
            born: a,
            commutator: a.map(|z| z * C64::new(0.2, -0.9)),
        };
        let o = gg_overlaps([C64::new(1., 0.5), C64::new(-0.3, 0.8)], C64::new(0.6, -0.2));
        let s = square(&l, &o);
        for z in s {
            assert!(z.im.abs() < 1e-14 * (1. + z.re.abs()));
        }
        // Leading ε⁻² coefficient |a₋₁|²⟨L₋₁|L₋₁⟩ is a norm.
        assert!(s[2].re >= 0.);
        // Exact convolution: coefficient of ε⁰ is Σ_{i+j=0} conj(L_i)·L_j.
        let lv = |n: usize| (l.born[n], l.commutator[n]);
        let mut e0 = ZERO;
        for (i, j) in [(0, 2), (1, 1), (2, 0)] {
            let (a, b) = lv(i);
            let (c, d) = lv(j);
            e0 += a.conj() * c * o.bb + a.conj() * d * o.bj + b.conj() * c * o.jb + b.conj() * d * o.jj;
        }
        assert!((e0 - s[4]).norm_squared().sqrt() < 1e-14);
    }
}
