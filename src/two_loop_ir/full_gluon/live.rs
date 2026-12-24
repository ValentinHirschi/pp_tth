//! All four HV poles at any event in one call: the one-loop hard amplitude is computed by the
//! crate `oneloop_live` and turned into the input of the poles here, in one place.
//!
//! M²=Z₂B+Z₁H¹+H² with Z₁=Γ₀'/(4ε²)+Γ₀/(2ε). Thus ε⁻⁴ and ε⁻³ need the Born only, ε⁻² needs H¹[0]
//! and ε⁻¹ needs H¹[0] and H¹[1]: order ε¹ is necessary, and nothing beyond it contributes.
use super::hard::mixing_weights;
use super::{
    C64, FullGluonPoles, GAMMA_PRIME, GgBorn, PhaseSpacePoint, ProjectedGluonHard, SoftMatrix,
    SuppliedGluonHard, Vector, ZERO, dot, full_gluon_poles, full_gluon_poles_with_input,
};
use crate::{amplitude::GG_COLOUR_GRAM, families::Channel, two_loop_ir::REMOVE_LOOP_FACTOR};
use oneloop_live::api::OneLoop;
use serde::Serialize;
use std::array;
#[cfg(test)]
mod tests;

/// Position of the infrared-subtracted amplitude among the quantities of `oneloop_live`.
const HARD: usize = 2;
/// Positions of ε⁰ and ε¹ in series that start at ε⁻².
const ORDER: [usize; 2] = [2, 3];
/// Largest difference between the trees of the two programs, relative to the largest amplitude of the
/// event. It is far above rounding, so that other states are noticed; what is below goes into the errors.
const SAME_STATES: f64 = 1e-7;
/// Allowance for the binary64 contraction, in units of the last place of the sum of absolute terms.
const ROUNDING: f64 = 64. * f64::EPSILON;

/// `abs_error`: numerics at exactly the given event. `input_error`: rounding of the given momenta
/// in the one-loop input. The latter leaves out their effect on the Born and the soft matrix.
#[derive(Clone, Copy, Default, Serialize)]
pub struct PoleError {
    pub abs_error: f64,
    pub input_error: f64,
}
impl PoleError {
    fn plus(self, x: Self) -> Self {
        Self {
            abs_error: self.abs_error + x.abs_error,
            input_error: self.input_error + x.input_error,
        }
    }
}

#[derive(Serialize)]
pub struct PoleErrors {
    pub by_helicity: [PoleError; 16],
    pub spin_sum: PoleError,
}
impl PoleErrors {
    fn plus(&self, x: &Self) -> Self {
        Self {
            by_helicity: array::from_fn(|i| self.by_helicity[i].plus(x.by_helicity[i])),
            spin_sum: self.spin_sum.plus(x.spin_sum),
        }
    }
}

/// How good the computed one-loop input is and what its errors mean for the poles.
#[derive(Serialize)]
pub struct ComputedOneLoop {
    pub last_epsilon_power: i32,
    pub bits: u32,
    pub reason_for_more_bits: Option<String>,
    pub two_way_difference: f64,
    pub pole_rest: f64,
    pub largest_relation_miss: f64,
    /// Difference between the tree used for the poles and that of the one-loop program, relative to the
    /// largest amplitude.
    pub tree_difference: f64,
    /// ε⁻², the same in both schemes.
    pub double: PoleErrors,
    /// Part Γ₀H¹[0]/2 of ε⁻¹, the same in both schemes.
    pub single_finite_colour_mixing: PoleErrors,
    /// ε⁻¹ in the 't Hooft–Veltman scheme.
    pub hv_single: PoleErrors,
    pub rule: &'static str,
}

fn size(z: C64) -> f64 {
    z.re.hypot(z.im)
}

/// Tree of `oneloop_live` minus `GgBorn` in the three ordered colours, and the largest amplitude.
fn tree_difference(born: &GgBorn, m: &OneLoop) -> Result<([Vector; 16], f64), String> {
    let mut out = [[ZERO; 3]; 16];
    for ((h, b), d) in m.helicities.iter().zip(&born.helicities).zip(&mut out) {
        if h.helicities != b.helicities || h.born.len() != 3 {
            return Err("one-loop input: other helicities or colours".into());
        }
        let [x, y] = b.amplitudes;
        let tree = [x, y, ZERO];
        *d = array::from_fn(|k| C64::new(h.born[k].re, h.born[k].im) - tree[k]);
    }
    let all = born.helicities.iter().flat_map(|h| h.amplitudes);
    Ok((out, all.map(size).fold(0., f64::max)))
}

/// Sum of the absolute terms of 2<b|v>.
fn terms(b: &Vector, v: &Vector) -> f64 {
    let row = |g: &[f64; 3]| g.iter().zip(v).map(|(g, v)| g.abs() * size(*v)).sum::<f64>();
    b.iter().zip(&GG_COLOUR_GRAM).map(|(b, g)| 2. * size(*b) * row(g)).sum()
}

impl ProjectedGluonHard {
    /// The only conversion from `oneloop_live`: its factor 1/(16π²) is removed. Colour order, helicity
    /// order and phases are already those of `GgBorn`; this is checked with the tree of both programs
    /// and with the interferences.
    pub fn from_one_loop(p: &PhaseSpacePoint, m: &OneLoop) -> Result<Self, String> {
        if m.channel != oneloop_live::kinematics::Channel::Gg
            || m.n_light != 5
            || m.last_order < 1
            || m.helicities.len() != 16
        {
            return Err(
                "the gg poles need the five-flavour one-loop gg amplitude through epsilon^1".into(),
            );
        }
        let born = GgBorn::from_point(p)?;
        let (difference, largest) = tree_difference(&born, m)?;
        for (d, b) in difference.iter().zip(&born.helicities) {
            let miss = d.iter().copied().map(size).fold(0., f64::max) / largest;
            if !(miss <= SAME_STATES) {
                return Err(format!(
                    "one-loop input: the trees of the two programs differ by {miss:.1e} of the largest amplitude at helicity {:?}, limit {SAME_STATES:.0e}",
                    b.helicities
                ));
            }
        }
        let rows = |o: usize| -> Result<[Vector; 16], String> {
            let mut out = [[ZERO; 3]; 16];
            for ((h, b), out) in m.helicities.iter().zip(&born.helicities).zip(&mut out) {
                let v = &h.amplitudes[HARD].value[o];
                let row: Vector = array::from_fn(|k| C64::new(v[k].re, v[k].im));
                let [x, y] = b.amplitudes;
                let given = h.interference[HARD].value[o];
                let miss = size(dot(&[x, y, ZERO], &row) - C64::new(given.re, given.im));
                let scale = largest * row.iter().copied().map(size).fold(0., f64::max);
                // At most 2·Σ|gram| = 72 terms of this size.
                if !(miss <= 72. * SAME_STATES * scale) {
                    return Err(format!(
                        "one-loop input: amplitude and interference differ at helicity {:?}",
                        b.helicities
                    ));
                }
                *out = row.map(|z| z * REMOVE_LOOP_FACTOR);
            }
            Ok(out)
        };
        let mut out =
            Self::from_colours(p, m.mu_squared, rows(ORDER[0])?, Some(rows(ORDER[1])?))?;
        out.source = "computed at this event through epsilon^1 by oneloop_live: ordered 5F MS-bar hard colour amplitudes, converted to alpha_s/(4pi) expansion";
        Ok(out)
    }
}

/// Errors of the poles from those of the one-loop input. All sums are linear, no error is assumed
/// to compensate another.
fn errors(
    p: &PhaseSpacePoint,
    m: &OneLoop,
    poles: &FullGluonPoles,
) -> Result<ComputedOneLoop, String> {
    let soft = SoftMatrix::new(p, m.mu_squared)?;
    let born = GgBorn::from_point(p)?;
    let (difference, largest) = tree_difference(&born, m)?;
    let tree = |i: usize| -> Vector {
        let [x, y] = born.helicities[i].amplitudes;
        [x, y, ZERO]
    };
    let weight = (GAMMA_PRIME / 4.).abs() * REMOVE_LOOP_FACTOR;
    let projected = |o: usize| {
        let of = |x: &oneloop_live::api::Interference| PoleError {
            abs_error: weight * x.error[o],
            input_error: weight * x.input[o],
        };
        PoleErrors {
            by_helicity: array::from_fn(|i| of(&m.helicities[i].interference[HARD])),
            spin_sum: of(&m.interference[HARD]),
        }
    };
    let summed = |by_helicity: [PoleError; 16]| PoleErrors {
        by_helicity,
        spin_sum: by_helicity.into_iter().fold(PoleError::default(), PoleError::plus),
    };
    let mixing = summed(array::from_fn(|i| {
        let w = mixing_weights(&soft, born.helicities[i].amplitudes);
        let a = &m.helicities[i].amplitudes[HARD];
        let sum = |e: &[f64]| e.iter().zip(w).map(|(e, w)| e * w).sum::<f64>() * REMOVE_LOOP_FACTOR;
        PoleError {
            abs_error: sum(&a.error[ORDER[0]]),
            input_error: sum(&a.input[ORDER[0]]),
        }
    }));
    let hard = |i: usize, o: usize| -> Vector {
        let v = &m.helicities[i].amplitudes[HARD].value[o];
        array::from_fn(|k| C64::new(v[k].re, v[k].im) * REMOVE_LOOP_FACTOR)
    };
    // Rounding of 2<B|v>, and the change of 2<B|v> if B changes by the difference of the trees and v by `dv`.
    let contraction = |v: &dyn Fn(usize) -> Vector, dv: &dyn Fn(&Vector) -> Vector| {
        summed(array::from_fn(|i| {
            let (b, v, d) = (tree(i), v(i), &difference[i]);
            PoleError {
                abs_error: ROUNDING * terms(&b, &v) + terms(d, &v) + terms(&b, &dv(d)),
                input_error: 0.,
            }
        }))
    };
    let sum = |a: Vector, b: Vector| -> Vector { array::from_fn(|k| a[k] + b[k]) };
    let last = |i: usize, o: usize| hard(i, o).map(|z| z * (GAMMA_PRIME / 4.));
    let double = projected(ORDER[0])
        .plus(&contraction(&|i| poles.helicities[i].universal_upper_colour[2], &|d| soft.upper(*d)[2]))
        .plus(&contraction(&|i| last(i, ORDER[0]), &|_| [ZERO; 3]));
    let mixing = mixing.plus(&contraction(
        &|i| soft.gamma0(hard(i, ORDER[0])).map(|z| z / 2.),
        &|_| [ZERO; 3],
    ));
    let hv_single = mixing.plus(&projected(ORDER[1])).plus(&contraction(
        &|i| sum(poles.helicities[i].universal_single_colour, last(i, ORDER[1])),
        &|d| soft.gamma1(*d).map(|z| z / 4.),
    ));
    let d = &m.diagnostics;
    Ok(ComputedOneLoop {
        last_epsilon_power: m.last_order,
        bits: d.bits,
        reason_for_more_bits: d.repeated.clone(),
        two_way_difference: d.two_way_difference,
        pole_rest: d.pole_rest,
        largest_relation_miss: d.relations.iter().map(|r| r.miss).fold(0., f64::max),
        tree_difference: difference.iter().flatten().copied().map(size).fold(0., f64::max) / largest,
        double,
        single_finite_colour_mixing: mixing,
        hv_single,
        rule: "Linear propagation of the errors stated by oneloop_live. double: 6 times the error of 2<B|H1[0]>. hv_single: sum over ordered colours of |<B|Gamma0 e_k>| times the error of H1[0]_k, plus 6 times the error of 2<B|H1[1]>. abs_error adds 64 units of the last place of the sum of absolute terms, and the effect of the difference between the trees of the two programs. input_error is the rounding of the momenta in the one-loop input only.",
    })
}

/// All four HV poles from a one-loop amplitude of `oneloop_live` at the same event.
pub(super) fn from_one_loop(
    p: &PhaseSpacePoint,
    m: &OneLoop,
    cdr_hard_epsilon_one: Option<C64>,
) -> Result<FullGluonPoles, String> {
    let mut hard = ProjectedGluonHard::from_one_loop(p, m)?;
    if let Some(cdr) = cdr_hard_epsilon_one {
        hard = hard.with_cdr_epsilon_one(cdr)?;
    }
    let mut out = full_gluon_poles(p, m.mu_squared, Some(&hard))?;
    out.computed_one_loop = Some(errors(p, m, &out)?);
    Ok(out)
}

/// The one call of the program and of the Python module. Without `hard` the one-loop input is
/// computed at the event; an event that `oneloop_live` refuses is refused with its reason.
/// `tree_poles_only` returns ε⁻⁴ and ε⁻³ from the Born, without a loop.
pub fn full_gluon_poles_at_event(
    p: &PhaseSpacePoint,
    mu_squared: f64,
    hard: Option<&SuppliedGluonHard>,
    cdr_hard_epsilon_one: Option<C64>,
    tree_poles_only: bool,
) -> Result<FullGluonPoles, String> {
    if tree_poles_only && (hard.is_some() || cdr_hard_epsilon_one.is_some()) {
        return Err(
            "tree_poles_only uses no one-loop input: leave out one_loop_hard and cdr_hard_epsilon_one"
                .into(),
        );
    }
    if tree_poles_only || hard.is_some() {
        return full_gluon_poles_with_input(p, mu_squared, hard, cdr_hard_epsilon_one);
    }
    let (_, one_loop) = crate::live::one_loop(
        Channel::Gg,
        p.momenta(),
        p.top_mass(),
        p.higgs_mass(),
        mu_squared,
        5,
        1,
    )?;
    from_one_loop(p, &one_loop, cdr_hard_epsilon_one)
}
