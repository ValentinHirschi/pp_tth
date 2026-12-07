//! Continue the unaveraged gluon polarization sums into D=4−2ε at fixed
//! four-dimensional external momenta. If N=D−4, a single evanescent index
//! has multiplicity N, two equal indices N, and two unequal indices N(N−1).
//! Their spin traces have tr(1)=4 independent of the spin dimension.
use super::*;

pub(crate) struct EvanescentState {
    pub amplitudes: [C64; 2],
    pub internal_mass_insertion: [C64; 2],
    pub light_current: C64,
    /// Coefficients of ε and ε² in this polarization multiplicity.
    pub weights: [f64; 2],
}

/// CDR spin/colour sum of 2⟨Born | [Tᵃ,Tᵇ] J⟩, as the coefficients
/// of ε⁰, ε¹ and ε² for D=4−2ε. J is GgBornHelicity::light_quark_current.
/// The complex normalization retains the signed absorptive projection when
/// a complex scalar form factor multiplies J. Orthogonal evanescent axes
/// have zero J, so the ε² coefficient vanishes for this tensor.
pub fn gg_cdr_commutator_interference(point: &PhaseSpacePoint) -> Result<[C64; 3], String> {
    GgBorn::from_point(point)?.cdr_commutator_interference()
}

impl GgBorn {
    /// The same CDR overlap, reusing this event's four-dimensional helicities.
    pub fn cdr_commutator_interference(&self) -> Result<[C64; 3], String> {
        let project = |[a, b]: [C64; 2], j: C64| {
            let zero = C64::default();
            crate::amplitude::colour_inner_product(&[a, b, zero], &GG_COLOUR_GRAM, &[j, -j, zero])
                * 2.
        };
        let mut sum = [C64::default(); 3];
        for h in &self.helicities {
            sum[0] += project(h.amplitudes, h.light_quark_current);
        }
        for h in evanescent_spin_states(self.phase_space_point())? {
            let overlap = project(h.amplitudes, h.light_current);
            for (k, weight) in h.weights.iter().enumerate() {
                sum[k + 1] += overlap * *weight;
            }
        }
        Ok(sum)
    }
}

fn axial(e: &Spinor, p: &[f64; 4], other: &[f64; 4]) -> Spinor {
    let shift = contract(e, &other.map(|k| C64::new(k, 0.))) / dot(p, other);
    array::from_fn(|i| e[i] - shift * p[i])
}

/// An evanescent slash is −iγ₅⊗τ_i. The Euclidean τ_i anticommute
/// for different axes and commute with the four-dimensional Dirac matrices.
/// Put τ₁τ₂ in canonical order; the reversed two-axis primitive changes sign.
pub(super) fn extra_slash(x: &Spinor) -> Spinor {
    let i = C64::new(0., 1.);
    [x[0] * i, x[1] * i, -x[2] * i, -x[3] * i]
}

pub(crate) fn evanescent_spin_states(
    point: &PhaseSpacePoint,
) -> Result<Vec<EvanescentState>, String> {
    let mut rows = Vec::with_capacity(24);
    visit_evanescent(point, |h, _, _, _, _, _| rows.push(h))?;
    Ok(rows)
}

/// Open top spinors and the four-dimensional parts of the gluon polarizations.
/// A missing vector stands for a unit extra axis. If both are absent, the last
/// flag distinguishes two orthogonal axes from a repeated one.
pub(crate) fn visit_evanescent_external(
    point: &PhaseSpacePoint,
    mut visit: impl FnMut(EvanescentState, &Spinor, &Spinor, [Option<&Spinor>; 2], bool),
) -> Result<(), String> {
    visit_evanescent(point, |h, _, u, v, beams, different| {
        visit(h, u, v, beams, different);
    })
}

pub(super) fn visit_evanescent(
    point: &PhaseSpacePoint,
    mut visit: impl FnMut(EvanescentState, &Tree<'_>, &Spinor, &Spinor, [Option<&Spinor>; 2], bool),
) -> Result<(), String> {
    let tree = Tree::new(point);
    let states = ExternalStates::from_point(Channel::Gg, point)?;
    let [p1, p2, _, _, k] = point.momenta();
    let beam = [
        states.beam1.map(|e| axial(&e, p1, p2)),
        states.beam2.map(|e| axial(&e, p2, p1)),
    ];
    let difference = array::from_fn(|i| C64::new(p1[i] - p2[i], 0.));
    for u in &states.top_bar {
        for v in &states.antitop {
            let (h, dm_h) = heavy_currents(
                u,
                v,
                k,
                point.top_mass(),
                tree.left[2].inverse_denominator,
                tree.right[2].inverse_denominator,
            );
            let same_axis = -contract(&h, &difference) / (2. * dot(p1, p2));
            let dm_same_axis = -contract(&dm_h, &difference) / (2. * dot(p1, p2));
            // The common axial reference makes both physical vectors orthogonal
            // to both beams. The three-gluon vertex survives for equal extra axes.
            let mut add = |vectors: [Option<&Spinor>; 2], unequal: bool| {
                let equal = vectors.iter().all(Option::is_none) && !unequal;
                let current = if equal { same_axis } else { C64::default() };
                let dm = if equal { dm_same_axis } else { C64::default() };
                let mut amplitudes = [current, -current];
                let mut internal_mass_insertion = [dm, -dm];
                for (order, [first, second]) in [[0, 1], [1, 0]].into_iter().enumerate() {
                    let sign = if unequal && order == 1 { -1. } else { 1. };
                    for vertices in [[2, first, second], [first, 2, second], [first, second, 2]] {
                        let (value, insertion) =
                            tree.ordered_line(vertices, u, v, |i, x| match i {
                                2 => *x,
                                _ => vectors[i]
                                    .map_or_else(|| extra_slash(x), |e| slash_vector(e, x)),
                            });
                        amplitudes[order] += value * sign;
                        internal_mass_insertion[order] += insertion * sign;
                    }
                }
                visit(
                    EvanescentState {
                        amplitudes,
                        internal_mass_insertion,
                        light_current: current,
                        weights: if unequal { [2., 4.] } else { [-2., 0.] },
                    },
                    &tree,
                    u,
                    v,
                    vectors,
                    unequal,
                );
            };
            for i in 0..2 {
                add([None, Some(&beam[1][i])], false);
                add([Some(&beam[0][i]), None], false);
            }
            add([None, None], false);
            add([None, None], true);
        }
    }
    Ok(())
}
