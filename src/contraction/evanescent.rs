//! Joint Born/loop external density for the difference of the inclusive CDR
//! and HV gluon spin sums. External momenta are four-dimensional. The two
//! massive external spin states have normalized spectator trace at every D.

use super::algebra::Clifford;
use crate::{
    amplitude::{C64, GG_COLOUR_GRAM, visit_evanescent_external},
    kinematics::PhaseSpacePoint,
};
use std::array;

#[derive(Clone, Copy, Debug, Default, serde::Serialize)]
pub enum EvanescentColour {
    #[default]
    All,
    /// Project the loop onto the [T^a,T^b] colour subspace before interference.
    AntisymmetricOctet,
    /// Independent weights for each ordered Born colour and the two ordered
    /// plus singlet loop colours, before the doubled spin interference.
    OrderedWeights([[f64; 3]; 2]),
}

pub(super) struct EvanescentDensity {
    dim: usize,
    spin: usize,
    // Ordered loop colours; the external pivot normalization is applied after sampling.
    tensors: [Vec<C64>; 3],
}

impl EvanescentDensity {
    pub(super) fn new(
        point: &PhaseSpacePoint,
        dim: usize,
        colour: EvanescentColour,
    ) -> Result<Self, String> {
        if !(5..=10).contains(&dim) {
            return Err(
                "the external gluon density requires integer dimension 5 through 10".into(),
            );
        }
        if let EvanescentColour::OrderedWeights(w) = colour
            && w.iter().flatten().any(|v| !v.is_finite())
        {
            return Err("every ordered external colour weight must be finite".into());
        }
        let c = Clifford::new(dim)?;
        let mut out = Self {
            dim,
            spin: c.spin,
            tensors: array::from_fn(|_| vec![C64::default(); dim * dim * c.spin * c.spin]),
        };
        // γ^(4+i) = i γ5 ⊗ τ_i. The upper Weyl block of γ5 is −1.
        let tau = |i, r, s| c.element(4 + i, 4 * r, 4 * s) * C64::new(0., 1.);
        visit_evanescent_external(point, |state, u, v, beams, different| {
            let [a, b] = state.amplitudes;
            let metric = |born: [C64; 2]| {
                array::from_fn(|j| {
                    born[0].conj() * GG_COLOUR_GRAM[0][j] + born[1].conj() * GG_COLOUR_GRAM[1][j]
                })
            };
            let weights: [C64; 3] = match colour {
                EvanescentColour::All => metric([a, b]),
                EvanescentColour::AntisymmetricOctet => metric([(a - b) * 0.5, (b - a) * 0.5]),
                EvanescentColour::OrderedWeights(w) => {
                    array::from_fn(|j| a.conj() * w[0][j] + b.conj() * w[1][j])
                }
            };
            let colours = weights.map(|v| v * (2. / c.copies as f64));
            // The Born and loop share both spectator endpoints: keep τ_i τ_j
            // inside Tr(B†M). Two separate normalized spinor traces would
            // erase the one-axis and orthogonal-axis amplitudes.
            let mut add = |axes: [Option<usize>; 2]| {
                let vector = |leg: usize, mu: usize| match axes[leg] {
                    Some(i) => C64::new(f64::from(mu == 4 + i), 0.),
                    None => beams[leg]
                        .and_then(|e| e.get(mu))
                        .copied()
                        .unwrap_or_default(),
                };
                for r in 0..c.copies {
                    for s in 0..c.copies {
                        let word = match axes {
                            [Some(i), Some(j)] if i == j => C64::new(f64::from(r == s), 0.),
                            [Some(i), Some(j)] => (0..c.copies)
                                .map(|k| tau(i, r, k) * tau(j, k, s))
                                .fold(C64::default(), |sum, z| sum + z),
                            [Some(i), None] | [None, Some(i)] => tau(i, r, s),
                            [None, None] => unreachable!(),
                        };
                        if word == C64::default() {
                            continue;
                        }
                        for mu in 0..dim {
                            let first = vector(0, mu);
                            if first == C64::default() {
                                continue;
                            }
                            for nu in 0..dim {
                                let waves = first * vector(1, nu) * word.conj();
                                if waves == C64::default() {
                                    continue;
                                }
                                for (a, ua) in u.iter().enumerate() {
                                    for (b, vb) in v.iter().enumerate() {
                                        let k = out.offset(mu, nu, 4 * r + a, 4 * s + b);
                                        let open = waves * *ua * *vb;
                                        for (tensor, weight) in out.tensors.iter_mut().zip(colours)
                                        {
                                            tensor[k] += weight * open;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            };
            for i in 0..dim - 4 {
                match beams {
                    [None, Some(_)] => add([Some(i), None]),
                    [Some(_), None] => add([None, Some(i)]),
                    [None, None] if !different => add([Some(i), Some(i)]),
                    [None, None] => {
                        for j in 0..dim - 4 {
                            if j != i {
                                add([Some(i), Some(j)]);
                            }
                        }
                    }
                    [Some(_), Some(_)] => unreachable!(),
                }
            }
        })?;
        Ok(out)
    }

    fn offset(&self, a: usize, b: usize, r: usize, s: usize) -> usize {
        ((a * self.dim + b) * self.spin + r) * self.spin + s
    }

    pub(super) fn element(&self, indices: &[usize], colours: [usize; 4]) -> C64 {
        let pivot = match colours {
            [0, 3, 1, 2] => 0,
            [3, 0, 1, 2] => 1,
            [0, 0, 2, 2] => 2,
            _ => unreachable!("evanescent projection requires an ordered gg colour pivot"),
        };
        self.tensors[pivot][self.offset(indices[0], indices[1], indices[2], indices[3])]
    }
}

#[cfg(test)]
#[path = "evanescent/density_check.rs"]
mod density_check;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        amplitude::{colour_inner_product, evanescent_spin_states},
        calculator::published_anchor,
        contraction::GraphContraction,
        families::{Channel, generate_diagrams, tt_h_model},
    };
    use std::sync::Arc;

    #[test]
    fn ordered_weights_recover_the_full_and_commutator_external_densities() {
        let point = published_anchor().unwrap();
        let gram = [GG_COLOUR_GRAM[0], GG_COLOUR_GRAM[1]];
        let commutator =
            array::from_fn(|i| array::from_fn(|j| (gram[i][j] - gram[1 - i][j]) * 0.5));
        for (selector, weights) in [
            (EvanescentColour::All, gram),
            (EvanescentColour::AntisymmetricOctet, commutator),
        ] {
            let standard = EvanescentDensity::new(&point, 6, selector).unwrap();
            let explicit =
                EvanescentDensity::new(&point, 6, EvanescentColour::OrderedWeights(weights))
                    .unwrap();
            let (worst, scale) = standard
                .tensors
                .iter()
                .flatten()
                .zip(explicit.tensors.iter().flatten())
                .fold((0f64, 0f64), |(worst, scale), (a, b)| {
                    let d = *a - *b;
                    (worst.max(d.re.hypot(d.im)), scale.max(a.re.hypot(a.im)))
                });
            assert!(scale > 0. && worst < 5e-15 * scale);
        }
        let mut invalid = gram;
        invalid[1][2] = f64::NAN;
        assert!(
            EvanescentDensity::new(&point, 6, EvanescentColour::OrderedWeights(invalid)).is_err()
        );
    }

    #[test]
    fn joint_spectator_trace_preserves_the_order_of_two_gluon_vertices() {
        // Choose an open test current γ·e1 γ·e2 with colour TaTb. It
        // distinguishes one axis, equal axes and the sign of τ_a τ_b.
        // This test uses only numerical wavefunctions and Clifford matrices.
        let p = published_anchor().unwrap();
        let four = Clifford::new(4).unwrap();
        for dim in 5..=8 {
            let c = Clifford::new(dim).unwrap();
            let density = EvanescentDensity::new(&p, dim, EvanescentColour::All).unwrap();
            let mut trace = C64::default();
            for mu in 0..dim {
                for nu in 0..dim {
                    let metric = if (mu == 0) == (nu == 0) { 1. } else { -1. };
                    for r in 0..c.spin {
                        for s in 0..c.spin {
                            let weight = density.element(&[mu, nu, r, s], [0, 3, 1, 2]) * metric;
                            if weight == C64::default() {
                                continue;
                            }
                            let chain = (0..c.spin)
                                .map(|k| c.element(mu, r, k) * c.element(nu, k, s))
                                .fold(C64::default(), |v, x| v + x);
                            trace += weight * chain;
                        }
                    }
                }
            }
            let mut factored = C64::default();
            visit_evanescent_external(&p, |state, u, v, beams, _| {
                let mut q = *v;
                for e in beams.into_iter().rev() {
                    q = match e {
                        None => std::array::from_fn(|i| {
                            q[i] * C64::new(0., if i < 2 { 1. } else { -1. })
                        }),
                        Some(e) => std::array::from_fn(|r| {
                            let mut out = C64::default();
                            for mu in 0..4 {
                                for s in 0..4 {
                                    out += four.element(mu, r, s)
                                        * q[s]
                                        * e[mu]
                                        * (if mu == 0 { 1. } else { -1. });
                                }
                            }
                            out
                        }),
                    };
                }
                let amplitude = q
                    .iter()
                    .zip(u)
                    .fold(C64::default(), |a, (v, u)| a + *v * *u);
                let born = [state.amplitudes[0], state.amplitudes[1], C64::default()];
                let eps = -0.5 * (dim - 4) as f64;
                let n = eps * (state.weights[0] + eps * state.weights[1]);
                factored += colour_inner_product(
                    &born,
                    &GG_COLOUR_GRAM,
                    &[amplitude, C64::default(), C64::default()],
                ) * (2. * n);
            })
            .unwrap();
            let delta = trace - factored;
            assert!(
                delta.re.hypot(delta.im) < 3e-12 * factored.re.hypot(factored.im),
                "D={dim} trace {trace:?} factored {factored:?}"
            );
        }
    }

    #[test]
    fn joint_density_mass_counterterm_matches_differentiating_the_native_trees() {
        use crate::contraction::{network::Inputs, pivots, spin_states};
        let point = published_anchor().unwrap();
        let m = point.top_mass();
        let dim = 6;
        let density = Arc::new(EvanescentDensity::new(&point, dim, EvanescentColour::All).unwrap());
        let trees = generate_diagrams(Channel::Gg, 0, tt_h_model().unwrap()).unwrap();
        let states = spin_states(Channel::Gg, &point).unwrap();
        let mut shifted = [C64::default(); 2];
        let h = 1e-5;
        for diagram in &trees.diagrams {
            let graph =
                GraphContraction::with_density(diagram, Channel::Gg, dim, Some(density.clone()))
                    .unwrap();
            let (edges, factor) = graph.edges(&point, &vec![0.; dim]).unwrap();
            for (i, new_mass) in [m * (1. - h), m * (1. + h)].into_iter().enumerate() {
                let mut propagators = factor;
                for e in graph.routed.iter().filter(|e| e.tree_mass == Some(6)) {
                    let q = &edges[e.edge];
                    let square = q[0] * q[0] - q[1..].iter().map(|v| v * v).sum::<f64>();
                    propagators *= (square - m * m) / (square - new_mass * new_mass);
                }
                let input = Inputs {
                    momenta: point.momenta(),
                    edges: &edges,
                    states: &states,
                    colours: [0; 4],
                    top_mass: new_mass,
                };
                let fixed = pivots(Channel::Gg)
                    .into_iter()
                    .map(|colours| {
                        (
                            colours,
                            graph
                                .net
                                .prepare(graph.root, &Inputs { colours, ..input }, &graph.degrees)
                                .unwrap(),
                        )
                    })
                    .collect::<Vec<_>>();
                shifted[i] += graph
                    .net
                    .sample_evanescent(&graph.sampling, &input, &fixed)
                    .unwrap()
                    * propagators;
            }
        }
        let measured = (shifted[1] - shifted[0]) / (2. * h);
        let expected =
            evanescent_spin_states(&point)
                .unwrap()
                .iter()
                .fold(C64::default(), |sum, row| {
                    let v = [row.amplitudes[0], row.amplitudes[1], C64::default()];
                    let dm = [
                        row.internal_mass_insertion[0],
                        row.internal_mass_insertion[1],
                        C64::default(),
                    ];
                    let eps = -0.5 * (dim - 4) as f64;
                    let n = eps * (row.weights[0] + eps * row.weights[1]);
                    sum + colour_inner_product(&v, &GG_COLOUR_GRAM, &dm) * C64::new(0., -2. * n)
                });
        let error = measured - expected;
        assert!(
            error.re.hypot(error.im) < 2e-8 * expected.im.abs(),
            "native mass derivative {measured:?}, analytic {expected:?}"
        );
    }

    #[test]
    fn joint_external_density_reproduces_all_integer_dimensional_born_interferences() {
        let point = published_anchor().unwrap();
        let graphs = generate_diagrams(Channel::Gg, 0, tt_h_model().unwrap()).unwrap();
        for dim in 5..=8 {
            let density =
                Arc::new(EvanescentDensity::new(&point, dim, EvanescentColour::All).unwrap());
            let mut measured = C64::default();
            for diagram in &graphs.diagrams {
                let graph = GraphContraction::with_density(
                    diagram,
                    Channel::Gg,
                    dim,
                    Some(density.clone()),
                )
                .unwrap();
                measured += graph
                    .prepare(&point)
                    .unwrap()
                    .evanescent(&vec![0.; dim])
                    .unwrap();
            }
            let eps = -0.5 * (dim - 4) as f64;
            let expected = evanescent_spin_states(&point)
                .unwrap()
                .iter()
                .map(|row| {
                    let v = [row.amplitudes[0], row.amplitudes[1], C64::default()];
                    let multiplicity = eps * (row.weights[0] + eps * row.weights[1]);
                    colour_inner_product(&v, &GG_COLOUR_GRAM, &v) * C64::new(0., -2. * multiplicity)
                })
                .fold(C64::default(), |a, b| a + b);
            let error = measured - expected;
            assert!(
                error.re.hypot(error.im) < 3e-12 * expected.im.abs(),
                "D={dim} raw native {measured:?}, independently factorized {expected:?}"
            );
        }
    }
}
