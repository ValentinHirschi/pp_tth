//! The N⁻² coefficient of the one-loop hard interference divided by N²−1.
//! Contract the open heavy line with two abelian beam insertions and one
//! exchanged gauge boson. Before the metric, the one-loop Fierz trace
//! subtraction contributes −1/(2N). The Born metric contributes −1/(4N).

use crate::{
    amplitude::{C64, GgBorn, evanescent_spin_states},
    contraction::{DiagramProjector, EvanescentColour, EvanescentProjector, MasterProjection},
    families::{Channel, Inventory, RoutedGraph, generate_diagrams, route_diagram, tt_h_model},
    kinematics::PhaseSpacePoint,
    master_bank::SectorCatalog,
    ordered_solution::OrderedPhysicalSolution,
    renormalization::{TopCoupling, UvCounterterms},
    virtual_amplitude::check_scalar_point,
};
use serde::Serialize;
use std::{collections::BTreeMap, f64::consts::PI, time::Instant};

const ZERO: C64 = C64 { re: 0., im: 0. };
const CF: f64 = 4. / 3.;

/// The Fierz weight for the ordered SU(3) loop coefficient is CF with no
/// external gluon between the two loop endpoints and −1/6 otherwise. A
/// second ordering with both external insertions also contains a singlet,
/// which the ordered-sum projection removes.
fn enclosed_beams(g: &RoutedGraph) -> Result<Option<usize>, String> {
    Ok(open_exchange(g)?.and_then(|(count, direct)| direct.then_some(count)))
}

fn bare_weight(enclosed: usize) -> f64 {
    (if enclosed == 0 { 1. / CF } else { -6. }) / 8.
}

/// Weight of an open-line abelian graph after summing both ordered Born
/// and loop colour amplitudes. The resulting interference multiplies
/// (N²−1)/N². A graph outside this 48-graph sector has no weight.
pub fn ordered_sum_weight(graph: &RoutedGraph) -> Result<Option<f64>, String> {
    Ok(enclosed_beams(graph)?.map(bare_weight))
}

/// Identify a gluon exchanged between two vertices of the open heavy line.
/// A beam can enter the line directly or through a two-beam three-gluon tree.
/// The latter preserves a commutator that contributes to the ordered diagonal.
pub(super) fn open_exchange(g: &RoutedGraph) -> Result<Option<(usize, bool)>, String> {
    let gluons: Vec<_> = g
        .edges
        .iter()
        .filter(|e| e.pdg == 21 && e.slot.is_some())
        .collect();
    if gluons.len() != 1 || g.edges.iter().any(|e| ![6, 21].contains(&e.pdg.abs())) {
        return Ok(None);
    }
    let mut neighbours: BTreeMap<_, Vec<_>> = BTreeMap::new();
    for edge in g.edges.iter().filter(|e| e.pdg.abs() == 6) {
        neighbours.entry(edge.source).or_default().push(edge.target);
        neighbours.entry(edge.target).or_default().push(edge.source);
    }
    let [left, right, top, anti, _] = g.external_vertices;
    if !neighbours.contains_key(&top) || !neighbours.contains_key(&anti) || top == anti {
        return Ok(None);
    }
    let mut line = vec![top];
    let mut current = top;
    while current != anti {
        let next: Vec<_> = neighbours[&current]
            .iter()
            .filter(|v| !line.contains(v))
            .copied()
            .collect();
        if next.len() != 1 {
            return Ok(None);
        }
        current = next[0];
        line.push(current);
    }
    if line.len() != neighbours.len() {
        return Ok(None);
    }
    let position = |id| line.iter().position(|v| *v == id);
    let (Some(a), Some(b)) = (position(gluons[0].source), position(gluons[0].target)) else {
        return Ok(None);
    };
    let span = a.min(b) + 1..a.max(b);
    let tree: Vec<_> = g
        .edges
        .iter()
        .filter(|e| e.pdg == 21 && e.slot.is_none())
        .collect();
    let mut insertions: Vec<_> = [left, right].into_iter().filter_map(position).collect();
    for edge in &tree {
        let contacts: Vec<_> = [edge.source, edge.target]
            .into_iter()
            .filter_map(position)
            .collect();
        if contacts.len() != 1 {
            return Ok(None);
        }
        insertions.push(contacts[0]);
    }
    Ok(Some((
        insertions.into_iter().filter(|v| span.contains(v)).count(),
        tree.is_empty(),
    )))
}

/// Doubled Born and internal-mass-insertion overlaps before a colour metric,
/// at ε⁰, ε¹, ε². The physical term uses the same two spin states per leg as HV.
fn spin_overlaps(
    point: &PhaseSpacePoint,
    physical: &GgBorn,
) -> Result<([C64; 3], [C64; 3]), String> {
    let mut born = [ZERO; 3];
    let mut dm = [ZERO; 3];
    let mut add = |r: usize, w: f64, a: [C64; 2], da: [C64; 2]| {
        let b = a[0] + a[1];
        born[r] += b.conj() * b * (2. * w);
        dm[r] += b.conj() * (da[0] + da[1]) * (2. * w);
    };
    for h in &physical.helicities {
        add(0, 1., h.amplitudes, h.internal_mass_insertion);
    }
    for h in evanescent_spin_states(point)? {
        for (i, w) in h.weights.into_iter().enumerate() {
            add(i + 1, w, h.amplitudes, h.internal_mass_insertion);
        }
    }
    Ok((born, dm))
}

#[derive(Serialize)]
pub struct AbelianGluonHard {
    pub epsilon_powers: [i32; 4],
    pub pure_colour: &'static str,
    pub mu_squared: f64,
    pub graphs_by_enclosed_beams: [Vec<String>; 3],
    pub bare_hv: [C64; 4],
    pub bare_cdr_minus_hv: [C64; 4],
    pub ultraviolet_hv: [C64; 4],
    pub ultraviolet_cdr_minus_hv: [C64; 4],
    pub minimal_ir_hv: [C64; 4],
    pub minimal_ir_cdr_minus_hv: [C64; 4],
    pub hard_hv: [C64; 4],
    pub hard_cdr: [C64; 4],
    pub scalar_error_hv: [f64; 4],
    pub scalar_error_cdr_minus_hv: [f64; 4],
    pub seconds: f64,
}

impl AbelianGluonHard {
    /// Compute the open-line colour coefficient in top-mass units and at μ=mt
    /// from an ordered physical source and its complex scalar error estimates.
    pub fn from_solution(
        point: &PhaseSpacePoint,
        bank: &OrderedPhysicalSolution,
    ) -> Result<Self, String> {
        let start = Instant::now();
        if bank.channel.as_deref() != Some("gg") || point.top_mass() != 1. {
            return Err(
                "the abelian colour calculation requires a labelled gg solution in top-mass units"
                    .into(),
            );
        }
        check_scalar_point(point, &bank.point)?;
        let graphs = generate_diagrams(Channel::Gg, 1, tt_h_model()?)?.diagrams;
        let routes = graphs
            .iter()
            .map(route_diagram)
            .collect::<Result<Vec<_>, _>>()?;
        let catalog = SectorCatalog::new(&Inventory::from_graphs(&routes));
        let physical = GgBorn::from_point(point)?;
        let external =
            EvanescentProjector::new(point, EvanescentColour::OrderedWeights([[1., 1., 0.]; 2]))?;
        let make = || MasterProjection::new(&catalog, point, 3);
        let mut hv = [make()?, make()?];
        let mut extra = [make()?, make()?];
        let mut names: [Vec<String>; 3] = Default::default();
        for (g, route) in graphs.iter().zip(&routes) {
            if let Some(n) = enclosed_beams(route)? {
                let j = usize::from(n != 0);
                hv[j].add(&DiagramProjector::new(g, Channel::Gg)?.at(point)?)?;
                extra[j].add(&external.graph(g)?)?;
                names[n].push(g.name().to_owned());
            }
        }
        let counts = names.each_ref().map(Vec::len);
        if counts != [18, 20, 10] {
            return Err(format!(
                "the abelian gg graph counts by enclosed beams should be [18, 20, 10], got {counts:?}"
            ));
        }
        let mut bare = [[ZERO; 4]; 2];
        let mut errors = [[0.; 4]; 2];
        for (which, group) in [&hv, &extra].into_iter().enumerate() {
            for (j, weights) in group.iter().enumerate() {
                let factor = bare_weight(j);
                let first = -2 + weights.first_weight_power().unwrap_or(0).min(0);
                // The HEPKit phase and reduced-MS measure are common to both
                // spin projections. Scalar input is raw d^Dk/(iπ^(D/2)).
                let mut scale = vec![-1.];
                for i in 1..=(1 - first) as usize {
                    scale.push(scale[i - 1] * 0.577_215_664_901_532_9 / i as f64);
                }
                let raw = weights.project_scaled(&bank.masters, bank, -2, first, 1, &scale)?;
                for k in 0..4 {
                    let i = (-2 + k as i32 - raw.first) as usize;
                    if which == 1 {
                        bare[which][k] += raw.coefficients[i][0][0] * factor;
                        errors[which][k] += raw.scalar_abs_error[i][0][0] * factor.abs();
                    } else {
                        for (h, tree) in physical.helicities.iter().enumerate() {
                            let w =
                                (tree.amplitudes[0] + tree.amplitudes[1]).conj() * (2. * factor);
                            let l = &raw.coefficients[i][h];
                            let err = &raw.scalar_abs_error[i][h];
                            bare[which][k] += w * (l[0] + l[1]);
                            errors[which][k] += w.re.hypot(w.im) * (err[0] + err[1]);
                        }
                    }
                }
            }
        }
        let (born, dm) = spin_overlaps(point, &physical)?;
        let uv = UvCounterterms::new(Channel::Gg, 1., 1., 5, TopCoupling::Decoupled)?;
        let mut ultraviolet = [[ZERO; 4]; 2];
        let mut minimal = [[ZERO; 4]; 2];
        let cosh = point.invariants().gram()[2][3];
        let coth = cosh / (cosh * cosh - 1.).sqrt();
        let u = C64::new(2. * (1. - cosh.acosh() * coth), 2. * PI * coth);
        for r in 0..3 {
            let spin = usize::from(r > 0);
            for k in r..4 {
                ultraviolet[spin][k] +=
                    (born[r] * 2. + dm[r]) * (2. * PI * PI * uv.mass_insertion[k - r] / CF);
            }
            minimal[spin][1 + r] += born[r] * u * (-1. / 8.);
        }
        let hard_hv = std::array::from_fn(|i| bare[0][i] + ultraviolet[0][i] - minimal[0][i]);
        let hard_cdr =
            std::array::from_fn(|i| hard_hv[i] + bare[1][i] + ultraviolet[1][i] - minimal[1][i]);
        Ok(Self {
            epsilon_powers: [-2, -1, 0, 1],
            pure_colour: "coefficient N^-2 of 2<B|H1>/(N^2-1), a=alpha_s/(4 pi), unit gs and Yukawa",
            mu_squared: 1.,
            graphs_by_enclosed_beams: names,
            bare_hv: bare[0],
            bare_cdr_minus_hv: bare[1],
            ultraviolet_hv: ultraviolet[0],
            ultraviolet_cdr_minus_hv: ultraviolet[1],
            minimal_ir_hv: minimal[0],
            minimal_ir_cdr_minus_hv: minimal[1],
            hard_hv,
            hard_cdr,
            scalar_error_hv: errors[0],
            scalar_error_cdr_minus_hv: errors[1],
            seconds: start.elapsed().as_secs_f64(),
        })
    }
}
