//! Open native graph numerators contracted with physical helicities and an
//! SU(3) colour basis. Momenta and the top mass use the units of the supplied
//! phase-space point. The canonical loop momentum is contravariant with
//! spacelike extra components. Unit couplings mean g_s = |Htt| = 1.
//! The normalized spinor partial trace follows
//! [Anger and Sotnikov](https://arxiv.org/abs/1803.11127).

mod algebra;
mod evanescent;
pub use evanescent::EvanescentColour;
mod assembly;
pub mod kite;
mod network;
mod polynomial;
mod table;
mod two_loop;
mod exact_graph;
pub use exact_graph::{
    ExactBinding, ExactGraph, ExactOneLoop, ExactPointData, NodeTable, SPIN_DIMENSIONS, epsilon_coefficients,
    evaluate_cartesian, interpolate_lower_set,
};
pub use two_loop::{CubicSpinDegree, TwoLoopCheck, TwoLoopEdge, TwoLoopGraphInfo, TwoLoopNumerator, TwoLoopWitness};
mod wide;
pub use assembly::{MasterProjection, MasterValues, NumeratorAccuracy, RawAmplitude};
pub use polynomial::{
    ChartCondition, DiagramProjector, DimensionalCoefficient, EvanescentGraphCheck, EvanescentProjector, HelicityTargets,
    IntegrandCheck, MassInsertionReport, MassInsertionTargets, SamplingCheck,
};
pub use table::{MissingTableRows, PointReductionTable};

use crate::amplitude::{C64, ExternalStates};
use crate::families::{Channel, Family, Shift, external_carriers, route_diagram};
use crate::kinematics::PhaseSpacePoint;
use crate::numerator::{Coordinate, WeightedTargets};
use feynkit_graph::{FeynmanDiagram, NumeratorInterface, expressions::evaluate_overall_factor};
use network::{Inputs, Network};
use std::collections::BTreeMap;
use symbolica::atom::AtomView;

/// Each row follows lexicographic helicity order, minus before plus.
/// QQ entries are [octet, singlet, 0]. GG entries are [TᵃTᵇ,TᵇTᵃ,δᵃᵇI].
pub type ColourHelicities = [[C64; 3]; 16];

fn pivots(channel: Channel) -> Vec<[usize; 4]> {
    match channel {
        Channel::Qqbar => vec![[0, 1, 0, 1], [0, 0, 1, 1]],
        Channel::Gg => vec![[0, 3, 1, 2], [3, 0, 1, 2], [0, 0, 2, 2]],
    }
}

fn decompose(channel: Channel, rows: &[[C64; 16]]) -> ColourHelicities {
    std::array::from_fn(|h| match channel {
        Channel::Qqbar => {
            let octet = rows[0][h] * 2.;
            [octet, rows[1][h] + octet / 6., C64::default()]
        }
        Channel::Gg => [rows[0][h] * 4., rows[1][h] * 4., rows[2][h]],
    })
}

fn spin_states(channel: Channel, p: &PhaseSpacePoint) -> Result<[[[C64; 4]; 2]; 4], String> {
    let s = ExternalStates::from_point(channel, p)?;
    Ok([s.beam1, s.beam2, s.top_bar, s.antitop])
}

fn external_hedges(diagram: &FeynmanDiagram) -> Result<BTreeMap<usize, usize>, String> {
    let external: BTreeMap<_, _> = diagram
        .edges()
        .filter_map(|(id, _, edge)| edge.external.as_ref().map(|e| (id, e.index)))
        .collect();
    diagram
        .half_edges()
        .filter_map(|h| external.get(&h.edge).map(|leg| (h, leg)))
        .map(|(h, leg)| {
            diagram
                .half_edge_id(h)
                .map(|i| (i.0, *leg))
                .ok_or_else(|| "invalid native half-edge".into())
        })
        .collect()
}

fn input_indices(x: AtomView<'_>, net: &mut Network, vec: &mut Vec<usize>) -> Result<(), String> {
    // Keep top-level primitive tensors available to the contraction planner.
    // For example the two colours and two polarizations of a quartic
    // interaction need not form one dense tensor before meeting other edges.
    if let AtomView::Mul(m) = x {
        for v in m.iter() {
            input_indices(v, net, vec)?;
        }
    } else {
        vec.push(net.compile(x)?);
    }
    Ok(())
}

fn native_network_with_density(
    diagram: &FeynmanDiagram,
    channel: Channel,
    spin_dimension: usize,
    density: Option<std::sync::Arc<evanescent::EvanescentDensity>>,
) -> Result<(Network, usize), String> {
    native_network_full(diagram, channel, spin_dimension, density, false)
}

/// With `born_density` the external wavefunctions are replaced by the exact
/// Born spin density leaf of `network::exact`.
fn native_network_full(
    diagram: &FeynmanDiagram,
    channel: Channel,
    spin_dimension: usize,
    density: Option<std::sync::Arc<evanescent::EvanescentDensity>>,
    born_density: bool,
) -> Result<(Network, usize), String> {
    let mut net = Network::new(spin_dimension, external_hedges(diagram)?)?;
    net.born_density = born_density;
    net.bind_couplings(crate::families::unit_qcd_couplings(diagram.model())?);
    let mut factors = vec![];
    for fragment in diagram
        .vertices()
        .map(|(_, v)| &v.numerator)
        .chain(diagram.edges().map(|(_, _, e)| &e.numerator))
        .chain([diagram.numerator_prefactor(), diagram.projector()])
    {
        let (a, _) = NumeratorInterface::export(fragment);
        input_indices(a.as_view(), &mut net, &mut factors)?;
    }
    factors
        .push(net.compile(evaluate_overall_factor(diagram.overall_factor().as_view()).as_view())?);
    factors.extend(match density {
        Some(density) => net.evanescent_external(density)?,
        None => net.external(channel == Channel::Gg)?,
    });
    let root = net.product(factors)?;
    Ok((net, root))
}

struct Edge {
    edge: usize,
    loop_sign: i16,
    shift: Shift,
    tree_mass: Option<i64>,
}

/// A graph evaluated before scalar-target reduction. It retains the native
/// i factors of UFO propagators and vertices. All tree denominators and the
/// native graph weight are included. The routed family carries the loop denominators.
pub struct GraphContraction {
    channel: Channel,
    net: Network,
    root: usize,
    degrees: Vec<u8>,
    sampling: network::SamplingPlan,
    routed: Vec<Edge>,
    closed_fermion: bool,
    pub family: Family,
    pub powers: Vec<usize>,
    pub name: String,
}

impl GraphContraction {
    pub fn new(
        diagram: &FeynmanDiagram,
        channel: Channel,
        spin_dimension: usize,
    ) -> Result<Self, String> {
        Self::with_density(diagram, channel, spin_dimension, None)
    }

    fn with_density(
        diagram: &FeynmanDiagram,
        channel: Channel,
        spin_dimension: usize,
        density: Option<std::sync::Arc<evanescent::EvanescentDensity>>,
    ) -> Result<Self, String> {
        let basis = diagram.loop_momentum_basis();
        if basis.loop_edges.len() > 1 {
            return Err("expected a tree or one-loop graph".into());
        }
        let carriers = external_carriers(diagram)?;
        let columns = basis
            .external_edges
            .iter()
            .map(|e| carriers.get(e).ok_or("unlabelled external carrier"))
            .collect::<Result<Vec<_>, _>>()?;
        let mut family = Family {
            propagators: vec![],
        };
        let mut powers = vec![];
        let (mut sign, mut origin, mut closed_fermion) = (1, [0; 4], false);
        if !basis.loop_edges.is_empty() {
            let r = route_diagram(diagram)?;
            sign = r.transform.sign;
            origin = r.transform.origin;
            closed_fermion = r
                .edges
                .iter()
                .filter(|x| x.slot.is_some())
                .all(|x| (1..=6).contains(&x.pdg.abs()));
            family = r.family;
            powers = r.powers;
        }
        let mut routed = vec![];
        for (id, _, edge) in diagram.edges() {
            let sig = basis
                .edge_signatures
                .get(&id)
                .ok_or("missing native graph routing")?;
            let (loops, external) = sig.integer_coefficients();
            let l = loops.first().copied().unwrap_or(0) as i16;
            if external.len() != columns.len() {
                return Err("mismatched external routing width".into());
            }
            let shift = std::array::from_fn(|i| {
                external
                    .iter()
                    .zip(&columns)
                    .map(|(&a, b)| a as i16 * b[i])
                    .sum::<i16>()
                    - l * origin[i]
            });
            let tree_mass = if l == 0 && edge.external.is_none() {
                let particle = diagram
                    .model()
                    .particle_by_id(edge.particle)
                    .map_err(|e| e.to_string())?;
                Some(if particle.is_massless(diagram.model()) {
                    0
                } else {
                    particle.pdg_code.abs()
                })
            } else {
                None
            };
            routed.push(Edge {
                edge: id.0,
                loop_sign: sign * l,
                shift,
                tree_mass,
            });
        }
        let (net, root) = native_network_with_density(diagram, channel, spin_dimension, density)?;
        let loop_edges = routed
            .iter()
            .filter(|e| e.loop_sign != 0)
            .map(|e| e.edge)
            .collect();
        let degrees = net.degrees(&loop_edges)?;
        let sampling = net.sampling_plan(root, &degrees);
        Ok(Self {
            channel,
            net,
            root,
            degrees,
            sampling,
            routed,
            closed_fermion,
            family,
            powers,
            name: diagram.name().to_owned(),
        })
    }

    pub fn rank(&self) -> usize {
        usize::from(self.degrees[self.root])
    }

    /// Freeze external waves, colour pivots and all loop-independent partial
    /// contractions once for a batch of samples at the same phase-space point.
    pub fn prepare<'a>(&'a self, p: &'a PhaseSpacePoint) -> Result<PreparedGraph<'a>, String> {
        self.prepare_with_states(p, spin_states(self.channel, p)?)
    }

    fn prepare_with_states<'a>(
        &'a self,
        p: &'a PhaseSpacePoint,
        states: [[[C64; 4]; 2]; 4],
    ) -> Result<PreparedGraph<'a>, String> {
        self.prepare_with_numerator_mass(p, states, p.top_mass())
    }

    /// As `prepare_with_states`, but the top mass inside the graph numerator
    /// (fermion propagator numerators) takes the supplied value. All loop and
    /// tree denominators, external momenta, external states and couplings keep
    /// the point's on-shell values. This isolates the numerator part of an
    /// internal top-mass insertion.
    fn prepare_with_numerator_mass<'a>(
        &'a self,
        p: &'a PhaseSpacePoint,
        states: [[[C64; 4]; 2]; 4],
        numerator_mass: f64,
    ) -> Result<PreparedGraph<'a>, String> {
        if !numerator_mass.is_finite() {
            return Err("the numerator top mass must be finite".into());
        }
        let (edges, factor) = self.edges(p, &vec![0.; self.net.clifford.dim])?;
        let mut fixed = vec![];
        for colours in pivots(self.channel) {
            let input = Inputs {
                momenta: p.momenta(),
                edges: &edges,
                states: &states,
                colours,
                top_mass: numerator_mass,
            };
            fixed.push((colours, self.net.prepare(self.root, &input, &self.degrees)?));
        }
        Ok(PreparedGraph {
            graph: self,
            p,
            states,
            edge_shifts: edges,
            factor,
            fixed,
            numerator_mass,
        })
    }

    fn edges(&self, p: &PhaseSpacePoint, k: &[f64]) -> Result<(Vec<Vec<f64>>, f64), String> {
        let d = self.net.clifford.dim;
        if !(k.len() == d && k.iter().all(|x| x.is_finite())) {
            return Err(format!(
                "expected {d} finite components of the canonical loop momentum"
            ));
        }
        let size = self.routed.iter().map(|e| e.edge + 1).max().unwrap_or(0);
        let mut edges = vec![vec![]; size];
        let mut factor = if self.closed_fermion {
            1. / self.net.clifford.copies as f64
        } else {
            1.
        };
        for e in &self.routed {
            let q: Vec<_> = (0..d)
                .map(|mu| {
                    f64::from(e.loop_sign) * k[mu]
                        + if mu < 4 {
                            e.shift
                                .iter()
                                .zip(p.momenta())
                                .map(|(&a, p)| f64::from(a) * p[mu])
                                .sum::<f64>()
                        } else {
                            0.
                        }
                })
                .collect();
            if let Some(pdg) = e.tree_mass {
                let m = match pdg {
                    0 => 0.,
                    6 => p.top_mass(),
                    25 => p.higgs_mass(),
                    _ => return Err(format!("unexpected mass for PDG {pdg}")),
                };
                let den = q[0] * q[0] - q[1..].iter().map(|x| x * x).sum::<f64>() - m * m;
                if den == 0. || !den.is_finite() {
                    return Err(format!("singular tree denominator on edge {}", e.edge));
                }
                factor /= den;
            }
            edges[e.edge] = q;
        }
        Ok((edges, factor))
    }

    pub fn at_colour(
        &self,
        p: &PhaseSpacePoint,
        k: &[f64],
        colours: [usize; 4],
    ) -> Result<[C64; 16], String> {
        let sizes = match self.channel {
            Channel::Qqbar => [3; 4],
            Channel::Gg => [8, 8, 3, 3],
        };
        if colours.into_iter().zip(sizes).any(|(i, n)| i >= n) {
            return Err("external colour index exceeds its representation".into());
        }
        let states = spin_states(self.channel, p)?;
        let (edges, factor) = self.edges(p, k)?;
        self.net
            .evaluate(
                self.root,
                &Inputs {
                    momenta: p.momenta(),
                    edges: &edges,
                    states: &states,
                    colours,
                    top_mass: p.top_mass(),
                },
            )
            .map(|v| v.map(|x| x * factor))
    }

    pub fn evaluate(&self, p: &PhaseSpacePoint, k: &[f64]) -> Result<ColourHelicities, String> {
        let states = spin_states(self.channel, p)?;
        self.evaluate_with_states(p, k, &states)
    }

    /// Contract caller-supplied wavefunctions in the same ordering as
    /// ExternalStates. This permits single-leg gluon Ward tests.
    pub fn evaluate_with_states(
        &self,
        p: &PhaseSpacePoint,
        k: &[f64],
        states: &[[[C64; 4]; 2]; 4],
    ) -> Result<ColourHelicities, String> {
        let (edges, factor) = self.edges(p, k)?;
        self.contract_edges(p, states, &edges, factor, p.top_mass())
    }

    /// The Born insertion m∂/∂m acts only on internal top propagators with all
    /// momenta, external states and the Htt coupling fixed. For ttH Born trees
    /// the complete numerator has degree at most two in m, so the symmetric
    /// difference at m±m gives its exact derivative before rounding.
    pub fn tree_mass_insertion_with_states(
        &self,
        p: &PhaseSpacePoint,
        states: &[[[C64; 4]; 2]; 4],
    ) -> Result<ColourHelicities, String> {
        let heavy: Vec<_> = self
            .routed
            .iter()
            .filter(|e| e.tree_mass == Some(6))
            .collect();
        if self.routed.iter().any(|e| e.loop_sign != 0) || heavy.len() > 2 {
            return Err(
                "expected a ttH Born diagram with at most two internal top propagators".into(),
            );
        }
        let (edges, factor) = self.edges(p, &vec![0.; self.net.clifford.dim])?;
        let m = p.top_mass();
        let mut derivative_of_denominators = 0.;
        for e in heavy {
            let q = &edges[e.edge];
            let den = q[0] * q[0] - q[1..].iter().map(|x| x * x).sum::<f64>() - m * m;
            derivative_of_denominators += 2. * m * m / den;
        }
        let lower = self.contract_edges(p, states, &edges, factor, 0.)?;
        let mut physical = self.contract_edges(p, states, &edges, factor, m)?;
        let upper = self.contract_edges(p, states, &edges, factor, 2. * m)?;
        for h in 0..16 {
            for c in 0..3 {
                physical[h][c] =
                    physical[h][c] * derivative_of_denominators + (upper[h][c] - lower[h][c]) * 0.5;
            }
        }
        Ok(physical)
    }

    fn contract_edges(
        &self,
        p: &PhaseSpacePoint,
        states: &[[[C64; 4]; 2]; 4],
        edges: &[Vec<f64>],
        factor: f64,
        internal_top_mass: f64,
    ) -> Result<ColourHelicities, String> {
        let rows = pivots(self.channel)
            .into_iter()
            .map(|colours| {
                self.net
                    .evaluate(
                        self.root,
                        &Inputs {
                            momenta: p.momenta(),
                            edges,
                            states,
                            colours,
                            top_mass: internal_top_mass,
                        },
                    )
                    .map(|v| v.map(|x| x * factor))
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok(decompose(self.channel, &rows))
    }
}

pub struct PreparedGraph<'a> {
    graph: &'a GraphContraction,
    p: &'a PhaseSpacePoint,
    states: [[[C64; 4]; 2]; 4],
    fixed: Vec<([usize; 4], network::StaticCache)>,
    edge_shifts: Vec<Vec<f64>>,
    factor: f64,
    numerator_mass: f64,
}

impl PreparedGraph<'_> {
    pub fn evaluate(&self, k: &[f64]) -> Result<ColourHelicities, String> {
        let edges = self.sample_edges(k)?;
        let input = self.input(&edges);
        let mut values = self
            .graph
            .net
            .sample(&self.graph.sampling, &input, &self.fixed)?;
        for x in values.iter_mut().flatten() {
            *x *= self.factor;
        }
        Ok(decompose(self.graph.channel, &values))
    }

    fn evanescent(&self, k: &[f64]) -> Result<C64, String> {
        let edges = self.sample_edges(k)?;
        Ok(self.graph.net.sample_evanescent(
            &self.graph.sampling,
            &self.input(&edges),
            &self.fixed,
        )? * self.factor)
    }

    fn evanescent_colours(&self, k: &[f64]) -> Result<[C64; 3], String> {
        let edges = self.sample_edges(k)?;
        Ok(self.graph.net.evanescent_colours(
            &self.graph.sampling, &self.input(&edges), &self.fixed,
        )?.map(|z| z * self.factor))
    }

    fn sample_edges(&self, k: &[f64]) -> Result<Vec<Vec<f64>>, String> {
        if k.len() != self.graph.net.clifford.dim || !k.iter().all(|x| x.is_finite()) {
            return Err("invalid sampled canonical loop momentum".into());
        }
        let mut edges = self.edge_shifts.clone();
        for edge in &self.graph.routed {
            if edge.loop_sign != 0 {
                for (value, q) in edges[edge.edge].iter_mut().zip(k) {
                    *value += f64::from(edge.loop_sign) * q;
                }
            }
        }
        Ok(edges)
    }

    fn input<'a>(&'a self, edges: &'a [Vec<f64>]) -> Inputs<'a> {
        Inputs {
            momenta: self.p.momenta(),
            edges,
            states: &self.states,
            colours: [0; 4],
            top_mass: self.numerator_mass,
        }
    }
}

/// Numerical HV contraction of the exact D-dimensional scalar-target map.
/// For an unsimplified closed fermion trace set `closed_fermion` to true,
/// preserving Tr(1)=4 at every integer spin dimension.
pub struct WeightContraction {
    pub family: Family,
    pub coordinates: [Coordinate; 5],
    channel: Channel,
    net: Network,
    roots: BTreeMap<Vec<i16>, usize>,
    closed_fermion: bool,
}

impl WeightContraction {
    pub fn new(
        weights: &WeightedTargets,
        channel: Channel,
        spin_dimension: usize,
        closed_fermion: bool,
    ) -> Result<Self, String> {
        let mut net = Network::new(spin_dimension, BTreeMap::new())?;
        net.bind_couplings(crate::families::pinned_unit_couplings()?);
        let common = net.compile(weights.common_factor.as_view())?;
        let mut root_inputs = BTreeMap::new();
        for (key, weight) in &weights.terms {
            let mut factors = vec![common];
            input_indices(weight.as_view(), &mut net, &mut factors)?;
            root_inputs.insert(key.clone(), factors);
        }
        let ext = net.external(channel == Channel::Gg)?;
        let mut roots = BTreeMap::new();
        for (key, mut parts) in root_inputs {
            parts.extend_from_slice(&ext);
            roots.insert(key, net.product(parts)?);
        }
        Ok(Self {
            family: weights.family.clone(),
            coordinates: weights.coordinates,
            channel,
            net,
            roots,
            closed_fermion,
        })
    }

    pub fn evaluate(
        &self,
        p: &PhaseSpacePoint,
    ) -> Result<BTreeMap<Vec<i16>, ColourHelicities>, String> {
        let states = spin_states(self.channel, p)?;
        let factor = if self.closed_fermion {
            1. / self.net.clifford.copies as f64
        } else {
            1.
        };
        let ids = self.roots.values().copied().collect::<Vec<_>>();
        let values = pivots(self.channel)
            .into_iter()
            .map(|colours| {
                let input = Inputs {
                    momenta: p.momenta(),
                    edges: &[],
                    states: &states,
                    colours,
                    top_mass: p.top_mass(),
                };
                self.net.evaluate_many(&ids, &input, None)
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok(self
            .roots
            .keys()
            .enumerate()
            .map(|(i, key)| {
                let row: Vec<_> = values
                    .iter()
                    .map(|at_pivot| at_pivot[i].map(|c| c * factor))
                    .collect();
                (key.clone(), decompose(self.channel, &row))
            })
            .collect())
    }
}
