//! Pointwise two-loop HV numerators in the native HEPKit loop basis. The
//! three independent transverse products are μij = −l̃_i·l̃_j. The integer
//! edge signatures retain HEPKit's orientation and routing. Momenta in the
//! public polynomial are in units of the physical top mass. Each output is
//! the unintegrated numerator, including the UFO phase, native symmetry
//! factor, tree propagator denominators and the Feynman sign of a closed
//! quark trace. The strong and top Yukawa couplings have unit magnitude.
//! Each generated massless flavour contributes once. Two-loop integration
//! measures, UV counterterms and IR subtraction enter the amplitude later.
use super::{
    ColourHelicities, decompose,
    network::{Inputs, Network, SamplingPlan, StaticCache},
    pivots,
    polynomial::{interpolate_lower_set, top_units},
    spin_states,
};
use crate::{
    amplitude::{C64, gg_colour_components, qqbar_colour_components},
    families::{Channel, Shift, external_carriers},
    kinematics::PhaseSpacePoint,
};
use feynkit_graph::FeynmanDiagram;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
mod spin_degree;
pub use spin_degree::CubicSpinDegree;
use std::time::Instant;

type Index = [u8; 11];
const ZERO: ColourHelicities = [[C64 { re: 0., im: 0. }; 3]; 16];

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct TwoLoopEdge {
    pub edge: usize,
    pub pdg: i64,
    pub loops: [i16; 2],
    pub shift: Shift,
    pub external: bool,
    pub massless: bool,
    #[serde(default)]
    pub source: Option<usize>,
    #[serde(default)]
    pub target: Option<usize>,
    #[serde(default)]
    pub external_index: Option<usize>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct TwoLoopGraphInfo {
    pub id: String,
    pub name: String,
    pub closed_quark_flavours: Vec<i64>,
    #[serde(default)]
    pub closed_quark_edges: Vec<Vec<usize>>,
    pub loop_directions: Vec<[i16; 2]>,
    pub loop_propagators: usize,
    pub loop_denominators: usize,
    pub external_attachments: usize,
    pub internal_bridges: usize,
    pub edges: Vec<TwoLoopEdge>,
}

impl TwoLoopGraphInfo {
    /// Preserve HEPKit's independent loop momenta and count closed fermion
    /// components by their actual connectivity, including a radiative fermion
    /// trace interrupted by gluon emission vertices.
    pub fn from_diagram(g: &FeynmanDiagram) -> Result<Self, String> {
        let basis = g.loop_momentum_basis();
        if basis.loop_edges.len() != 2 {
            return Err("expected two independent loop momenta".into());
        }
        let external = external_carriers(g)?;
        let columns = basis
            .external_edges
            .iter()
            .map(|i| external.get(i).ok_or("unlabelled external momentum"))
            .collect::<Result<Vec<_>, _>>()?;
        let mut dirs = BTreeSet::new();
        let mut edges = Vec::new();
        for (edge, ends, data) in g.edges() {
            let p = g
                .model()
                .particle_by_id(data.particle)
                .map_err(|e| e.to_string())?;
            let pdg = p.pdg_code;
            let (a, b) = basis
                .edge_signatures
                .get(&edge)
                .ok_or("missing native two-loop edge signature")?
                .integer_coefficients();
            if a.len() != 2 || b.len() != columns.len() {
                return Err("two-loop momentum assignment has inconsistent width".into());
            }
            let loops = [
                i16::try_from(a[0]).map_err(|e| e.to_string())?,
                i16::try_from(a[1]).map_err(|e| e.to_string())?,
            ];
            if let Some(&sign) = loops.iter().find(|&&x| x != 0) {
                let (mut gcd, mut other) = (loops[0].unsigned_abs(), loops[1].unsigned_abs());
                while other > 0 {
                    (gcd, other) = (other, gcd % other);
                }
                let divisor = i16::try_from(gcd).map_err(|e| e.to_string())?;
                dirs.insert(loops.map(|v| v / divisor * sign.signum()));
            }
            let shift = std::array::from_fn(|i| {
                b.iter().zip(&columns).map(|(&x, p)| x as i16 * p[i]).sum()
            });
            edges.push(TwoLoopEdge {
                edge: edge.0,
                pdg,
                loops,
                shift,
                external: data.external.is_some(),
                massless: p.is_massless(g.model()),
                source: ends.source.map(|v| v.0),
                target: ends.target.map(|v| v.0),
                external_index: data.external.as_ref().map(|e| e.index),
            });
        }
        let mut balances: BTreeMap<usize, [i32; 6]> = BTreeMap::new();
        for e in &edges {
            for (vertex, sign) in [(e.source, -1), (e.target, 1)] {
                if let Some(vertex) = vertex {
                    for (total, x) in balances
                        .entry(vertex)
                        .or_default()
                        .iter_mut()
                        .zip(e.loops.into_iter().chain(e.shift))
                    {
                        *total += sign * i32::from(x);
                    }
                }
            }
        }
        if let Some((v, balance)) = balances.iter().find(|(_, sum)| **sum != [0; 6]) {
            return Err(format!(
                "native two-loop momentum conservation failed at vertex {v}: {balance:?}"
            ));
        }
        let mut closed = crate::two_loop::inventory::fermion_components(g)?
            .into_iter()
            .filter(|c| c.external.is_empty())
            .collect::<Vec<_>>();
        closed.sort_by(|a, b| a.pdg.cmp(&b.pdg).then(a.edges.cmp(&b.edges)));
        let closed_quark_flavours = closed.iter().map(|c| c.pdg).collect();
        let closed_quark_edges = closed.into_iter().map(|c| c.edges).collect();
        let loop_vertices = edges
            .iter()
            .filter(|e| e.loops != [0; 2])
            .flat_map(|e| [e.source, e.target].into_iter().flatten())
            .collect::<BTreeSet<_>>();
        let external_attachments = edges
            .iter()
            .filter(|e| e.external)
            .filter_map(|e| e.source.or(e.target))
            .filter(|v| loop_vertices.contains(v))
            .collect::<BTreeSet<_>>()
            .len();
        let loop_propagators = edges.iter().filter(|e| e.loops != [0, 0]).count();
        let internal_bridges = edges
            .iter()
            .filter(|e| !e.external && e.loops == [0, 0])
            .count();
        let loop_denominators = edges
            .iter()
            .filter(|e| e.loops != [0, 0])
            .map(|e| {
                let sign = e.loops.iter().copied().find(|&v| v != 0).unwrap().signum();
                (
                    e.loops.map(|v| v * sign),
                    e.shift.map(|v| v * sign),
                    if e.massless { 0 } else { e.pdg.abs() },
                )
            })
            .collect::<BTreeSet<_>>()
            .len();
        Ok(Self {
            id: format!("{:032x}", g.id().0),
            name: g.name().into(),
            closed_quark_flavours,
            closed_quark_edges,
            loop_directions: dirs.into_iter().collect(),
            loop_propagators,
            loop_denominators,
            external_attachments,
            internal_bridges,
            edges,
        })
    }
}

struct BoundGraph {
    net: Network,
    root: usize,
    plan: SamplingPlan,
    fixed: Vec<([usize; 4], StaticCache)>,
    shifts: Vec<Vec<f64>>,
    factor: f64,
    ranks: [usize; 3],
}

/// A four-gluon vertex has three colour structures with different Lorentz
/// tensors. Contract the separately factored summands through the graph
/// before summing roots, keeping large colour × Lorentz arrays out of memory.
fn two_loop_network(
    g: &FeynmanDiagram,
    graph: &TwoLoopGraphInfo,
    channel: Channel,
    d: usize,
) -> Result<(Network, usize), String> {
    two_loop_network_full(g, graph, channel, d, false)
}

pub(super) fn two_loop_network_full(
    g: &FeynmanDiagram,
    graph: &TwoLoopGraphInfo,
    channel: Channel,
    d: usize,
    born_density: bool,
) -> Result<(Network, usize), String> {
    use feynkit_graph::{NumeratorInterface, expressions::evaluate_overall_factor};
    use symbolica::{atom::AtomView, prelude::AtomCore};
    let quartic = |v: usize| {
        let incident = graph
            .edges
            .iter()
            .filter(|e| e.source == Some(v) || e.target == Some(v))
            .collect::<Vec<_>>();
        let valence: usize = incident
            .iter()
            .map(|e| usize::from(e.source == Some(v)) + usize::from(e.target == Some(v)))
            .sum();
        valence == 4 && incident.iter().all(|e| e.pdg == 21)
    };
    if !g.vertices().any(|(v, _)| quartic(v.0)) {
        return super::native_network_full(g, channel, d, None, born_density);
    }
    let mut net = Network::new(d, super::external_hedges(g)?)?;
    net.born_density = born_density;
    net.bind_couplings(crate::families::unit_qcd_couplings(g.model())?);
    let mut fixed = Vec::new();
    let mut choices = vec![Vec::<usize>::new()];
    for (v, vertex) in g.vertices() {
        let (a, _) = NumeratorInterface::export(&vertex.numerator);
        if !quartic(v.0) {
            super::input_indices(a.as_view(), &mut net, &mut fixed)?;
            continue;
        }
        let expanded = a.expand();
        let options = match expanded.as_view() {
            AtomView::Add(parts) => parts.iter().collect::<Vec<_>>(),
            x => vec![x],
        };
        let mut combinations = Vec::with_capacity(choices.len() * options.len());
        for term in options {
            let mut factor = Vec::new();
            super::input_indices(term, &mut net, &mut factor)?;
            for prior in &choices {
                let mut next = prior.clone();
                next.extend(&factor);
                combinations.push(next);
            }
        }
        choices = combinations;
    }
    for f in g
        .edges()
        .map(|(_, _, e)| &e.numerator)
        .chain([g.numerator_prefactor(), g.projector()])
    {
        let (a, _) = NumeratorInterface::export(f);
        super::input_indices(a.as_view(), &mut net, &mut fixed)?;
    }
    fixed.push(net.compile(evaluate_overall_factor(g.overall_factor().as_view()).as_view())?);
    fixed.extend(net.external(channel == Channel::Gg)?);
    let roots = choices
        .into_iter()
        .map(|mut f| {
            f.extend(&fixed);
            net.product(f)
        })
        .collect::<Result<Vec<_>, _>>()?;
    let root = net.sum(roots)?;
    Ok((net, root))
}

impl BoundGraph {
    fn new(
        g: &FeynmanDiagram,
        info: &TwoLoopGraphInfo,
        channel: Channel,
        d: usize,
        p: &PhaseSpacePoint,
        states: &[[[C64; 4]; 2]; 4],
    ) -> Result<Self, String> {
        let (net, root) = two_loop_network(g, info, channel, d)?;
        let edges_for = |i: Option<usize>| {
            info.edges
                .iter()
                .filter(|e| match i {
                    Some(i) => e.loops[i] != 0,
                    None => e.loops != [0; 2],
                })
                .map(|e| e.edge)
                .collect::<BTreeSet<_>>()
        };
        let deg = net.degrees(&edges_for(None))?;
        let ranks = [
            usize::from(deg[root]),
            usize::from(net.degrees(&edges_for(Some(0)))?[root]),
            usize::from(net.degrees(&edges_for(Some(1)))?[root]),
        ];
        let plan = net.sampling_plan(root, &deg);
        let mut factor =
            1. / (net.clifford.copies as f64).powi(info.closed_quark_flavours.len() as i32);
        let mut shifts = vec![Vec::new(); info.edges.iter().map(|e| e.edge + 1).max().unwrap_or(0)];
        for e in &info.edges {
            let mut q = vec![0.; d];
            for i in 0..4 {
                q[i] = e
                    .shift
                    .iter()
                    .zip(p.momenta())
                    .map(|(&v, p)| f64::from(v) * p[i])
                    .sum();
            }
            if !e.external && e.loops == [0; 2] {
                let m = if e.massless {
                    0.
                } else {
                    match e.pdg.abs() {
                        6 => p.top_mass(),
                        25 => p.higgs_mass(),
                        _ => return Err("unrecognized two-loop tree mass".into()),
                    }
                };
                let den = q[0] * q[0] - q[1..].iter().map(|v| v * v).sum::<f64>() - m * m;
                if !den.is_finite() || den == 0. {
                    return Err("singular two-loop tree propagator".into());
                }
                factor /= den;
            }
            shifts[e.edge] = q;
        }
        let mut fixed = vec![];
        for colours in pivots(channel) {
            fixed.push((
                colours,
                net.prepare(
                    root,
                    &Inputs {
                        momenta: p.momenta(),
                        edges: &shifts,
                        states,
                        colours,
                        top_mass: p.top_mass(),
                    },
                    &deg,
                )?,
            ));
        }
        Ok(Self {
            net,
            root,
            plan,
            fixed,
            shifts,
            factor,
            ranks,
        })
    }

    fn edge_momenta(&self, info: &TwoLoopGraphInfo, k: &[f64], l: &[f64]) -> Vec<Vec<f64>> {
        let mut edges = self.shifts.clone();
        for e in &info.edges {
            for ((v, a), b) in edges[e.edge].iter_mut().zip(k).zip(l) {
                *v += f64::from(e.loops[0]) * a + f64::from(e.loops[1]) * b;
            }
        }
        edges
    }
    fn at_colour(
        &self,
        info: &TwoLoopGraphInfo,
        p: &PhaseSpacePoint,
        states: &[[[C64; 4]; 2]; 4],
        k: &[f64],
        l: &[f64],
        colours: [usize; 4],
    ) -> Result<[C64; 16], String> {
        let edges = self.edge_momenta(info, k, l);
        let mut output = self.net.evaluate(
            self.root,
            &Inputs {
                momenta: p.momenta(),
                edges: &edges,
                states,
                colours,
                top_mass: p.top_mass(),
            },
        )?;
        for z in &mut output {
            *z *= self.factor;
        }
        Ok(output)
    }

    fn evaluate(
        &self,
        info: &TwoLoopGraphInfo,
        channel: Channel,
        p: &PhaseSpacePoint,
        states: &[[[C64; 4]; 2]; 4],
        k: &[f64],
        l: &[f64],
        direct: bool,
    ) -> Result<ColourHelicities, String> {
        let edges = self.edge_momenta(info, k, l);
        let input = Inputs {
            momenta: p.momenta(),
            edges: &edges,
            states,
            colours: [0; 4],
            top_mass: p.top_mass(),
        };
        let mut rows = if direct {
            self.fixed
                .iter()
                .map(|(colours, _)| {
                    self.net.evaluate(
                        self.root,
                        &Inputs {
                            colours: *colours,
                            ..input
                        },
                    )
                })
                .collect::<Result<Vec<_>, _>>()?
        } else {
            self.net.sample(&self.plan, &input, &self.fixed)?
        };
        for z in rows.iter_mut().flatten() {
            *z *= self.factor;
        }
        Ok(decompose(channel, &rows))
    }
}

pub(super) fn sites([r, r1, r2]: [usize; 3], first_axis: usize) -> Vec<Index> {
    const GRADE: [[usize; 2]; 11] = [
        [1, 0],
        [1, 0],
        [1, 0],
        [1, 0],
        [0, 1],
        [0, 1],
        [0, 1],
        [0, 1],
        [2, 0],
        [1, 1],
        [0, 2],
    ];
    fn append(
        i: usize,
        left: usize,
        first: usize,
        second: usize,
        current: &mut Index,
        out: &mut Vec<Index>,
    ) {
        if i == 11 {
            out.push(*current);
            return;
        }
        let [a, b] = GRADE[i];
        for n in 0..=left / (a + b) {
            if a * n > first || b * n > second {
                break;
            }
            current[i] = n as u8;
            append(
                i + 1,
                left - (a + b) * n,
                first - a * n,
                second - b * n,
                current,
                out,
            );
        }
    }
    let mut out = Vec::new();
    append(first_axis, r, r1, r2, &mut [0; 11], &mut out);
    out
}

pub(super) fn node(i: usize, n: u8) -> f64 {
    let signed = if n % 2 == 0 {
        -f64::from(n / 2)
    } else {
        f64::from(n.div_ceil(2))
    };
    match i {
        8 | 10 => 2. + f64::from(n),
        9 => signed / 2.,
        _ => signed,
    }
}

fn realize(x: [f64; 11], d: usize, rotate: bool) -> Result<(Vec<f64>, Vec<f64>), String> {
    if d < 6 || x[8] <= 0. {
        return Err(
            "a real transverse Gram matrix needs two extra directions and positive mu11".into(),
        );
    }
    let a = x[8].sqrt();
    let b = x[9] / a;
    let c = (x[10] - b * b).sqrt();
    if !c.is_finite() {
        return Err("two-loop transverse Gram matrix is not positive semidefinite".into());
    }
    let mut k = vec![0.; d];
    let mut l = k.clone();
    k[..4].copy_from_slice(&x[..4]);
    l[..4].copy_from_slice(&x[4..8]);
    k[4] = a;
    l[4] = b;
    l[5] = c;
    if rotate {
        for v in [&mut k, &mut l] {
            let (u, w) = (v[4], v[5]);
            v[4] = 0.6 * u - 0.8 * w;
            v[5] = 0.8 * u + 0.6 * w;
            if d > 6 {
                v[6] = 0.8 * v[5];
                v[5] *= 0.6;
            }
        }
    }
    Ok((k, l))
}

/// Largest ordered component at each independent loop pair. The helicity
/// index uses the same lexicographic order as the one-loop coefficients.
#[derive(Clone, Debug, Serialize)]
pub struct TwoLoopWitness {
    pub coordinates: [f64; 11],
    pub helicity_index: usize,
    pub colour_index: usize,
    pub predicted: C64,
    pub directly_contracted: C64,
    pub rotated_directly_contracted: C64,
}

#[derive(Clone, Debug, Serialize)]
pub struct TwoLoopCheck {
    pub ranks_total_l1_l2: [usize; 3],
    pub training_sites_per_dimension: usize,
    pub held_out_vectors: usize,
    pub witnesses: Vec<TwoLoopWitness>,
    pub measured_complex_components: usize,
    pub max_scaled_error: f64,
    pub max_rotation_error: f64,
    pub independent_colour_components: usize,
    pub coherent_spin_components: usize,
    pub max_coherent_spin_error: f64,
    pub max_independent_colour_error: f64,
    pub max_absolute_error: f64,
    pub largest_weight_by_mu_support: [f64; 8],
    pub largest_weight_by_epsilon_power: [f64; 3],
    pub cubic_spin_degree: Option<CubicSpinDegree>,
    pub largest_unconstrained_weight_above_spin_degree: f64,
    pub compile_seconds: f64,
    pub interpolation_seconds: f64,
    pub heldout_seconds: f64,
}

/// Independent Cartesian components of the two native loops followed by
/// μ11, μ12, μ22. Every coefficient contains the ordered colour and physical
/// helicity components at epsilon powers 0, 1 and 2.
pub struct TwoLoopNumerator {
    pub graph: TwoLoopGraphInfo,
    pub coefficients: BTreeMap<Index, [ColourHelicities; 3]>,
    pub fixed_cartesian: Option<[f64; 8]>,
    pub check: TwoLoopCheck,
}

fn complex_line(degree: usize) -> Vec<(f64, C64)> {
    let nodes = (0..=degree)
        .map(|i| {
            if degree == 0 {
                0.
            } else {
                4. * i as f64 / degree as f64 - 2.
            }
        })
        .collect::<Vec<_>>();
    let imaginary = C64::new(0., 1.);
    let continue_to_i = nodes
        .iter()
        .enumerate()
        .map(|(i, &v)| {
            nodes
                .iter()
                .enumerate()
                .filter(|(j, _)| *j != i)
                .fold(C64::new(1., 0.), |factor, (_, &w)| {
                    factor * (imaginary - w) / (v - w)
                })
        })
        .collect::<Vec<_>>();
    nodes.into_iter().zip(continue_to_i).collect()
}

impl TwoLoopNumerator {
    /// Direct four-dimensional helicity/colour evaluation at complex on-shell
    /// loop momenta. Interpolate the native tensor on the real line Re(k)+t Im(k)
    /// for both loops, then evaluate the degree-bounded result at t=i.
    pub fn direct_at_complex_four_momenta(
        diagram: &FeynmanDiagram,
        channel: Channel,
        point: &PhaseSpacePoint,
        momenta: &[([C64; 4], [C64; 4])],
    ) -> Result<Vec<ColourHelicities>, String> {
        let graph = TwoLoopGraphInfo::from_diagram(diagram)?;
        let point = top_units(point)?;
        let states = spin_states(channel, &point)?;
        let bound = BoundGraph::new(diagram, &graph, channel, 4, &point, &states)?;
        let line = complex_line(bound.ranks[0]);
        momenta
            .iter()
            .map(|(a, b)| {
                if a.iter()
                    .chain(b)
                    .any(|z| !z.re.is_finite() || !z.im.is_finite())
                {
                    return Err("nonfinite complex four-dimensional loop momentum".into());
                }
                let mut result = ZERO;
                for &(t, weight) in &line {
                    let k = a.map(|z| z.re + t * z.im);
                    let l = b.map(|z| z.re + t * z.im);
                    let value = bound.evaluate(&graph, channel, &point, &states, &k, &l, true)?;
                    for (out, v) in result.iter_mut().flatten().zip(value.into_iter().flatten()) {
                        *out += v * weight;
                    }
                }
                Ok(result)
            })
            .collect()
    }

    /// Direct Clifford and colour evaluation at real Cartesian coordinates and
    /// any real transverse Gram matrix. An indefinite Gram matrix on a cut
    /// needs complex transverse vectors. Continue the *direct* tensor along
    /// a single polynomial line, from real arguments to t=i, using the graph's
    /// native momentum degree. No fitted two-loop numerator coefficients enter.
    pub fn direct_at_transverse_grams(
        diagram: &FeynmanDiagram,
        channel: Channel,
        point: &PhaseSpacePoint,
        spin_dimension: usize,
        coordinates: &[[f64; 11]],
    ) -> Result<Vec<ColourHelicities>, String> {
        if !(6..=9).contains(&spin_dimension) {
            return Err(
                "a direct two-loop Gram check needs spin dimension six through nine".into(),
            );
        }
        let graph = TwoLoopGraphInfo::from_diagram(diagram)?;
        let point = top_units(point)?;
        let states = spin_states(channel, &point)?;
        let bound = BoundGraph::new(diagram, &graph, channel, spin_dimension, &point, &states)?;
        let degree = bound.ranks[0];
        let line = complex_line(degree);
        coordinates
            .iter()
            .map(|x| {
                if x.iter().any(|v| !v.is_finite()) {
                    return Err("nonfinite coordinates in direct two-loop Gram check".into());
                }
                let (a, b, c) = (x[8], x[9], x[10]);
                let theta = (2. * b).atan2(a - c) * 0.5;
                let (sine, cosine) = theta.sin_cos();
                let spread = (a - c).hypot(2. * b);
                let eigen = [(a + c + spread) * 0.5, (a + c - spread) * 0.5];
                let vectors = [[cosine, sine], [-sine, cosine]];
                let mut out = ZERO;
                for &(t, weight) in &line {
                    let mut k = vec![0.; spin_dimension];
                    let mut l = vec![0.; spin_dimension];
                    k[..4].copy_from_slice(&x[..4]);
                    l[..4].copy_from_slice(&x[4..8]);
                    for i in 0..2 {
                        let scale = eigen[i].abs().sqrt() * if eigen[i] < 0. { t } else { 1. };
                        k[4 + i] = scale * vectors[i][0];
                        l[4 + i] = scale * vectors[i][1];
                    }
                    let at = bound.evaluate(&graph, channel, &point, &states, &k, &l, true)?;
                    for (sum, val) in out.iter_mut().flatten().zip(at.into_iter().flatten()) {
                        *sum += val * weight;
                    }
                }
                Ok(out)
            })
            .collect()
    }

    pub fn from_diagram(
        g: &FeynmanDiagram,
        channel: Channel,
        point: &PhaseSpacePoint,
        maximum_sites: usize,
    ) -> Result<Self, String> {
        Self::reconstruct(g, channel, point, maximum_sites, None, None)
    }

    /// Replace the two incoming gluon wavefunction bases before reconstructing
    /// the whole tensor. The top and antitop remain physical. This also permits
    /// independent off-shell longitudinal tests of a gluon self energy.
    pub fn from_gluon_polarizations(
        g: &FeynmanDiagram,
        point: &PhaseSpacePoint,
        beams: [[[C64; 4]; 2]; 2],
        maximum_sites: usize,
    ) -> Result<Self, String> {
        Self::reconstruct(g, Channel::Gg, point, maximum_sites, None, Some(beams))
    }

    /// Reconstruct the complete transverse polynomial at one fixed pair of
    /// four-dimensional loop momenta. This diagnostic has a much smaller
    /// grid for high-rank, genuine five-point two-loop graphs.
    pub fn at_cartesian(
        g: &FeynmanDiagram,
        channel: Channel,
        point: &PhaseSpacePoint,
        cartesian: [f64; 8],
        maximum_sites: usize,
    ) -> Result<Self, String> {
        if !cartesian.iter().all(|x| x.is_finite()) {
            return Err("nonfinite Cartesian loop point".into());
        }
        Self::reconstruct(g, channel, point, maximum_sites, Some(cartesian), None)
    }

    fn reconstruct(
        g: &FeynmanDiagram,
        channel: Channel,
        point: &PhaseSpacePoint,
        maximum_sites: usize,
        fixed_cartesian: Option<[f64; 8]>,
        beams: Option<[[[C64; 4]; 2]; 2]>,
    ) -> Result<Self, String> {
        let graph = TwoLoopGraphInfo::from_diagram(g)?;
        let p = top_units(point)?;
        let mut states = spin_states(channel, &p)?;
        if let Some(beams) = beams {
            if beams
                .iter()
                .flatten()
                .flatten()
                .any(|z| !z.re.is_finite() || !z.im.is_finite())
            {
                return Err("nonfinite external gluon wavefunction".into());
            }
            states[..2].copy_from_slice(&beams);
        }
        let timer = Instant::now();
        let first = BoundGraph::new(g, &graph, channel, 6, &p, &states)?;
        let ranks = first.ranks;
        let sites = sites(ranks, if fixed_cartesian.is_some() { 8 } else { 0 });
        if sites.len() > maximum_sites {
            return Err(format!(
                "two-loop numerator requires {} sites per spin dimension, budget {maximum_sites}",
                sites.len()
            ));
        }
        let second = BoundGraph::new(g, &graph, channel, 7, &p, &states)?;
        let third = BoundGraph::new(g, &graph, channel, 8, &p, &states)?;
        let verify = BoundGraph::new(g, &graph, channel, 9, &p, &states)?;
        let compile_seconds = timer.elapsed().as_secs_f64();
        let timer = Instant::now();
        let fit = |b: &BoundGraph| -> Result<BTreeMap<Index, ColourHelicities>, String> {
            let mut values = BTreeMap::new();
            for &key in &sites {
                let mut x = std::array::from_fn(|i| node(i, key[i]));
                if let Some(q) = fixed_cartesian {
                    x[..8].copy_from_slice(&q);
                }
                let (k, l) = realize(x, b.net.clifford.dim, false)?;
                values.insert(
                    key,
                    b.evaluate(&graph, channel, &p, &states, &k, &l, false)?,
                );
            }
            interpolate_lower_set(&mut values, &sites, node);
            Ok(values)
        };
        let a = fit(&first)?;
        let b = fit(&second)?;
        let c = fit(&third)?;
        let mut coefficients = BTreeMap::new();
        let mut by_mu = [0_f64; 8];
        let mut by_eps = [0_f64; 3];
        let model_fingerprint = g.model().structure_fingerprint().to_string();
        let spin_degree = graph.cubic_spin_degree(&model_fingerprint);
        let mut above_degree = 0_f64;
        for key in &sites {
            let mut w = [ZERO; 3];
            let mask = usize::from(key[8] > 0)
                + 2 * usize::from(key[9] > 0)
                + 4 * usize::from(key[10] > 0);
            for h in 0..16 {
                for col in 0..3 {
                    let x = a[key][h][col];
                    let delta = b[key][h][col] - x;
                    let d2 = c[key][h][col] - b[key][h][col] - delta;
                    let raw = [x - delta * 2. + d2 * 3., -delta * 2. + d2 * 5., d2 * 2.];
                    let values = if let Some(bound) = &spin_degree {
                        for z in raw.iter().skip(1 + bound.maximum_degree) {
                            above_degree = above_degree.max(z.re.hypot(z.im));
                        }
                        bound.constrained_epsilon(raw)
                    } else {
                        raw
                    };
                    for (row, value) in w.iter_mut().zip(values) {
                        row[h][col] = value;
                    }
                    for (i, v) in w.iter().enumerate() {
                        let z = v[h][col];
                        let mag = z.re.hypot(z.im);
                        by_mu[mask] = by_mu[mask].max(mag);
                        by_eps[i] = by_eps[i].max(mag);
                    }
                }
            }
            coefficients.insert(*key, w);
        }
        let interpolation_seconds = timer.elapsed().as_secs_f64();
        if above_degree > 1e-9 * by_eps.into_iter().fold(1., f64::max) {
            return Err(
                "sampled two-loop spin-dimension dependence exceeds its cubic metric certificate"
                    .into(),
            );
        }
        let mut out = Self {
            graph,
            coefficients,
            fixed_cartesian,
            check: TwoLoopCheck {
                ranks_total_l1_l2: ranks,
                training_sites_per_dimension: sites.len(),
                held_out_vectors: 0,
                witnesses: Vec::new(),
                measured_complex_components: 0,
                max_scaled_error: 0.,
                max_rotation_error: 0.,
                independent_colour_components: 0,
                coherent_spin_components: 0,
                max_coherent_spin_error: 0.,
                max_independent_colour_error: 0.,
                max_absolute_error: 0.,
                largest_weight_by_mu_support: by_mu,
                largest_weight_by_epsilon_power: by_eps,
                cubic_spin_degree: spin_degree,
                largest_unconstrained_weight_above_spin_degree: above_degree,
                compile_seconds,
                interpolation_seconds,
                heldout_seconds: 0.,
            },
        };
        let timer = Instant::now();
        let cols = if channel == Channel::Gg { 3 } else { 2 };
        // Complex superpositions of both physical states make an independent
        // wavefunction check, including relative phases between helicities.
        // The coefficients act on the already barred/conjugated input waves.
        let spin_mix = [
            [C64::new(0.6, 0.), C64::new(0., 0.8)],
            [C64::new(0.8, 0.), C64::new(0., -0.6)],
            [C64::new(0.6, 0.), C64::new(0.8, 0.)],
            [C64::new(0.8, 0.), C64::new(-0.6, 0.)],
        ];
        let superposed = std::array::from_fn(|i| {
            let wave = std::array::from_fn(|j| {
                states[i][0][j] * spin_mix[i][0] + states[i][1][j] * spin_mix[i][1]
            });
            [wave; 2]
        });
        let helicity_factors: [C64; 16] = std::array::from_fn(|h| {
            (0..4).fold(C64::new(1., 0.), |v, i| v * spin_mix[i][(h >> (3 - i)) & 1])
        });

        for mut x in [
            [
                0.37, -0.12, 0.73, -0.51, -0.43, 0.21, -0.36, 0.87, 0.39, -0.23, 0.76,
            ],
            [
                -0.82, 0.69, 0.31, 0.17, 0.28, -1.13, 0.41, -0.25, 1.27, 0.47, 0.61,
            ],
        ] {
            if let Some(q) = fixed_cartesian {
                x[..8].copy_from_slice(&q);
            }
            let (k, l) = realize(x, 9, false)?;
            let direct = verify.evaluate(&out.graph, channel, &p, &states, &k, &l, true)?;
            let (k, l) = realize(x, 9, true)?;
            let rotated = verify.evaluate(&out.graph, channel, &p, &states, &k, &l, true)?;
            let pred = out.evaluate(x, 9)?;
            let scale = direct
                .iter()
                .flatten()
                .map(|z| z.re.hypot(z.im))
                .fold(f64::MIN_POSITIVE, f64::max);
            for h in 0..16 {
                for col in 0..cols {
                    let diff = pred[h][col] - direct[h][col];
                    let rot = rotated[h][col] - direct[h][col];
                    out.check.max_scaled_error = out
                        .check
                        .max_scaled_error
                        .max(diff.re.hypot(diff.im) / scale);
                    out.check.max_rotation_error = out
                        .check
                        .max_rotation_error
                        .max(rot.re.hypot(rot.im) / scale);
                    out.check.max_absolute_error =
                        out.check.max_absolute_error.max(diff.re.hypot(diff.im));
                    out.check.measured_complex_components += 1;
                }
            }
            let (h, c) = (0..16)
                .flat_map(|h| (0..cols).map(move |c| (h, c)))
                .max_by(|&(h, c), &(k, j)| {
                    direct[h][c]
                        .norm_squared()
                        .total_cmp(&direct[k][j].norm_squared())
                })
                .unwrap();
            out.check.witnesses.push(TwoLoopWitness {
                coordinates: x,
                helicity_index: h,
                colour_index: c,
                predicted: pred[h][c],
                directly_contracted: direct[h][c],
                rotated_directly_contracted: rotated[h][c],
            });
            let held_out_colours = match channel {
                Channel::Gg => [[0, 0, 0, 0], [0, 1, 0, 0], [7, 7, 2, 2]],
                Channel::Qqbar => [[0, 0, 0, 0], [1, 2, 1, 2], [2, 2, 0, 0]],
            };
            for colours in held_out_colours {
                let basis = match channel {
                    Channel::Gg => gg_colour_components(colours)?,
                    Channel::Qqbar => {
                        let [a, b] = qqbar_colour_components(colours)?;
                        [a, b, C64::default()]
                    }
                };
                let raw = verify.at_colour(&out.graph, &p, &states, &k, &l, colours)?;
                let mut spin_prediction = C64::default();
                for h in 0..16 {
                    let predicted =
                        (0..cols).fold(C64::default(), |acc, i| acc + pred[h][i] * basis[i]);
                    spin_prediction += predicted * helicity_factors[h];
                    let dz = predicted - raw[h];
                    out.check.max_independent_colour_error = out
                        .check
                        .max_independent_colour_error
                        .max(dz.re.hypot(dz.im) / scale);
                    out.check.independent_colour_components += 1;
                }
                let mixed = verify.at_colour(&out.graph, &p, &superposed, &k, &l, colours)?;
                let dz = spin_prediction - mixed[0];
                out.check.max_coherent_spin_error = out
                    .check
                    .max_coherent_spin_error
                    .max(dz.re.hypot(dz.im) / scale);
                out.check.coherent_spin_components += 1;
            }
            out.check.held_out_vectors += 1;
        }
        out.check.heldout_seconds = timer.elapsed().as_secs_f64();
        Ok(out)
    }

    /// Evaluate the reconstructed monomial expansion for arbitrary Cartesian
    /// components and transverse products. The physical integer test dimension
    /// `spin_dimension` specifies ε=(4−D_s)/2 in this HV continuation.
    pub fn evaluate(
        &self,
        x: [f64; 11],
        spin_dimension: usize,
    ) -> Result<ColourHelicities, String> {
        if !x.iter().all(|v| v.is_finite()) || spin_dimension < 4 {
            return Err("invalid two-loop numerator coordinates".into());
        }
        if self.fixed_cartesian.is_some_and(|q| x[..8] != q) {
            return Err(
                "the requested Cartesian loops differ from the reconstructed transverse slice"
                    .into(),
            );
        }
        let eps = (4. - spin_dimension as f64) / 2.;
        let mut result = ZERO;
        for (key, row) in &self.coefficients {
            let monomial = key
                .iter()
                .zip(x)
                .map(|(&n, v)| v.powi(i32::from(n)))
                .product::<f64>();
            for h in 0..16 {
                for c in 0..3 {
                    result[h][c] +=
                        (row[0][h][c] + (row[1][h][c] + row[2][h][c] * eps) * eps) * monomial;
                }
            }
        }
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn lower_set_recovers_transverse_gram_determinant_and_mixed_cartesian_terms() {
        let points = sites([4, 2, 2], 0);
        let mut values = BTreeMap::new();
        for &key in &points {
            let x: [f64; 11] = std::array::from_fn(|i| node(i, key[i]));
            let (k, l) = realize(x, 8, true).unwrap();
            let mu11 = k[4..].iter().map(|v| v * v).sum::<f64>();
            let mu12 = k[4..].iter().zip(&l[4..]).map(|(a, b)| a * b).sum::<f64>();
            let mu22 = l[4..].iter().map(|v| v * v).sum::<f64>();
            let mut row = ZERO;
            row[7][1] = C64::new(mu11 * mu22 - mu12.powi(2), k[0] * l[1] * mu12);
            values.insert(key, row);
        }
        interpolate_lower_set(&mut values, &points, node);
        for (key, v) in values {
            let mut expected = C64::default();
            let mask = |ix: &[usize]| {
                let mut k = [0u8; 11];
                for &i in ix {
                    k[i] += 1;
                }
                k
            };
            if key == mask(&[8, 10]) {
                expected.re = 1.;
            }
            if key == mask(&[9, 9]) {
                expected.re = -1.;
            }
            if key == mask(&[0, 5, 9]) {
                expected.im = 1.;
            }
            let error = v[7][1] - expected;
            assert!(error.re.hypot(error.im) < 1e-11, "{key:?}: {error:?}");
        }
    }
}
