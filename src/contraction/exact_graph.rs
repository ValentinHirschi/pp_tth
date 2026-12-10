//! Exact Born-projected two-loop numerator of one native graph.
//!
//! N_G(k,l) = Σ_spins,colours conj(B) · A_G(k,l), in the HV scheme of the
//! fitted path (`TwoLoopNumerator`): four-dimensional external states, loop
//! momenta and Clifford algebra in integer spin dimension D_s, ε = (4−D_s)/2.
//! The value includes the UFO phases, the native symmetry factor, the
//! closed-fermion sign, the tree-propagator denominators and 1/copies per
//! closed trace; loop denominators are not included.
//!
//! The polynomial is reconstructed exactly on the same lower-set grid as the
//! binary64 fit (eight Cartesian components of the two native loops and the
//! three transverse products μij), at D_s = 6, 7, 8. Every arithmetic
//! operation is exact in the ring, so with a finite field the result is the
//! residue of the exact rational coefficients.
use super::{
    algebra::Clifford,
    network::{
        Network, SamplingPlan,
        exact::{ExactCache, ExactConstants, ExactInputs},
    },
    two_loop::{TwoLoopGraphInfo, node, sites, two_loop_network_full},
};
use crate::{
    exact::{
        born::{BornKinematics, Tensor4, densities},
        field::Ring,
        point::{ExactPoint, minkowski},
    },
    families::Channel,
};
use feynkit_graph::FeynmanDiagram;
use rug::Rational;
use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;

/// Spin dimensions with compiled networks. The first three build the
/// polynomial, the fourth is held out for checks.
pub const SPIN_DIMENSIONS: [usize; 4] = [6, 7, 8, 9];

struct SpinNetwork {
    net: Network,
    root: usize,
    degrees: Vec<u8>,
    plan: SamplingPlan,
    copies: usize,
}

pub struct ExactGraph {
    pub info: TwoLoopGraphInfo,
    pub channel: Channel,
    nets: Vec<SpinNetwork>,
    /// Total, first-loop and second-loop ranks in the native loops.
    pub ranks: [usize; 3],
    pub compile_seconds: f64,
}

impl ExactGraph {
    pub fn new(g: &FeynmanDiagram, channel: Channel) -> Result<Self, String> {
        let timer = Instant::now();
        let info = TwoLoopGraphInfo::from_diagram(g)?;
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
        let mut nets = Vec::new();
        let mut ranks = [0; 3];
        for (n, &d) in SPIN_DIMENSIONS.iter().enumerate() {
            let (net, root) = two_loop_network_full(g, &info, channel, d, true)?;
            let degrees = net.degrees(&edges_for(None))?;
            if n == 0 {
                ranks = [
                    usize::from(degrees[root]),
                    usize::from(net.degrees(&edges_for(Some(0)))?[root]),
                    usize::from(net.degrees(&edges_for(Some(1)))?[root]),
                ];
            }
            let plan = net.sampling_plan(root, &degrees);
            let copies = Clifford::new(d)?.copies;
            nets.push(SpinNetwork {
                net,
                root,
                degrees,
                plan,
                copies,
            });
        }
        Ok(Self {
            info,
            channel,
            nets,
            ranks,
            compile_seconds: timer.elapsed().as_secs_f64(),
        })
    }

    /// The lower set of monomials of the binary64 fit.
    pub fn sites(&self) -> Vec<[u8; 11]> {
        sites(self.ranks, 0)
    }

    /// Polynomial degree of the scalar root in the momenta of the given edges.
    pub fn root_degree(&self, edges: &BTreeSet<usize>) -> Result<usize, String> {
        let sn = &self.nets[0];
        Ok(usize::from(sn.net.degrees(edges)?[sn.root]))
    }
}

/// Values at D_s = 6, 7, 8 to coefficients of ε^0, ε^1, ε^2 (D_s = 4 − 2ε).
pub fn epsilon_coefficients<R: Ring>(r: &R, [a, b, c]: [&R::E; 3]) -> [R::E; 3] {
    let delta = r.sub(b, a);
    let d2 = r.sub(&r.sub(c, b), &delta);
    [
        r.add(&r.sub(a, &r.scale_i64(&delta, 2)), &r.scale_i64(&d2, 3)),
        r.add(&r.scale_i64(&delta, -2), &r.scale_i64(&d2, 5)),
        r.scale_i64(&d2, 2),
    ]
}

/// Ring images of the point data shared by every graph of one channel.
pub struct ExactPointData<R: Ring> {
    pub momenta: [[R::E; 4]; 5],
    pub mh2: R::E,
    pub densities: Vec<([usize; 4], Tensor4<R::E>)>,
    constants: Vec<ExactConstants<R::E>>,
}

impl<R: Ring> ExactPointData<R> {
    pub fn new(r: &R, point: &ExactPoint, channel: Channel) -> Result<Self, String> {
        let momenta = point.momenta(r)?;
        let mh2 = r.rational(&point.higgs_mass_squared)?;
        let kin = BornKinematics {
            p: momenta.clone(),
            mh2: mh2.clone(),
        };
        let densities = densities(r, channel, &kin)?;
        let constants = SPIN_DIMENSIONS
            .iter()
            .map(|&d| ExactConstants::new(r, &Clifford::new(d)?))
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Self {
            momenta,
            mh2,
            densities,
            constants,
        })
    }

    /// Replace one pivot density (negative controls only).
    pub fn scale_pivot(&mut self, r: &R, pivot: usize, factor: &Rational) -> Result<(), String> {
        let f = r.rational(factor)?;
        for x in &mut self.densities[pivot].1.data {
            *x = r.mul(x, &f);
        }
        Ok(())
    }
}

struct BoundDim<E> {
    caches: Vec<ExactCache<E>>,
    shifts: Vec<Vec<E>>,
    factor: E,
}

pub struct ExactBinding<'a, R: Ring> {
    pub graph: &'a ExactGraph,
    r: &'a R,
    data: &'a ExactPointData<R>,
    dims: Vec<BoundDim<R::E>>,
}

impl<'a, R: Ring> ExactBinding<'a, R> {
    pub fn new(graph: &'a ExactGraph, r: &'a R, data: &'a ExactPointData<R>) -> Result<Self, String> {
        let info = &graph.info;
        let mut dims = Vec::new();
        for (n, sn) in graph.nets.iter().enumerate() {
            let d = SPIN_DIMENSIONS[n];
            let mut factor = r.one();
            let inv_copies = r.inv(&r.int(sn.copies as i64))?;
            for _ in 0..info.closed_quark_flavours.len() {
                factor = r.mul(&factor, &inv_copies);
            }
            let size = info.edges.iter().map(|e| e.edge + 1).max().unwrap_or(0);
            let mut shifts = vec![Vec::new(); size];
            for e in &info.edges {
                let mut q = vec![r.zero(); d];
                for (mu, out) in q.iter_mut().enumerate().take(4) {
                    for (j, &c) in e.shift.iter().enumerate() {
                        if c != 0 {
                            *out = r.add(out, &r.scale_i64(&data.momenta[j][mu], i64::from(c)));
                        }
                    }
                }
                if !e.external && e.loops == [0; 2] {
                    let m2 = if e.massless {
                        r.zero()
                    } else {
                        match e.pdg.abs() {
                            6 => r.one(),
                            25 => data.mh2.clone(),
                            _ => return Err("unrecognized two-loop tree mass".into()),
                        }
                    };
                    let den = r.sub(&minkowski(r, &q[..4], &q[..4]), &m2);
                    factor = r.mul(&factor, &r.inv(&den).map_err(|_| "singular tree propagator")?);
                }
                shifts[e.edge] = q;
            }
            let zero_edges = shifts.clone();
            let mut caches = Vec::new();
            for (colours, density) in &data.densities {
                let input = ExactInputs {
                    momenta: &data.momenta,
                    edges: &zero_edges,
                    colours: *colours,
                    density,
                    constants: &data.constants[n],
                };
                caches.push(sn.net.exact_prepare(r, sn.root, &input, &sn.degrees)?);
            }
            dims.push(BoundDim {
                caches,
                shifts,
                factor,
            });
        }
        Ok(Self {
            graph,
            r,
            data,
            dims,
        })
    }

    pub fn ring(&self) -> &R {
        self.r
    }

    /// Native edge momenta (each of the network's spin dimension).
    fn edges(&self, dim: usize, k: &[R::E], l: &[R::E]) -> Vec<Vec<R::E>> {
        let r = self.r;
        let mut edges = self.dims[dim].shifts.clone();
        for e in &self.graph.info.edges {
            for (mu, v) in edges[e.edge].iter_mut().enumerate() {
                if e.loops[0] != 0 {
                    *v = r.add(v, &r.scale_i64(&k[mu], i64::from(e.loops[0])));
                }
                if e.loops[1] != 0 {
                    *v = r.add(v, &r.scale_i64(&l[mu], i64::from(e.loops[1])));
                }
            }
        }
        edges
    }

    /// Born-projected value per colour pivot at explicit native loop momenta
    /// of length SPIN_DIMENSIONS[dim], including the graph factor.
    pub fn pivot_values(&self, dim: usize, k: &[R::E], l: &[R::E]) -> Result<Vec<R::E>, String> {
        let d = SPIN_DIMENSIONS[dim];
        if k.len() != d || l.len() != d {
            return Err("loop momenta have the wrong dimension".into());
        }
        let r = self.r;
        let sn = &self.graph.nets[dim];
        let bd = &self.dims[dim];
        let edges = self.edges(dim, k, l);
        let pivots: Vec<_> = self
            .data
            .densities
            .iter()
            .zip(&bd.caches)
            .map(|((colours, density), cache)| {
                (
                    ExactInputs {
                        momenta: &self.data.momenta,
                        edges: &edges,
                        colours: *colours,
                        density,
                        constants: &self.data.constants[dim],
                    },
                    cache,
                )
            })
            .collect();
        Ok(sn
            .net
            .exact_sample(r, &sn.plan, &pivots)?
            .into_iter()
            .map(|v| r.mul(&v, &bd.factor))
            .collect())
    }

    pub fn value(&self, dim: usize, k: &[R::E], l: &[R::E]) -> Result<R::E, String> {
        let r = self.r;
        Ok(self
            .pivot_values(dim, k, l)?
            .iter()
            .fold(r.zero(), |a, b| r.add(&a, b)))
    }

    /// Loop momenta realizing Cartesian components and transverse products.
    pub fn realize(&self, dim: usize, x: &[R::E; 11]) -> Result<(Vec<R::E>, Vec<R::E>), String> {
        let r = self.r;
        let d = SPIN_DIMENSIONS[dim];
        let mut k = vec![r.zero(); d];
        let mut l = vec![r.zero(); d];
        k[..4].clone_from_slice(&x[..4]);
        l[..4].clone_from_slice(&x[4..8]);
        let a = r.sqrt_real(&x[8])?;
        let b = r.div(&x[9], &a)?;
        let c = r.sqrt_real(&r.sub(&x[10], &r.mul(&b, &b)))?;
        k[4] = a;
        l[4] = b;
        l[5] = c;
        Ok((k, l))
    }

    /// Exact coefficients of the monomials on the lower set, as ε^0, ε^1, ε^2.
    pub fn cartesian(&self, sites: &[[u8; 11]]) -> Result<BTreeMap<[u8; 11], [R::E; 3]>, String> {
        let r = self.r;
        let nodes = NodeTable::new(r, sites)?;
        let mut fits = Vec::new();
        for dim in 0..3 {
            let mut values = BTreeMap::new();
            for key in sites {
                let x: [R::E; 11] = std::array::from_fn(|i| nodes.value(i, key[i]).clone());
                let (k, l) = self.realize(dim, &x)?;
                values.insert(*key, self.value(dim, &k, &l)?);
            }
            interpolate_lower_set(r, &mut values, sites, &nodes);
            fits.push(values);
        }
        let mut out = BTreeMap::new();
        for key in sites {
            let e = epsilon_coefficients(r, [&fits[0][key], &fits[1][key], &fits[2][key]]);
            if !e.iter().all(|x| r.is_zero(x)) {
                out.insert(*key, e);
            }
        }
        Ok(out)
    }
}

/// Exact interpolation nodes and inverse differences of `two_loop::node`.
pub struct NodeTable<E> {
    nodes: Vec<Vec<E>>,
    inv_diff: Vec<Vec<Vec<E>>>,
}

fn node_rational(i: usize, n: u8) -> Rational {
    let x = node(i, n);
    // Nodes are integers or halves.
    Rational::from(((2. * x) as i64, 2))
}

impl<E: Clone> NodeTable<E> {
    /// The nodes of the binary64 fit.
    pub fn new<R: Ring<E = E>>(r: &R, sites: &[[u8; 11]]) -> Result<Self, String> {
        Self::with_nodes(r, sites, node_rational)
    }

    /// Nodes v(axis, n), distinct in n on each axis.
    pub fn with_nodes<R: Ring<E = E>>(
        r: &R,
        sites: &[[u8; 11]],
        node: impl Fn(usize, u8) -> Rational,
    ) -> Result<Self, String> {
        let mut max = [0u8; 11];
        for s in sites {
            for i in 0..11 {
                max[i] = max[i].max(s[i]);
            }
        }
        let mut nodes = Vec::new();
        let mut inv_diff = Vec::new();
        for (i, &m) in max.iter().enumerate() {
            let v: Vec<E> = (0..=m)
                .map(|n| r.rational(&node(i, n)))
                .collect::<Result<_, _>>()?;
            let mut diffs = Vec::new();
            for k in 0..=m as usize {
                let mut row = Vec::new();
                for j in 0..=k {
                    row.push(if j == 0 {
                        r.zero()
                    } else {
                        r.inv(&r.sub(&v[k], &v[k - j]))?
                    });
                }
                diffs.push(row);
            }
            nodes.push(v);
            inv_diff.push(diffs);
        }
        Ok(Self { nodes, inv_diff })
    }
    pub fn value(&self, axis: usize, n: u8) -> &E {
        &self.nodes[axis][usize::from(n)]
    }
}

/// Newton divided differences on a lower set, then conversion to monomials.
pub fn interpolate_lower_set<R: Ring>(
    r: &R,
    values: &mut BTreeMap<[u8; 11], R::E>,
    sites: &[[u8; 11]],
    nodes: &NodeTable<R::E>,
) {
    for to_power in [false, true] {
        for axis in 0..11 {
            let mut lines: BTreeMap<[u8; 11], Vec<[u8; 11]>> = BTreeMap::new();
            for &p in sites {
                let mut base = p;
                base[axis] = 0;
                lines.entry(base).or_default().push(p);
            }
            for keys in lines.values_mut() {
                keys.sort_by_key(|k| k[axis]);
                let mut v: Vec<R::E> = keys.iter().map(|k| values[k].clone()).collect();
                let n = v.len();
                if !to_power {
                    for j in 1..n {
                        for k in (j..n).rev() {
                            let d = r.sub(&v[k], &v[k - 1]);
                            v[k] = r.mul(&d, &nodes.inv_diff[axis][k][j]);
                        }
                    }
                } else {
                    for j in (0..n.saturating_sub(1)).rev() {
                        for k in j..n - 1 {
                            let t = r.mul(&v[k + 1], nodes.value(axis, j as u8));
                            v[k] = r.sub(&v[k], &t);
                        }
                    }
                }
                for (key, x) in keys.iter().zip(v) {
                    values.insert(*key, x);
                }
            }
        }
    }
}

/// Evaluate a Cartesian polynomial at coordinates and ε.
pub fn evaluate_cartesian<R: Ring>(
    r: &R,
    poly: &BTreeMap<[u8; 11], [R::E; 3]>,
    x: &[R::E; 11],
    eps: &R::E,
) -> R::E {
    let mut out = r.zero();
    for (key, c) in poly {
        let mut m = r.one();
        for (i, &n) in key.iter().enumerate() {
            if n > 0 {
                m = r.mul(&m, &r.pow(&x[i], u32::from(n)));
            }
        }
        let ce = r.add(&c[0], &r.mul(eps, &r.add(&c[1], &r.mul(eps, &c[2]))));
        out = r.add(&out, &r.mul(&m, &ce));
    }
    out
}

/// One native edge of a one-loop graph: momentum loop_sign·K + shift, with K
/// the canonical loop momentum of `families::route_diagram` (the C4 control).
struct OneLoopEdge {
    edge: usize,
    loop_sign: i16,
    shift: [i16; 4],
    /// Squared tree mass in top units: None for loop and external edges,
    /// Some(0) massless, Some(6) top, Some(25) Higgs.
    tree_mass: Option<i64>,
}

/// Exact Born-projected one-loop numerator in the routing and normalization
/// of `GraphContraction` (tree denominators, graph factor and 1/copies per
/// closed trace included; loop denominators excluded), as a control of the
/// Born-density network against the covariant `numerator` projection.
pub struct ExactOneLoop {
    pub channel: Channel,
    pub family: crate::families::Family,
    pub powers: Vec<usize>,
    pub closed_fermion: bool,
    edges: Vec<OneLoopEdge>,
    nets: Vec<SpinNetwork>,
}

impl ExactOneLoop {
    pub fn new(diagram: &FeynmanDiagram, channel: Channel) -> Result<Self, String> {
        let basis = diagram.loop_momentum_basis();
        if basis.loop_edges.len() != 1 {
            return Err("expected a one-loop graph".into());
        }
        let carriers = crate::families::external_carriers(diagram)?;
        let columns = basis
            .external_edges
            .iter()
            .map(|e| carriers.get(e).ok_or("unlabelled external carrier"))
            .collect::<Result<Vec<_>, _>>()?;
        let route = crate::families::route_diagram(diagram)?;
        let (sign, origin) = (route.transform.sign, route.transform.origin);
        let closed_fermion = route
            .edges
            .iter()
            .filter(|x| x.slot.is_some())
            .all(|x| (1..=6).contains(&x.pdg.abs()));
        let mut edges = Vec::new();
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
            edges.push(OneLoopEdge {
                edge: id.0,
                loop_sign: sign * l,
                shift,
                tree_mass,
            });
        }
        let loop_edges: BTreeSet<usize> = edges
            .iter()
            .filter(|e| e.loop_sign != 0)
            .map(|e| e.edge)
            .collect();
        let mut nets = Vec::new();
        for &d in &SPIN_DIMENSIONS[..3] {
            let (net, root) = super::native_network_full(diagram, channel, d, None, true)?;
            let degrees = net.degrees(&loop_edges)?;
            let plan = net.sampling_plan(root, &degrees);
            let copies = Clifford::new(d)?.copies;
            nets.push(SpinNetwork {
                net,
                root,
                degrees,
                plan,
                copies,
            });
        }
        Ok(Self {
            channel,
            family: route.family,
            powers: route.powers,
            closed_fermion,
            edges,
            nets,
        })
    }

    /// Rank in the loop momentum.
    pub fn rank(&self) -> usize {
        let sn = &self.nets[0];
        usize::from(sn.degrees[sn.root])
    }

    /// Born-projected value at the canonical loop momentum `k` of length
    /// SPIN_DIMENSIONS[dim] (dim < 3).
    pub fn value<R: Ring>(
        &self,
        r: &R,
        data: &ExactPointData<R>,
        dim: usize,
        k: &[R::E],
    ) -> Result<R::E, String> {
        let d = SPIN_DIMENSIONS[dim];
        if k.len() != d {
            return Err("loop momentum has the wrong dimension".into());
        }
        let sn = &self.nets[dim];
        let mut factor = if self.closed_fermion {
            r.inv(&r.int(sn.copies as i64))?
        } else {
            r.one()
        };
        let size = self.edges.iter().map(|e| e.edge + 1).max().unwrap_or(0);
        let mut fixed = vec![Vec::new(); size];
        let mut moving = vec![Vec::new(); size];
        for e in &self.edges {
            let mut q = vec![r.zero(); d];
            for (mu, out) in q.iter_mut().enumerate().take(4) {
                for (j, &c) in e.shift.iter().enumerate() {
                    if c != 0 {
                        *out = r.add(out, &r.scale_i64(&data.momenta[j][mu], i64::from(c)));
                    }
                }
            }
            if let Some(m) = e.tree_mass {
                let m2 = match m {
                    0 => r.zero(),
                    6 => r.one(),
                    25 => data.mh2.clone(),
                    _ => return Err("unrecognized one-loop tree mass".into()),
                };
                let den = r.sub(&minkowski(r, &q[..4], &q[..4]), &m2);
                factor = r.mul(&factor, &r.inv(&den).map_err(|_| "singular tree propagator")?);
            }
            fixed[e.edge] = q.clone();
            if e.loop_sign != 0 {
                for (mu, v) in q.iter_mut().enumerate() {
                    *v = r.add(v, &r.scale_i64(&k[mu], i64::from(e.loop_sign)));
                }
            }
            moving[e.edge] = q;
        }
        let mut caches = Vec::new();
        for (colours, density) in &data.densities {
            let input = ExactInputs {
                momenta: &data.momenta,
                edges: &fixed,
                colours: *colours,
                density,
                constants: &data.constants[dim],
            };
            caches.push(sn.net.exact_prepare(r, sn.root, &input, &sn.degrees)?);
        }
        let pivots: Vec<_> = data
            .densities
            .iter()
            .zip(&caches)
            .map(|((colours, density), cache)| {
                (
                    ExactInputs {
                        momenta: &data.momenta,
                        edges: &moving,
                        colours: *colours,
                        density,
                        constants: &data.constants[dim],
                    },
                    cache,
                )
            })
            .collect();
        let sum = sn
            .net
            .exact_sample(r, &sn.plan, &pivots)?
            .iter()
            .fold(r.zero(), |a, b| r.add(&a, b));
        Ok(r.mul(&sum, &factor))
    }
}
