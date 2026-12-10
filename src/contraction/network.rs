//! Pairwise tensor contractions in the mostly-minus metric. The same small
//! program can evaluate many loop momenta or fixed external colour samples.

use super::algebra::{Clifford, TensorLeaf};
pub(super) mod exact;
use crate::amplitude::C64;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::Arc;
use symbolica::atom::{Atom, AtomView};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(super) enum Space {
    Lorentz,
    Spin,
    Fund,
    Adj,
    Helicity,
}

#[derive(Clone, Copy, Debug)]
struct Axis {
    space: Space,
    leg: Option<usize>,
}

#[derive(Clone, Copy)]
pub(super) struct Inputs<'a> {
    pub momenta: &'a [[f64; 4]; 5],
    pub edges: &'a [Vec<f64>],
    pub states: &'a [[[C64; 4]; 2]; 4],
    pub colours: [usize; 4],
    pub top_mass: f64,
}

type NodeId = usize;
type Axes = Vec<usize>;

pub(super) struct Network {
    unit_couplings: Arc<crate::families::UnitCouplings>,
    axes: Vec<Axis>,
    slots: BTreeMap<(Space, Atom), usize>,
    cache: HashMap<Atom, NodeId>,
    products: HashMap<(NodeId, NodeId), NodeId>,
    pub clifford: Clifford,
    nodes: Vec<Node>,
    native_external: BTreeMap<usize, usize>,
    helicity_axes: [usize; 4],
    /// Replace external wavefunctions by the exact Born density leaf.
    pub(super) born_density: bool,
    /// Exact Gaussian-rational values of numeric leaves read from atoms.
    exact_numbers: HashMap<NodeId, (rug::Rational, rug::Rational)>,
}

struct Node {
    axes: Axes,
    op: Op,
}

enum Op {
    Leaf(TensorLeaf, Axes),
    Sum(Vec<NodeId>),
    Contract(NodeId, NodeId, Contraction),
    Power(NodeId, i32),
}

impl Op {
    fn sources(&self, mut f: impl FnMut(usize)) {
        match self {
            Self::Leaf(..) => (),
            Self::Sum(ns) => ns.iter().copied().for_each(f),
            Self::Power(a, _) => f(*a),
            Self::Contract(a, b, _) => {
                f(*a);
                f(*b);
            }
        }
    }
}

type Values = Arc<[C64]>;

pub(super) struct StaticCache {
    cells: Vec<Values>,
}

struct Step {
    node: NodeId,
    release: Vec<NodeId>,
}

/// Topological contractions shared by all colour pivots, followed by the
/// operations whose inputs actually depend on an external SU(3) index.
pub(super) struct SamplingPlan {
    shared: Vec<Step>,
    per_colour: Vec<Step>,
    shared_inputs: Vec<NodeId>,
    root: NodeId,
}

/// Offsets for free-index coordinates and for summed coordinates. Each
/// summed Lorentz slot contributes one metric. An explicit metric leaf
/// contains its own contravariant components.
struct Contraction {
    free: Vec<(usize, usize)>,
    summed: Vec<(usize, usize, f64)>,
}

fn strides(sizes: &[usize]) -> Vec<usize> {
    let mut result = vec![1; sizes.len()];
    for i in (1..sizes.len()).rev() {
        result[i - 1] = result[i] * sizes[i];
    }
    result
}

fn coordinates(i: usize, shape: &[usize], strides: &[usize], mut assign: impl FnMut(usize, usize)) {
    for (j, (&size, &stride)) in shape.iter().zip(strides).enumerate() {
        assign(j, (i / stride) % size);
    }
}

impl Network {
    pub fn new(dim: usize, native_external: BTreeMap<usize, usize>) -> Result<Self, String> {
        let helicity_axes = [0, 1, 2, 3];
        Ok(Self {
            unit_couplings: Default::default(),
            axes: helicity_axes
                .map(|leg| Axis {
                    space: Space::Helicity,
                    leg: Some(leg),
                })
                .to_vec(),
            slots: BTreeMap::new(),
            cache: HashMap::new(),
            products: HashMap::new(),
            nodes: Vec::new(),
            clifford: Clifford::new(dim)?,
            native_external,
            helicity_axes,
            born_density: false,
            exact_numbers: HashMap::new(),
        })
    }

    pub fn bind_couplings(&mut self, couplings: Arc<crate::families::UnitCouplings>) {
        self.unit_couplings = couplings;
    }

    fn size(&self, i: usize) -> usize {
        match self.axes[i] {
            Axis {
                space: Space::Lorentz,
                ..
            } => self.clifford.dim,
            Axis {
                space: Space::Spin, ..
            } => self.clifford.spin,
            Axis {
                space: Space::Helicity,
                ..
            } => 2,
            Axis { leg: Some(_), .. } => 1, // evaluate colour at a basis pivot
            Axis {
                space: Space::Fund, ..
            } => 3,
            Axis {
                space: Space::Adj, ..
            } => 8,
        }
    }

    fn shape(&self, axes: &[usize]) -> Vec<usize> {
        axes.iter().map(|&i| self.size(i)).collect()
    }

    fn slot(&mut self, atom: AtomView<'_>) -> Result<usize, String> {
        let AtomView::Fun(f) = atom else {
            return Err(format!("expected a tensor index, found {atom}"));
        };
        let symbol = f.get_symbol();
        let name = symbol.get_stripped_name();
        let args: Vec<_> = f.iter().collect();
        if name == "dind" && args.len() == 1 {
            return self.slot(args[0]);
        }
        let space = match name {
            "mink" => Space::Lorentz,
            "bis" => Space::Spin,
            "cof" => Space::Fund,
            "coad" => Space::Adj,
            _ => return Err(format!("unknown index representation {atom}")),
        };
        let [_, label] = args.as_slice() else {
            return Err(format!("bad index {atom}"));
        };
        let key = (space, (*label).to_owned());
        if let Some(id) = self.slots.get(&key) {
            return Ok(*id);
        }
        let leg = if let AtomView::Fun(l) = label {
            let components: Vec<_> = l.iter().collect();
            match l.get_symbol().get_stripped_name() {
                "leg" if components.len() == 1 => Some(
                    usize::try_from(i64::try_from(components[0]).map_err(str::to_owned)?)
                        .map_err(|e| e.to_string())?,
                ),
                "hedge" if components.len() == 2 && i64::try_from(components[1]) == Ok(1) => {
                    usize::try_from(i64::try_from(components[0]).map_err(str::to_owned)?)
                        .ok()
                        .and_then(|i| self.native_external.get(&i).copied())
                }
                _ => None,
            }
        } else {
            None
        };
        let id = self.axes.len();
        self.axes.push(Axis { space, leg });
        self.slots.insert(key, id);
        Ok(id)
    }

    fn push(&mut self, axes: Axes, op: Op) -> NodeId {
        let id = self.nodes.len();
        self.nodes.push(Node { axes, op });
        id
    }

    fn leaf(&mut self, leaf: TensorLeaf, slots: Axes) -> Result<NodeId, String> {
        let mut axes = slots.clone();
        axes.sort_unstable();
        if let Some(pair) = axes.windows(2).find(|p| p[0] == p[1]) {
            let index = pair[0];
            if self.axes[index].leg.is_some() {
                return Err("repeated free external index in a primitive tensor".into());
            }
            // The internal trace of the metric counts dimensions. A single
            // gamma or SU(3) generator has zero trace, as does f with any two
            // equal indices.
            let value = match &leaf {
                TensorLeaf::Metric(_) => self.size(index) as f64,
                TensorLeaf::Gamma if slots[0] == slots[1] => 0.,
                TensorLeaf::Generator if slots[1] == slots[2] => 0.,
                TensorLeaf::Structure => 0.,
                _ => return Err("unsupported internal trace in primitive tensor".into()),
            };
            axes.retain(|&i| i != index);
            return Ok(self.push(
                axes.clone(),
                Op::Leaf(TensorLeaf::Number(C64::new(value, 0.)), axes),
            ));
        }
        Ok(self.push(axes, Op::Leaf(leaf, slots)))
    }

    pub fn compile(&mut self, x: AtomView<'_>) -> Result<NodeId, String> {
        if let Some(n) = self.cache.get(&x.to_owned()) {
            return Ok(*n);
        }
        let id = match x {
            AtomView::Num(_) => {
                let id = self.leaf(
                    TensorLeaf::Number(C64::try_from(x).map_err(str::to_owned)?),
                    vec![],
                )?;
                self.exact_numbers.insert(id, exact::gaussian_rational(x)?);
                id
            }
            AtomView::Var(v) => {
                let symbol = v.get_symbol();
                let name = symbol.get_stripped_name();
                let leaf = match name {
                    "MT" => TensorLeaf::TopMass,
                    "dim" => TensorLeaf::Number(C64::new(self.clifford.dim as f64, 0.)),
                    _ => {
                        let [real, imaginary] = self
                            .unit_couplings
                            .get(name)
                            .ok_or_else(|| format!("unbound scalar {x} in graph numerator"))?;
                        TensorLeaf::Number(C64::new(f64::from(*real), f64::from(*imaginary)))
                    }
                };
                self.leaf(leaf, vec![])?
            }
            AtomView::Fun(f) => {
                let symbol = f.get_symbol();
                let name = symbol.get_stripped_name();
                let args: Vec<_> = f.iter().collect();
                let (leaf, slots) = match (name, args.as_slice()) {
                    ("u" | "ubar" | "v" | "vbar" | "ϵ" | "ϵbar", [_, s]) => {
                        let axis = self.slot(*s)?;
                        if self.axes[axis].leg.is_none() {
                            return Err(format!("wavefunction has a nonexternal port: {x}"));
                        }
                        // All helicities and the normalized spectator-space
                        // identity are supplied together by external().
                        (TensorLeaf::Number(C64::new(1., 0.)), vec![])
                    }
                    ("g" | "id", [a, b]) => {
                        let slots = vec![self.slot(*a)?, self.slot(*b)?];
                        if self.axes[slots[0]].space != self.axes[slots[1]].space {
                            return Err(format!("mixed metric {x}"));
                        }
                        (
                            TensorLeaf::Metric(self.axes[slots[0]].space == Space::Lorentz),
                            slots,
                        )
                    }
                    ("gamma", [a, b, c]) | ("t", [a, b, c]) | ("f", [a, b, c]) => (
                        match name {
                            "gamma" => TensorLeaf::Gamma,
                            "f" => TensorLeaf::Structure,
                            _ => TensorLeaf::Generator,
                        },
                        vec![self.slot(*a)?, self.slot(*b)?, self.slot(*c)?],
                    ),
                    ("Q" | "P", [id, a]) => {
                        let k = usize::try_from(i64::try_from(*id).map_err(str::to_owned)?)
                            .map_err(|e| e.to_string())?;
                        (
                            if name == "Q" {
                                TensorLeaf::Edge(k)
                            } else {
                                TensorLeaf::Momentum(k)
                            },
                            vec![self.slot(*a)?],
                        )
                    }
                    _ => return Err(format!("unsupported tensor function {x}")),
                };
                self.leaf(leaf, slots)?
            }
            AtomView::Add(a) => {
                let terms = a
                    .iter()
                    .map(|v| self.compile(v))
                    .collect::<Result<Vec<_>, _>>()?;
                let axes = self.nodes[terms[0]].axes.clone();
                if terms.iter().any(|&n| self.nodes[n].axes != axes) {
                    return Err(format!("sum with incompatible free indices in {x}"));
                }
                self.push(axes, Op::Sum(terms))
            }
            AtomView::Mul(m) => {
                let factors = m
                    .iter()
                    .map(|v| self.compile(v))
                    .collect::<Result<Vec<_>, _>>()?;
                self.product(factors)?
            }
            AtomView::Pow(p) => {
                let b = self.compile(p.get_base())?;
                let n = i32::try_from(i64::try_from(p.get_exp()).map_err(str::to_owned)?)
                    .map_err(|e| e.to_string())?;
                if self.nodes[b].axes.is_empty() {
                    self.push(vec![], Op::Power(b, n))
                } else if n == 2 {
                    self.product(vec![b, b])?
                } else {
                    return Err(format!("unsupported tensor power {x}"));
                }
            }
        };
        self.cache.insert(x.to_owned(), id);
        Ok(id)
    }

    pub fn product(&mut self, mut factors: Vec<NodeId>) -> Result<NodeId, String> {
        if factors.is_empty() {
            return self.leaf(TensorLeaf::Number(C64::new(1., 0.)), vec![]);
        }
        while factors.len() > 1 {
            let mut best = (true, usize::MAX, usize::MAX, 0, 1);
            for i in 0..factors.len() {
                for j in i + 1..factors.len() {
                    let a = &self.nodes[factors[i]].axes;
                    let b = &self.nodes[factors[j]].axes;
                    let free = a
                        .iter()
                        .filter(|k| !b.contains(k))
                        .chain(b.iter().filter(|k| !a.contains(k)))
                        .map(|&k| self.size(k))
                        .product::<usize>();
                    let shared = a
                        .iter()
                        .filter(|k| b.contains(k))
                        .map(|&k| self.size(k))
                        .product::<usize>();
                    let outer = !a.is_empty() && !b.is_empty() && !a.iter().any(|k| b.contains(k));
                    best = best.min((outer, free.saturating_mul(shared), free, i, j));
                }
            }
            let (_, _, _, i, j) = best;
            let b = factors.swap_remove(j);
            let a = factors.swap_remove(i);
            let node = self.contract(a, b);
            factors.push(node);
        }
        Ok(factors[0])
    }

    pub fn sum(&mut self, terms: Vec<NodeId>) -> Result<NodeId, String> {
        let first = *terms.first().ok_or("empty tensor sum")?;
        let axes = self.nodes[first].axes.clone();
        if terms.iter().any(|&i| self.nodes[i].axes != axes) {
            return Err("incompatible external slots in graph tensor sum".into());
        }
        Ok(self.push(axes, Op::Sum(terms)))
    }

    fn offsets(
        &self,
        axes: &[usize],
        a: &[usize],
        b: &[usize],
        metric: bool,
    ) -> Vec<(usize, usize, f64)> {
        let shape = self.shape(axes);
        let st = strides(&shape);
        let sa = strides(&self.shape(a));
        let sb = strides(&self.shape(b));
        let steps: Vec<_> = axes
            .iter()
            .map(|k| {
                (
                    a.iter().position(|i| i == k).map_or(0, |j| sa[j]),
                    b.iter().position(|i| i == k).map_or(0, |j| sb[j]),
                    metric && self.axes[*k].space == Space::Lorentz,
                )
            })
            .collect();
        (0..shape.iter().product())
            .map(|i| {
                let (mut x, mut y, mut sign) = (0, 0, 1.);
                coordinates(i, &shape, &st, |j, q| {
                    x += steps[j].0 * q;
                    y += steps[j].1 * q;
                    if steps[j].2 && q > 0 {
                        sign = -sign;
                    }
                });
                (x, y, sign)
            })
            .collect()
    }

    fn contract(&mut self, a: NodeId, b: NodeId) -> NodeId {
        let key = (a.min(b), a.max(b));
        if let Some(id) = self.products.get(&key) {
            return *id;
        }
        let lhs = &self.nodes[a].axes;
        let rhs = &self.nodes[b].axes;
        let summed: Vec<_> = lhs.iter().filter(|k| rhs.contains(k)).copied().collect();
        let mut free: Vec<_> = lhs
            .iter()
            .filter(|k| !rhs.contains(k))
            .chain(rhs.iter().filter(|k| !lhs.contains(k)))
            .copied()
            .collect();
        free.sort_unstable();
        let plan = Contraction {
            free: self
                .offsets(&free, lhs, rhs, false)
                .into_iter()
                .map(|(a, b, _)| (a, b))
                .collect(),
            summed: self.offsets(&summed, lhs, rhs, true),
        };
        let id = self.push(free, Op::Contract(a, b, plan));
        self.products.insert(key, id);
        id
    }

    /// Close each 4D external fermion line with its normalized trace on
    /// the spectator Clifford space. Both gluon helicities stay four-dimensional.
    pub fn external(&mut self, gg: bool) -> Result<Vec<NodeId>, String> {
        let mut factors = vec![];
        let axis = |net: &Network, space, leg| {
            net.axes
                .iter()
                .position(|a| a.space == space && a.leg == Some(leg))
                .ok_or_else(|| format!("missing {space:?} port on leg {leg}"))
        };
        if self.born_density {
            // Port order: gg (spin t, spin t̄, Lorentz g1, Lorentz g2);
            // q q̄ (spin q, spin q̄, spin t, spin t̄).
            let slots = if gg {
                vec![
                    axis(self, Space::Spin, 2)?,
                    axis(self, Space::Spin, 3)?,
                    axis(self, Space::Lorentz, 0)?,
                    axis(self, Space::Lorentz, 1)?,
                ]
            } else {
                (0..4)
                    .map(|leg| axis(self, Space::Spin, leg))
                    .collect::<Result<Vec<_>, _>>()?
            };
            factors.push(self.leaf(TensorLeaf::Density, slots)?);
            factors.extend(self.external_colours()?);
            return Ok(factors);
        }
        let pair = |net: &mut Network, a, b| {
            let slots = vec![
                axis(net, Space::Spin, a)?,
                axis(net, Space::Spin, b)?,
                net.helicity_axes[a],
                net.helicity_axes[b],
            ];
            net.leaf(TensorLeaf::FermionPair(a, b), slots)
        };
        factors.push(pair(self, 2, 3)?);
        if gg {
            for i in 0..2 {
                let slots = vec![axis(self, Space::Lorentz, i)?, self.helicity_axes[i]];
                factors.push(self.leaf(TensorLeaf::Polarization(i), slots)?);
            }
        } else {
            factors.push(pair(self, 0, 1)?);
        }
        factors.extend(self.external_colours()?);
        Ok(factors)
    }

    pub(super) fn evanescent_external(
        &mut self,
        density: Arc<super::evanescent::EvanescentDensity>,
    ) -> Result<Vec<NodeId>, String> {
        let mut slots = Vec::with_capacity(4);
        for (leg, space) in [Space::Lorentz, Space::Lorentz, Space::Spin, Space::Spin]
            .into_iter()
            .enumerate()
        {
            slots.push(
                self.axes
                    .iter()
                    .position(|a| a.space == space && a.leg == Some(leg))
                    .ok_or_else(|| format!("missing {space:?} port on gluon-channel leg {leg}"))?,
            );
        }
        let mut factors = vec![self.leaf(TensorLeaf::EvanescentBorn(density), slots)?];
        factors.extend(self.external_colours()?);
        Ok(factors)
    }

    fn external_colours(&mut self) -> Result<Vec<NodeId>, String> {
        // Fixed colour components carry one nonzero entry in each external colour space.
        let colour_axes: Vec<_> = self
            .axes
            .iter()
            .enumerate()
            .filter(|(_, a)| matches!(a.space, Space::Fund | Space::Adj) && a.leg.is_some())
            .map(|(i, _)| i)
            .collect();
        colour_axes
            .into_iter()
            .map(|id| self.leaf(TensorLeaf::ColourState, vec![id]))
            .collect()
    }

    /// Polynomial degree in the canonical loop momentum at each operation.
    pub fn degrees(&self, loop_edges: &BTreeSet<usize>) -> Result<Vec<u8>, String> {
        let mut degrees: Vec<u8> = Vec::with_capacity(self.nodes.len());
        for node in &self.nodes {
            let degree = match &node.op {
                Op::Leaf(TensorLeaf::Edge(id), _) => u8::from(loop_edges.contains(id)),
                Op::Leaf(..) => 0,
                Op::Sum(ns) => ns.iter().map(|&i| degrees[i]).max().unwrap_or(0),
                Op::Contract(a, b, _) => degrees[*a]
                    .checked_add(degrees[*b])
                    .ok_or("loop rank overflow")?,
                Op::Power(a, _) if degrees[*a] == 0 => 0,
                Op::Power(a, n) => degrees[*a]
                    .checked_mul(u8::try_from(*n).map_err(|_| "nonpolynomial graph numerator")?)
                    .ok_or("loop rank overflow")?,
            };
            degrees.push(degree);
        }
        Ok(degrees)
    }

    pub fn sampling_plan(&self, root: NodeId, degrees: &[u8]) -> SamplingPlan {
        let mut live = vec![false; self.nodes.len()];
        live[root] = true;
        for (i, n) in self.nodes.iter().enumerate().rev() {
            if live[i] {
                n.op.sources(|j| live[j] = true);
            }
        }
        let mut coloured = vec![false; self.nodes.len()];
        let mut shared_nodes = Vec::new();
        let mut colour_nodes = Vec::new();
        let mut shared_inputs = BTreeSet::new();
        for (i, n) in self.nodes.iter().enumerate() {
            if !live[i] {
                continue;
            }
            let mut depends = matches!(
                &n.op,
                Op::Leaf(TensorLeaf::EvanescentBorn(_) | TensorLeaf::Density, _)
            )
                || matches!(&n.op,Op::Leaf(_,slots) if slots.iter().any(|&j|{
                    let axis=self.axes[j];axis.leg.is_some() && matches!(axis.space,Space::Fund|Space::Adj)
                }));
            n.op.sources(|j| depends |= coloured[j]);
            coloured[i] = depends;
            if degrees[i] == 0 {
                continue;
            }
            if depends {
                colour_nodes.push(i);
                n.op.sources(|j| {
                    if degrees[j] > 0 && !coloured[j] {
                        shared_inputs.insert(j);
                    }
                });
            } else {
                shared_nodes.push(i);
            }
        }
        if degrees[root] > 0 && !coloured[root] {
            shared_inputs.insert(root);
        }
        let schedule = |nodes: Vec<NodeId>, keep: &BTreeSet<NodeId>| {
            let mut uses = vec![0_usize; self.nodes.len()];
            for &i in &nodes {
                self.nodes[i].op.sources(|j| uses[j] += 1);
            }
            nodes
                .into_iter()
                .map(|i| {
                    let mut release = Vec::new();
                    self.nodes[i].op.sources(|j| {
                        uses[j] -= 1;
                        if uses[j] == 0 && degrees[j] > 0 && !keep.contains(&j) {
                            release.push(j);
                        }
                    });
                    Step { node: i, release }
                })
                .collect()
        };
        SamplingPlan {
            shared: schedule(shared_nodes, &shared_inputs),
            per_colour: schedule(colour_nodes, &BTreeSet::from([root])),
            shared_inputs: shared_inputs.into_iter().collect(),
            root,
        }
    }

    fn run_stage(
        &self,
        steps: &[Step],
        input: &Inputs<'_>,
        data: &mut [Values],
    ) -> Result<(), String> {
        for step in steps {
            data[step.node] = self.cell(&self.nodes[step.node], input, data)?;
            for &j in &step.release {
                data[j] = Arc::from([]);
            }
        }
        Ok(())
    }

    pub fn sample(
        &self,
        plan: &SamplingPlan,
        input: &Inputs<'_>,
        pivots: &[([usize; 4], StaticCache)],
    ) -> Result<Vec<[C64; 16]>, String> {
        if self.nodes[plan.root].axes != self.helicity_axes {
            return Err(format!(
                "uncontracted tensor ports {:?}",
                self.nodes[plan.root].axes
            ));
        }
        self.sample_values(plan, input, pivots)?
            .iter()
            .map(|row| {
                row.as_ref()
                    .try_into()
                    .map_err(|_| "invalid sampled helicity tensor shape".into())
            })
            .collect()
    }

    pub(super) fn sample_evanescent(
        &self,
        plan: &SamplingPlan,
        input: &Inputs<'_>,
        pivots: &[([usize; 4], StaticCache)],
    ) -> Result<C64, String> {
        let values = self.evanescent_colours(plan, input, pivots)?;
        Ok((values[0] + values[1]) + values[2])
    }

    pub(super) fn evanescent_colours(
        &self,
        plan: &SamplingPlan,
        input: &Inputs<'_>,
        pivots: &[([usize; 4], StaticCache)],
    ) -> Result<[C64; 3], String> {
        if !self.nodes[plan.root].axes.is_empty() || pivots.len() != 3 {
            return Err(
                "the gg evanescent Born interference needs a scalar and three colour pivots".into(),
            );
        }
        let rows = self.sample_values(plan, input, pivots)?;
        Ok([rows[0][0] * 4., rows[1][0] * 4., rows[2][0]])
    }

    fn sample_values(
        &self,
        plan: &SamplingPlan,
        input: &Inputs<'_>,
        pivots: &[([usize; 4], StaticCache)],
    ) -> Result<Vec<Values>, String> {
        let (first, cache) = pivots.first().ok_or("missing sampled external colours")?;
        let mut shared = cache.cells.clone();
        self.run_stage(
            &plan.shared,
            &Inputs {
                colours: *first,
                ..*input
            },
            &mut shared,
        )?;
        let mut out = Vec::with_capacity(pivots.len());
        for (colours, cache) in pivots {
            let mut data = cache.cells.clone();
            for &j in &plan.shared_inputs {
                data[j] = shared[j].clone();
            }
            self.run_stage(
                &plan.per_colour,
                &Inputs {
                    colours: *colours,
                    ..*input
                },
                &mut data,
            )?;
            out.push(data[plan.root].clone());
        }
        Ok(out)
    }

    /// Keep loop-independent tensors only where they enter a loop-dependent operation.
    pub fn prepare(
        &self,
        root: NodeId,
        input: &Inputs<'_>,
        degrees: &[u8],
    ) -> Result<StaticCache, String> {
        let mut data: Vec<Values> = vec![Arc::from([]); self.nodes.len()];
        let mut save = vec![false; self.nodes.len()];
        for (k, n) in self.nodes.iter().enumerate() {
            if degrees[k] == 0 {
                data[k] = self.cell(n, input, &data)?;
            } else {
                n.op.sources(|i| {
                    if degrees[i] == 0 {
                        save[i] = true;
                    }
                });
            }
        }
        save[root] = degrees[root] == 0;
        for (cell, keep) in data.iter_mut().zip(save) {
            if !keep {
                *cell = Arc::from([]);
            }
        }
        Ok(StaticCache { cells: data })
    }

    fn cell(&self, n: &Node, input: &Inputs<'_>, data: &[Values]) -> Result<Values, String> {
        let values: Vec<C64> = match &n.op {
            Op::Leaf(leaf, slots) => {
                let shape = self.shape(&n.axes);
                let st = strides(&shape);
                let positions: Vec<_> = slots
                    .iter()
                    .map(|k| n.axes.binary_search(k).unwrap())
                    .collect();
                let mut d = vec![0; slots.len()];
                (0..shape.iter().product())
                    .map(|i| {
                        for (j, (&id, &pos)) in slots.iter().zip(&positions).enumerate() {
                            let slot = self.axes[id];
                            d[j] = match (slot.space, slot.leg) {
                                (Space::Fund | Space::Adj, Some(leg)) => input.colours[leg],
                                _ => (i / st[pos]) % shape[pos],
                            };
                        }
                        leaf.value(&d, &self.clifford, input)
                    })
                    .collect()
            }
            Op::Sum(ns) => {
                let mut v = data[ns[0]].to_vec();
                for &a in &ns[1..] {
                    for (o, x) in v.iter_mut().zip(data[a].iter()) {
                        *o += *x;
                    }
                }
                v
            }
            Op::Contract(a, b, plan) => plan
                .free
                .iter()
                .map(|&(x, y)| {
                    plan.summed.iter().fold(C64::default(), |v, &(l, r, s)| {
                        v + data[*a][x + l] * data[*b][y + r] * s
                    })
                })
                .collect(),
            Op::Power(a, n) => {
                let base = data[*a][0];
                if *n < 0 && base == C64::default() {
                    return Err("singular scalar denominator in graph contraction".into());
                }
                let mut out = C64::new(1., 0.);
                for _ in 0..n.unsigned_abs() {
                    out *= base;
                }
                if *n < 0 {
                    out = C64::new(1., 0.) / out;
                }
                vec![out]
            }
        };
        Ok(Arc::from(values))
    }

    pub fn evaluate(&self, root: NodeId, input: &Inputs<'_>) -> Result<[C64; 16], String> {
        self.evaluate_cached(root, input, None)
    }

    pub fn evaluate_cached(
        &self,
        root: NodeId,
        input: &Inputs<'_>,
        cache: Option<&StaticCache>,
    ) -> Result<[C64; 16], String> {
        self.evaluate_many(&[root], input, cache)?
            .pop()
            .ok_or_else(|| "missing helicity tensor".into())
    }

    pub fn evaluate_many(
        &self,
        roots: &[NodeId],
        input: &Inputs<'_>,
        cache: Option<&StaticCache>,
    ) -> Result<Vec<[C64; 16]>, String> {
        for &root in roots {
            if self.nodes[root].axes != self.helicity_axes {
                return Err(format!(
                    "uncontracted tensor ports {:?}",
                    self.nodes[root].axes
                ));
            }
        }
        let mut data: Vec<Values> = cache.map_or_else(
            || vec![Arc::from([]); self.nodes.len()],
            |c| c.cells.clone(),
        );
        let mut remaining = vec![0; self.nodes.len()];
        let mut live = vec![false; self.nodes.len()];
        for &root in roots {
            live[root] = true;
            remaining[root] += 1;
        }
        for (k, n) in self.nodes.iter().enumerate().rev() {
            if live[k] && data[k].is_empty() {
                n.op.sources(|i| {
                    remaining[i] += 1;
                    live[i] = true;
                });
            }
        }
        for (k, n) in self.nodes.iter().enumerate() {
            if !live[k] || !data[k].is_empty() {
                continue;
            }
            data[k] = self.cell(n, input, &data)?;
            n.op.sources(|i| {
                remaining[i] -= 1;
                if remaining[i] == 0 {
                    data[i] = Arc::from([]);
                }
            });
        }
        roots
            .iter()
            .map(|&root| {
                data[root]
                    .as_ref()
                    .try_into()
                    .map_err(|_| "invalid helicity tensor shape".into())
            })
            .collect()
    }
}
