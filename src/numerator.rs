//! One-loop covariant numerator projection in a complete scalar-product basis.
//!
//! Every weight is a Symbolica tensor expression. The colour tensors,
//! Dirac matrices and native external wavefunction markers remain available
//! for physical external-state contractions. The scalar targets all
//! use the original dimension D and the canonical routing of `families`.

mod projector;
pub use projector::{Coordinate, ProjectionFrame, ScalarPolynomial};

use crate::families::{Family, Mass, RoutedGraph, Shift, external_carriers, route_diagram, square};
use feynkit_graph::{
    FeynmanDiagram, NumeratorInterface, expressions::evaluate_overall_factor, symbols,
};
use idenso::tensor::SymbolicTensor;
use std::collections::BTreeMap;
use symbolica::{
    atom::{Atom, AtomCore, AtomView},
    id::{Pattern, Replacement},
    symbol,
};

type Components = BTreeMap<Vec<Atom>, Atom>;

fn add_weight<K: Ord>(dest: &mut BTreeMap<K, Atom>, key: K, value: Atom) {
    if !value.is_zero() {
        *dest.entry(key).or_insert_with(Atom::new) += value;
    }
}

/// Native K(0,slot) and P(i,slot) carry the same Minkowski representation
/// as the original HEPKit edge momentum. i=0,1,2,3 means p1,p2,pt,ptbar.
fn shifted_vector(shift: Shift, slot: &Atom) -> Atom {
    Atom::add_many(shift.into_iter().enumerate().filter_map(|(i, weight)| {
        (weight != 0)
            .then(|| Atom::num(i64::from(weight)) * symbols::external_momentum().call((i, slot)))
    }))
}

fn route_numerator(diagram: &FeynmanDiagram, route: &RoutedGraph) -> Result<Atom, String> {
    let d = symbols::dimension().into();
    // Promote each local UFO rule before multiplying fragments. Thus an
    // internal metric/Gamma trace always sees the integration dimension.
    let independent = diagram
        .vertices()
        .map(|(_, v)| &v.numerator)
        .chain(diagram.edges().map(|(_, _, e)| &e.numerator))
        .chain([diagram.numerator_prefactor(), diagram.projector()]);
    let fragments = independent
        .map(|x| x.with_lorentz_dimension(d).map_err(|e| e.to_string()))
        .collect::<Result<Vec<_>, _>>()?;
    let tensor = SymbolicTensor::multiply_many(&fragments).map_err(|e| e.to_string())?;
    let (expression, _) = NumeratorInterface::export(&tensor);

    let slot = Atom::var(symbol!("pp_tth::momentum_slot_"));
    let mut rules = Vec::new();
    let mut edge_rule = |id: usize, sign: i16, shift: Shift| {
        let target = shifted_vector(shift, &slot)
            + Atom::num(i64::from(sign)) * symbols::loop_momentum().call((0, &slot));
        rules.push(Replacement::new(
            symbols::momentum().call((id, &slot)).to_pattern(),
            target,
        ));
    };
    for edge in &route.edges {
        let sign = edge.native_loop_sign;
        let shift =
            std::array::from_fn(|i| edge.native_shift[i] - sign * route.transform.origin[i]);
        edge_rule(edge.edge, sign * route.transform.sign, shift);
    }
    for (edge, shift) in external_carriers(diagram)? {
        edge_rule(edge.0, 0, shift);
    }
    let raw = expression.replace_multiple(rules);
    // External operator ports use physical leg numbers across all graphs.
    // Do this after momentum routing, which can copy index arguments.
    let mut external_rules = Vec::new();
    for half in diagram.half_edges() {
        if let Some(leg) = diagram
            .edges()
            .find(|(id, _, _)| *id == half.edge)
            .and_then(|(_, _, e)| e.external.as_ref())
        {
            let hedge = diagram
                .half_edge_id(half)
                .ok_or("invalid external half edge")?;
            external_rules.push(Replacement::new(
                Pattern::Literal(symbols::hedge_index().call((hedge.0, 1))),
                Pattern::Literal(symbol!("pp_tth::leg").call(leg.index)),
            ));
        }
    }
    let routed = raw.replace_multiple(external_rules);
    if routed.contains_symbol(symbols::momentum()) {
        return Err("native edge momentum has an unsupported component signature".into());
    }
    Ok(routed)
}

fn multiply_components(a: &Components, b: &Components) -> Components {
    let mut result = Components::new();
    for (sa, ca) in a {
        for (sb, cb) in b {
            let mut slots = sa.clone();
            slots.extend_from_slice(sb);
            slots.sort_unstable();
            add_weight(&mut result, slots, ca * cb);
        }
    }
    result
}

/// Preserve the factored loop-independent UFO tensors. Only branch across
/// additions that actually contain a component of the canonical loop vector.
fn split_components(a: AtomView<'_>) -> Result<Components, String> {
    if !a.contains_symbol(symbols::loop_momentum()) {
        return Ok(BTreeMap::from([(Vec::new(), a.to_owned())]));
    }
    let result = match a {
        AtomView::Fun(f) if f.get_symbol() == symbols::loop_momentum() => {
            let args: Vec<_> = f.iter().collect();
            if args.len() != 2 || !args[0].is_zero() {
                return Err("expected an indexed one-loop momentum".into());
            }
            BTreeMap::from([(vec![args[1].to_owned()], Atom::one())])
        }
        AtomView::Add(sum) => {
            let mut result = Components::new();
            for term in sum.iter() {
                for (slots, weight) in split_components(term)? {
                    add_weight(&mut result, slots, weight);
                }
            }
            result
        }
        AtomView::Mul(prod) => {
            let mut result = BTreeMap::from([(Vec::new(), Atom::one())]);
            for f in prod.iter() {
                result = multiply_components(&result, &split_components(f)?);
            }
            result
        }
        AtomView::Pow(power) => {
            let n = u8::try_from(i64::try_from(power.get_exp()).map_err(|e| e.to_string())?)
                .map_err(|_| "non-polynomial loop momentum")?;
            let base = split_components(power.get_base())?;
            let mut result = BTreeMap::from([(Vec::new(), Atom::one())]);
            for _ in 0..n {
                result = multiply_components(&result, &base);
            }
            result
        }
        _ => {
            return Err(format!(
                "loop momentum occurs inside an unsupported function: {a}"
            ));
        }
    };
    Ok(result)
}

/// A native numerator polynomial in explicit loop-vector components. All
/// directions and scalar denominators refer to its canonical graph family.
pub struct LoopNumerator {
    pub route: RoutedGraph,
    pub components: BTreeMap<Vec<Atom>, Atom>,
    pub graph_factor: Atom,
}

impl LoopNumerator {
    pub fn from_diagram(diagram: &FeynmanDiagram) -> Result<Self, String> {
        let route = route_diagram(diagram)?;
        let atom = route_numerator(diagram, &route)?;
        let mut components = split_components(atom.as_view())?;
        components.retain(|_, weight| !weight.is_zero());
        Ok(Self {
            route,
            components,
            graph_factor: evaluate_overall_factor(diagram.overall_factor().as_view()),
        })
    }

    pub fn rank(&self) -> usize {
        self.components.keys().map(Vec::len).max().unwrap_or(0)
    }

    /// The tree propagators and the native graph factor are included exactly
    /// once in `common_factor`; amputated loop denominators become target powers.
    pub fn targets(&self, frame: &ProjectionFrame) -> Result<WeightedTargets, String> {
        if frame.family != self.route.family {
            return Err("projection frame uses another canonical family".into());
        }
        let mut factors = vec![];
        for edge in self.route.edges.iter().filter(|e| e.slot.is_none()) {
            let mut inv = square(edge.native_shift);
            match edge.mass {
                Mass::Zero => (),
                Mass::Top => inv[0] -= 1,
                Mass::Higgs => inv[1] -= 1,
            }
            let value = frame.interval(inv);
            if value.is_zero() {
                return Err(format!("on-shell tree propagator on edge {}", edge.edge));
            }
            factors.push(value);
        }
        let common_factor = &self.graph_factor / Atom::mul_many(factors);
        let mut powers = self
            .route
            .powers
            .iter()
            .map(|&n| i16::try_from(n))
            .collect::<Result<Vec<_>, _>>()
            .map_err(|e| e.to_string())?;
        powers.resize(frame.slots(), 0);
        let polynomial = frame.project(&self.components);
        let terms = polynomial
            .into_iter()
            .map(|(monomial, coefficient)| {
                let mut signed = powers.clone();
                for (i, &n) in monomial.iter().enumerate() {
                    signed[frame.coordinate_slots[i]] -= i16::from(n);
                }
                (signed, coefficient)
            })
            .collect();
        Ok(WeightedTargets {
            family: self.route.family.clone(),
            coordinates: frame.coordinates.clone(),
            common_factor,
            terms,
        })
    }
}

/// Integral powers are in physical-propagator order, followed by the listed
/// ISP slots. Negative powers denote factors of that scalar coordinate.
pub struct WeightedTargets {
    pub family: Family,
    pub coordinates: [Coordinate; 5],
    pub common_factor: Atom,
    pub terms: BTreeMap<Vec<i16>, Atom>,
}

impl WeightedTargets {
    /// Support with a nonzero loop scale. A polynomial numerator cannot give
    /// a nonzero dimensionally regulated integral to an otherwise scaleless
    /// sector. This test uses the invariant relations of the on-shell process.
    pub fn has_scale(&self, powers: &[i16]) -> bool {
        let lines: Vec<_> = self
            .family
            .propagators
            .iter()
            .zip(powers)
            .filter(|(_, n)| **n > 0)
            .map(|(p, _)| p)
            .collect();
        lines.iter().any(|p| p.mass != Mass::Zero)
            || lines.iter().enumerate().any(|(i, p)| {
                lines[i + 1..].iter().any(|q| {
                    let diff = std::array::from_fn(|j| p.shift[j] - q.shift[j]);
                    square(diff) != [0; 7]
                })
            })
    }

    /// A linear spin/colour projector can be applied to the open coefficients
    /// before they are summed and before any reduction or numerical transport.
    pub fn contract<F>(&self, mut project: F) -> BTreeMap<Vec<i16>, Atom>
    where
        F: FnMut(&Atom) -> Atom,
    {
        self.terms
            .iter()
            .filter_map(|(key, tensor)| {
                let coefficient = &self.common_factor * project(tensor);
                (!coefficient.is_zero()).then(|| (key.clone(), coefficient))
            })
            .collect()
    }
}
