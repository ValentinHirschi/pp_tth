use super::TwoLoopGraphInfo;
use std::collections::BTreeMap;

/// Maximum polynomial degree in D_s at fixed Cartesian and extra-dimensional
/// Gram coordinates. This certificate covers two open-line gamma vertices,
/// ordinary scalar Yukawa vertices, closed Dirac traces and cubic gluon vertices.
#[derive(Clone, Debug, serde::Serialize)]
pub struct CubicSpinDegree {
    pub cubic_gluon_vertices: usize,
    pub gamma_ports: [usize; 2],
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub closed_trace_gluon_edges: Vec<Vec<usize>>,
    pub metric_routings_by_degree_bound: BTreeMap<usize, usize>,
    pub maximum_degree: usize,
}
impl CubicSpinDegree {
    /// Fit a structurally linear polynomial from its D_s=6 and 8 values.
    /// These are respectively ε=-1 and -2. A constant uses the central D_s=7 value.
    pub fn constrained_epsilon(&self, w: [crate::amplitude::C64; 3]) -> [crate::amplitude::C64; 3] {
        let [a, b, c] = w;
        let zero = crate::amplitude::C64::default();
        match self.maximum_degree {
            0 => [a - b * 1.5 + c * 2.25, zero, zero],
            1 => [a - c * 2., b - c * 3., zero],
            _ => w,
        }
    }
}

fn representative(parents: &[usize], mut i: usize) -> usize {
    while parents[i] != i {
        i = parents[i];
    }
    i
}
impl TwoLoopGraphInfo {
    /// The number of metric routings assumes the pinned renormalizable SM
    /// gamma, Yukawa and three-gluon vertices. A model with a different
    /// Lorentz numerator retains the unconstrained dimensional interpolation.
    pub fn cubic_spin_degree(&self, model_fingerprint: &str) -> Option<CubicSpinDegree> {
        if model_fingerprint != "e8413cab47e6b784557c6c14527117aa0106a4862a903ac520a86f8bd41ff384" {
            return None;
        }
        if self.closed_quark_edges.len() != self.closed_quark_flavours.len()
            || self
                .edges
                .iter()
                .filter(|e| e.external && (1..=6).contains(&e.pdg.abs()))
                .count()
                != 2
        {
            return None;
        }
        let mut trace_owner = BTreeMap::new();
        for (trace, edges) in self.closed_quark_edges.iter().enumerate() {
            for e in edges {
                if trace_owner.insert(*e, trace).is_some() {
                    return None;
                }
            }
        }
        let mut vertices = BTreeMap::<usize, Vec<(i64, usize)>>::new();
        let mut gluons = BTreeMap::new();
        for e in &self.edges {
            if !matches!(e.pdg.abs(), 1..=6 | 21 | 25) || e.source == e.target {
                return None;
            }
            if e.pdg == 21 {
                let index = gluons.len();
                if gluons.insert(e.edge, index).is_some() {
                    return None;
                }
            }
            for v in [e.source, e.target].into_iter().flatten() {
                vertices.entry(v).or_default().push((e.pdg.abs(), e.edge));
            }
        }
        let mut cubic = Vec::new();
        let mut ports = Vec::new();
        let mut trace_gluons = vec![Vec::new(); self.closed_quark_edges.len()];
        for incidences in vertices.values_mut() {
            incidences.sort_unstable();
            match incidences.as_slice() {
                [(21, a), (21, b), (21, c)] => cubic.push([gluons[a], gluons[b], gluons[c]]),
                [(q, a), (r, b), (21, g)] if q == r && (1..=6).contains(q) => {
                    if trace_owner.get(a) != trace_owner.get(b) {
                        return None;
                    }
                    if let Some(&owner) = trace_owner.get(a) {
                        trace_gluons[owner].push(*g);
                    } else {
                        ports.push(*g);
                    }
                }
                [(6, a), (6, b), (25, _)] if trace_owner.get(a) == trace_owner.get(b) => (),
                _ => return None,
            }
        }
        let gamma_ports: [usize; 2] = ports.try_into().ok()?;
        if trace_gluons.iter().any(|t| t.is_empty() || t.len() > 4) {
            return None;
        }
        let mapped = trace_gluons
            .iter()
            .map(|t| t.iter().map(|g| gluons[g]).collect())
            .collect::<Vec<_>>();
        let histogram = metric_routings(
            &cubic,
            &mapped,
            gamma_ports.map(|g| gluons[&g]),
            gluons.len(),
        )?;
        Some(CubicSpinDegree {
            cubic_gluon_vertices: cubic.len(),
            gamma_ports,
            closed_trace_gluon_edges: trace_gluons,
            maximum_degree: *histogram.keys().next_back()?,
            metric_routings_by_degree_bound: histogram,
        })
    }
}

type Pairing = Vec<(usize, usize)>;
/// A normalized closed trace of slashed vectors and gluon gamma vertices is a
/// sum of metric pairings. A gluon index may be linked to a fixed vector or
/// to another gluon index. Dropping vector-leg multiplicities preserves an upper bound.
fn trace_pairings(ports: &[usize]) -> Vec<Pairing> {
    let Some((&head, tail)) = ports.split_first() else {
        return vec![Vec::new()];
    };
    let mut choices = trace_pairings(tail);
    for (i, &other) in tail.iter().enumerate() {
        let mut rest = tail.to_vec();
        rest.remove(i);
        for mut pairs in trace_pairings(&rest) {
            pairs.push((head, other));
            choices.push(pairs);
        }
    }
    choices
}
fn metric_routings(
    cubic: &[[usize; 3]],
    closed: &[Vec<usize>],
    gamma: [usize; 2],
    count: usize,
) -> Option<BTreeMap<usize, usize>> {
    let mut histogram = BTreeMap::new();
    let mut local: Vec<Vec<Pairing>> = cubic
        .iter()
        .map(|v| (0..3).map(|j| vec![(v[j], v[(j + 1) % 3])]).collect())
        .collect();
    local.extend(closed.iter().map(|g| trace_pairings(g)));
    let choices = local
        .iter()
        .try_fold(1_usize, |n, v| n.checked_mul(v.len()))?;
    for pattern in 0..choices {
        let mut parents: Vec<_> = (0..count).collect();
        let mut p = pattern;
        let mut traces = 0;
        for vertices in &local {
            let selected = p % vertices.len();
            p /= vertices.len();
            for &(u, v) in &vertices[selected] {
                let a = representative(&parents, u);
                let b = representative(&parents, v);
                if a == b {
                    traces += 1;
                } else {
                    parents[a] = b;
                }
            }
        }
        // A gamma_mu ... gamma^mu can add one D_s. With distinct vector
        // endpoints the Clifford algebra contains only fixed vector dots.
        let contracted_gamma =
            representative(&parents, gamma[0]) == representative(&parents, gamma[1]);
        let degree = traces + usize::from(contracted_gamma);
        *histogram.entry(degree).or_default() += 1;
    }
    Some(histogram)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn four_cubic_vertices_have_at_most_one_dimension_trace() {
        let square = [[1, 9, 10], [0, 11, 12], [8, 9, 11], [7, 10, 12]];
        assert_eq!(
            metric_routings(&square, &[], [7, 8], 13).unwrap(),
            BTreeMap::from([(0, 74), (1, 7)])
        );
    }
    #[test]
    fn closed_triangle_and_box_gamma_indices_leave_at_most_one_trace() {
        assert_eq!(
            metric_routings(&[[1, 7, 12]], &[vec![0, 8, 12]], [7, 8], 13).unwrap(),
            BTreeMap::from([(0, 11), (1, 1)])
        );
        assert_eq!(
            metric_routings(&[], &[vec![0, 1, 7, 8]], [7, 8], 9).unwrap(),
            BTreeMap::from([(0, 8), (1, 2)])
        );
    }
}
