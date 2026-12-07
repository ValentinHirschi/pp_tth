//! Triangle integration by parts with a massless anchor and a retained
//! transfer of matching mass for each other inner line. All powers refer to
//! the original graph's canonical denominator slots.
use super::routing::{Coeff, RoutedEdge, RoutedGraph, Transform};
use crate::families::Mass;
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct SignedLine {
    pub edge: usize,
    pub slot: usize,
    /// The momentum used in the triangle rule equals sign times this native edge.
    pub sign: i16,
    pub native_coeff: Coeff,
    pub mass: Mass,
}

impl SignedLine {
    fn new(e: &RoutedEdge, sign: i16) -> Result<Self, String> {
        Ok(Self {
            edge: e.edge,
            slot: e.slot.ok_or("triangle edge has no loop-momentum slot")?,
            sign,
            native_coeff: e.coeff,
            mass: e.mass,
        })
    }

    pub fn coeff(&self) -> Coeff {
        self.native_coeff.map(|c| c * self.sign)
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct TriangleRule {
    /// Filled when matching the explicit graph incidence of a closed light trace.
    pub beam: Option<usize>,
    pub inner_and_outer_loops_in_native: Transform,
    /// r², (r+Q)²−m_Q², (r+R)²−m_R².
    pub inner: [SignedLine; 3],
    /// Q²−m_Q² and R²−m_R²; neither momentum depends on the inner loop.
    pub transfers: [SignedLine; 2],
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Term {
    pub weight: i32,
    pub powers: Vec<i32>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct TriangleIdentity {
    /// (D + dimensional_offset) I(original powers) = sum of the signed terms.
    pub dimensional_offset: i64,
    pub terms: Vec<Term>,
}

impl TriangleRule {
    /// Match the triangle in a native graph and prove r+Q and r+R as signed
    /// identities in all loop and external momenta. A spectator may carry
    /// arbitrary external shifts but cannot depend on r.
    pub fn from_graph(g: &RoutedGraph) -> Result<Option<Self>, String> {
        let Some(trace) = g
            .fermions
            .iter()
            .find(|c| c.external.is_empty() && c.pdg < 6 && c.edges.len() == 3)
        else {
            return Ok(None);
        };
        let inside = g
            .edges
            .iter()
            .filter(|e| trace.edges.contains(&e.edge))
            .collect::<Vec<_>>();
        if inside.len() != 3 || inside.iter().any(|e| e.mass != Mass::Zero) {
            return Ok(None);
        }
        let vertices = inside
            .iter()
            .flat_map(|e| [e.source, e.target])
            .collect::<BTreeSet<_>>();
        let attached = g
            .external_vertices
            .iter()
            .enumerate()
            .filter(|(_, v)| vertices.contains(v))
            .collect::<Vec<_>>();
        let [(beam, external_vertex)] = attached.as_slice() else {
            return Ok(None);
        };
        if *beam >= 2 || vertices.len() != 3 {
            return Ok(None);
        }
        let Some(anchor) = inside
            .iter()
            .copied()
            .find(|e| e.source != **external_vertex && e.target != **external_vertex)
        else {
            return Ok(None);
        };
        let mut inner = Vec::new();
        let mut transfers = Vec::new();
        for v in [anchor.source, anchor.target] {
            let Some(other) = inside
                .iter()
                .copied()
                .find(|e| e.edge != anchor.edge && (e.source == v || e.target == v))
            else {
                return Ok(None);
            };
            let outer = g
                .edges
                .iter()
                .filter(|e| !trace.edges.contains(&e.edge) && (e.source == v || e.target == v))
                .collect::<Vec<_>>();
            let [q] = outer.as_slice() else {
                return Ok(None);
            };
            if q.mass != Mass::Zero || q.pdg.abs() != 21 || q.slot.is_none() {
                return Ok(None);
            }
            let signs = [-1i16, 1]
                .into_iter()
                .find_map(|s| {
                    [-1i16, 1].into_iter().find_map(|t| {
                        ((0..6).all(|i| s * other.coeff[i] == anchor.coeff[i] + t * q.coeff[i]))
                            .then_some((s, t))
                    })
                })
                .ok_or("triangle momentum transfer does not close")?;
            inner.push(SignedLine::new(other, signs.0)?);
            transfers.push(SignedLine::new(q, signs.1)?);
        }
        let transfers: [SignedLine; 2] =
            transfers.try_into().map_err(|_| "expected two transfers")?;
        let r = anchor.coeff;
        let q = transfers[0].coeff();
        let determinant = r[0] * q[1] - r[1] * q[0];
        if determinant.abs() != 1 {
            return Err("triangle and spectator do not form a unimodular loop basis".into());
        }
        let basis = Transform {
            new_from_native: [r, q],
        };
        if g.edges
            .iter()
            .filter(|e| !trace.edges.contains(&e.edge))
            .any(|e| basis.apply(e.coeff)[0] != 0)
        {
            return Ok(None);
        }
        let [adjacent_1, adjacent_2] = inner
            .try_into()
            .map_err(|_| "expected two adjacent triangle edges")?;
        let inner = [SignedLine::new(anchor, 1)?, adjacent_1, adjacent_2];
        let slots: BTreeSet<_> = inner
            .iter()
            .chain(transfers.iter())
            .map(|l| l.slot)
            .collect();
        if slots.len() != 5 {
            return Ok(None);
        }
        Ok(Some(Self {
            beam: Some(*beam),
            inner_and_outer_loops_in_native: basis,
            inner,
            transfers,
        }))
    }

    /// Match the scalar identity without using particle connectivity. The
    /// unimodular basis and common signed momentum differences certify that
    /// all spectators are independent of r. Massive adjacent lines require
    /// precisely the same mass in the corresponding transfer denominator.
    pub fn from_denominators(g: &RoutedGraph) -> Result<Option<Self>, String> {
        let lines = (0..g.family.propagators.len())
            .map(|i| {
                g.edges
                    .iter()
                    .find(|e| e.slot == Some(i))
                    .ok_or("missing canonical denominator slot")
            })
            .collect::<Result<Vec<_>, _>>()?;
        for &anchor in lines.iter().filter(|e| e.mass == Mass::Zero) {
            for &outer in &lines {
                let [r, q] = [anchor.coeff, outer.coeff];
                if (r[0] * q[1] - r[1] * q[0]).abs() != 1 {
                    continue;
                }
                let basis = Transform {
                    new_from_native: [r, q],
                };
                let active = lines
                    .iter()
                    .copied()
                    .filter(|e| e.edge != anchor.edge)
                    .map(|e| (e, basis.apply(e.coeff)[0]))
                    .filter(|(_, a)| *a != 0)
                    .collect::<Vec<_>>();
                let [(b, sb), (c, sc)] = active.as_slice() else {
                    continue;
                };
                if sb.abs() != 1 || sc.abs() != 1 {
                    continue;
                }
                let transfer = |e: &RoutedEdge, s: i16| {
                    let difference: Coeff = std::array::from_fn(|i| s * e.coeff[i] - r[i]);
                    lines
                        .iter()
                        .copied()
                        .filter(|f| f.mass == e.mass)
                        .find_map(|f| {
                            [-1, 1]
                                .into_iter()
                                .find(|&t| f.coeff.map(|x| t * x) == difference)
                                .map(|t| (f, t))
                        })
                };
                let (Some((x, sx)), Some((y, sy))) = (transfer(b, *sb), transfer(c, *sc)) else {
                    continue;
                };
                if x.slot == y.slot {
                    continue;
                }
                return Ok(Some(Self {
                    beam: None,
                    inner_and_outer_loops_in_native: basis,
                    inner: [
                        SignedLine::new(anchor, 1)?,
                        SignedLine::new(b, *sb)?,
                        SignedLine::new(c, *sc)?,
                    ],
                    transfers: [SignedLine::new(x, sx)?, SignedLine::new(y, sy)?],
                }));
            }
        }
        Ok(None)
    }

    /// Apply ∂r·r to an integrand whose numerator is homogeneous of the stated
    /// degree in r. Each term lowers a(r²)+a(Q²)+a(R²) by one. Iteration ends
    /// at a genuine pinch for every positive integer assignment to those
    /// slots. Dimensional poles remain symbolic throughout.
    pub fn step(&self, powers: &[i32], degree: i32) -> Result<TriangleIdentity, String> {
        let [r, b, c] = self.inner.each_ref().map(|e| e.slot);
        let [q, s] = self.transfers.each_ref().map(|e| e.slot);
        if degree < 0
            || [r, b, c, q, s]
                .iter()
                .any(|&i| powers.get(i).is_none_or(|&a| a <= 0))
        {
            return Err("full triangle rule requires nonnegative numerator degree and five positive indexed powers".into());
        }
        let mut terms = Vec::with_capacity(4);
        for (raised, lowered, sign) in [(b, r, 1), (b, q, -1), (c, r, 1), (c, s, -1)] {
            let mut next = powers.to_vec();
            next[raised] = next[raised]
                .checked_add(1)
                .ok_or("raised triangle power exceeds i32")?;
            next[lowered] -= 1;
            terms.push(Term {
                weight: sign * powers[raised],
                powers: next,
            });
        }
        Ok(TriangleIdentity {
            dimensional_offset: i64::from(degree)
                - 2 * i64::from(powers[r])
                - i64::from(powers[b])
                - i64::from(powers[c]),
            terms,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn signed_light_triangles_replay_stored_unit_and_dotted_recurrences() {
        #[derive(Deserialize)]
        struct Record {
            native_signed_triangle: TriangleRule,
            scalar_unit_identity: TriangleIdentity,
        }
        #[derive(Deserialize)]
        struct Evidence {
            graphs: Vec<Record>,
        }
        let data: Evidence =
            serde_json::from_str(include_str!("../../benchmarks/two-loop-triangle-rule.json"))
                .unwrap();
        assert_eq!(data.graphs.len(), 16);
        for row in data.graphs {
            let rule = row.native_signed_triangle;
            let r = rule.inner[0].coeff();
            for i in 0..2 {
                let transfer = rule.transfers[i].coeff();
                assert_eq!(
                    rule.inner[i + 1].coeff(),
                    std::array::from_fn(|j| r[j] + transfer[j])
                );
                assert_eq!(rule.inner[i + 1].mass, rule.transfers[i].mass);
            }
            assert_eq!(rule.step(&[1; 8], 0).unwrap(), row.scalar_unit_identity);
            let p = [1, 2, 3, 4, 3, 2, 1, 3];
            let degree = 3;
            let identity = rule.step(&p, degree).unwrap();
            let [a, b, c] = rule.inner.each_ref().map(|e| e.slot);
            assert_eq!(
                identity.dimensional_offset,
                i64::from(degree - 2 * p[a] - p[b] - p[c])
            );
            let [q, s] = rule.transfers.each_ref().map(|e| e.slot);
            for term in identity.terms {
                assert_eq!(
                    term.powers[a] + term.powers[q] + term.powers[s],
                    p[a] + p[q] + p[s] - 1
                );
            }
        }
    }
}
