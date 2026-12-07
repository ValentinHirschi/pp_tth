//! Identities between different unit-corner sectors. The two equal boxes are
//! related by a nonlinear Feynman-parameter substitution. The three other
//! relations contain triangles with kinematics-dependent weights.
//! Source: Buccioni et al., arXiv:2312.10015, Eqs. (5.4)–(5.5) and Table 1.

use super::algebra::{add_scaled, eliminate, linear};
use super::{Expansion, ScalarBank, SectorCatalog};
use crate::families::{Family, Interval, Mass, Propagator, ScalarSector};
use crate::numerator::Coordinate;
use std::collections::BTreeMap;
use symbolica::domains::Field;

fn key(c_family: bool, beam_cross: bool, top_cross: bool, selection: &[usize]) -> ScalarSector {
    // All incoming in the paper: p3=-pt, p4=-ptbar, p5=-pH.
    let (q2, q3, m3) = if c_family {
        ([1, 0, 0, 0], [1, 1, 0, 0], Mass::Top)
    } else {
        ([0, 1, 0, 0], [0, 1, 0, -1], Mass::Zero)
    };
    let all = [
        ([0; 4], Mass::Top),
        (q2, Mass::Top),
        (q3, m3),
        ([1, 1, 0, -1], Mass::Zero),
        ([1, 1, -1, -1], Mass::Top),
    ];
    let propagators = selection
        .iter()
        .map(|&i| {
            let (mut shift, mass) = all[i];
            if beam_cross {
                shift.swap(0, 1);
            }
            if top_cross {
                shift.swap(2, 3);
            }
            Propagator { shift, mass }
        })
        .collect();
    ScalarSector::from_family(&Family { propagators })
}

pub(super) fn relations() -> Vec<Vec<(ScalarSector, Interval)>> {
    let mut rows = Vec::new();
    for top_cross in [false, true] {
        let b = |beam, slots: &[usize]| key(false, beam, top_cross, slots);
        let box_slots = [0, 1, 2, 3];
        let one = [1, 0, 0, 0, 0, 0, 0];
        rows.push(vec![
            (b(false, &box_slots), one),
            (b(true, &box_slots), one.map(|x| -x)),
        ]);
        let mut w = [1, 0, -1, 0, 0, 0, -1];
        let mut v = [-1, 0, 0, 0, 0, 0, 1];
        let mut u = [-1, 0, 1, 0, 1, 0, 0];
        let mut t = [1, 0, 0, 0, -1, 0, 0];
        if top_cross {
            for c in [&mut w, &mut v, &mut u, &mut t] {
                c.swap(3, 4);
                c.swap(5, 6);
            }
        }
        rows.push(vec![
            (b(false, &[0, 1, 3]), w),
            (b(false, &[0, 1, 2]), v),
            (b(true, &[0, 1, 3]), u),
            (b(true, &[0, 1, 2]), t),
        ]);
    }
    rows.push(vec![
        (key(false, false, false, &[0, 1, 4]), [-2, 0, 1, 0, 0, 1, 1]),
        (
            key(false, true, false, &[0, 1, 4]),
            [2, 0, -1, -1, -1, 0, 0],
        ),
        (key(true, false, false, &[1, 2, 4]), [2, 0, 0, 0, 0, -1, -1]),
        (key(true, true, false, &[1, 2, 4]), [-2, 0, 0, 1, 1, 0, 0]),
    ]);
    rows
}

/// Independent physical master basis including all complete, applicable
/// inter-family relations. It can also be built for a single family.
pub struct CommonBank<'a, F: Field> {
    local: ScalarBank<'a, F>,
    kept: Vec<usize>,
    projection: Vec<Expansion<F::Element>>,
    relations: Vec<Vec<(usize, Interval)>>,
}

impl<'a, F: Field> CommonBank<'a, F> {
    pub fn new(
        catalog: &'a SectorCatalog,
        field: F,
        invariants: [F::Element; 7],
        dimension: F::Element,
    ) -> Result<Self, String> {
        Self::from_local(ScalarBank::new(catalog, field, invariants, dimension)?)
    }

    pub fn from_local(local: ScalarBank<'a, F>) -> Result<Self, String> {
        let f = &local.field;
        let key_to_column: BTreeMap<_, _> = local
            .masters()
            .cloned()
            .enumerate()
            .map(|(i, k)| (k, i))
            .collect();
        let n = key_to_column.len();
        let mut retained = Vec::new();
        let mut block = Vec::new();
        for relation in relations() {
            // A proper subset of the gg catalogue only carries the relations
            // for which *all* participating masters occur in that subset.
            let Some(ordered) = relation
                .into_iter()
                .map(|(k, c)| key_to_column.get(&k).map(|&i| (i, c)))
                .collect::<Option<Vec<_>>>()
            else {
                continue;
            };
            let mut coeffs = vec![f.zero(); n];
            for &(i, c) in &ordered {
                f.add_assign(&mut coeffs[i], linear(f, c, &local.invariants));
            }
            block.push(coeffs);
            retained.push(ordered);
        }
        let pivots = eliminate(f, &mut block, n);
        if pivots.len() != retained.len() {
            return Err("dependent or singular inter-family identity at this point".into());
        }
        let kept: Vec<_> = (0..n).filter(|i| !pivots.contains(i)).collect();
        let mut projection = vec![Expansion::new(); n];
        for (c, &i) in kept.iter().enumerate() {
            projection[i].insert(c, f.one());
        }
        for (r, &i) in pivots.iter().enumerate() {
            for (c, &j) in kept.iter().enumerate() {
                if !f.is_zero(&block[r][j]) {
                    projection[i].insert(c, f.neg(&block[r][j]));
                }
            }
        }
        Ok(Self {
            local,
            kept,
            projection,
            relations: retained,
        })
    }

    pub fn masters(&self) -> impl Iterator<Item = &ScalarSector> {
        self.kept
            .iter()
            .map(|&i| &self.local.catalog.sectors[self.local.masters[i]].key)
    }
    pub(super) fn catalog(&self) -> &SectorCatalog {
        self.local.catalog
    }
    pub fn local_rank(&self) -> usize {
        self.local.masters.len()
    }
    pub fn relation_count(&self) -> usize {
        self.relations.len()
    }

    fn project(&self, row: &Expansion<F::Element>) -> Expansion<F::Element> {
        let mut result = Expansion::new();
        for (&i, v) in row {
            add_scaled(&self.local.field, &mut result, &self.projection[i], v);
        }
        result.retain(|_, v| !self.local.field.is_zero(v));
        result
    }

    /// Express a scalar corner from another channel in this physical basis.
    /// This permits a gluon-channel source to serve all quark-channel graphs.
    pub fn reduce_corner(&mut self, key: &ScalarSector) -> Result<Expansion<F::Element>, String> {
        let id = *self
            .local
            .catalog
            .index
            .get(key)
            .ok_or("scalar corner absent from this physical catalogue")?;
        let row = self.local.reduce_id(0, id, vec![1; key.masses.len()])?;
        Ok(self.project(&row))
    }

    pub fn reduce(&mut self, f: &Family, powers: &[u16]) -> Result<Expansion<F::Element>, String> {
        let row = self.local.reduce(f, powers)?;
        Ok(self.project(&row))
    }
    pub fn reduce_target(
        &mut self,
        f: &Family,
        c: &[Coordinate; 5],
        powers: &[i16],
    ) -> Result<Expansion<F::Element>, String> {
        let row = self.local.reduce_target(f, c, powers)?;
        Ok(self.project(&row))
    }

    /// Build all five matrices and differentiate every inter-family relation
    /// against the independently constructed local DE to verify its derivative.
    pub fn connection(&mut self) -> Result<[Vec<Expansion<F::Element>>; 5], String> {
        let matrices = self.local.connection()?;
        let f = &self.local.field;
        for (axis, m) in matrices.iter().enumerate() {
            for (index, relation) in self.relations.iter().enumerate() {
                let mut deriv = Expansion::new();
                for &(i, c) in relation {
                    let dc = f.nth(c[axis + 2].into());
                    f.add_assign(deriv.entry(i).or_insert_with(|| f.zero()), dc);
                    add_scaled(f, &mut deriv, &m[i], &linear(f, c, &self.local.invariants));
                }
                if !self.project(&deriv).is_empty() {
                    return Err(format!(
                        "nonzero derivative of physical identity {index} in coordinate {axis}"
                    ));
                }
            }
        }
        Ok(matrices.map(|rows| self.kept.iter().map(|&i| self.project(&rows[i])).collect()))
    }
}
