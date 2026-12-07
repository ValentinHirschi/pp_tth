//! The invariant data of a scalar integral can coincide for distinct labelled
//! loop routings, e.g. when a difference of shifts is a lightlike beam.

use super::{Family, Mass, Propagator, RoutedGraph, Shift};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

/// Coefficients of mt², mH², s12, t13, t14, t23, t24, with
/// tij=(pi-pj)² and legs 3,4 denoting the outgoing top and antitop.
pub type Interval = [i32; 7];

/// Squared external momentum on p1²=p2²=0, pt²=ptbar²=mt², pH²=mH².
/// Eliminates 2pt·ptbar using pH=p1+p2-pt-ptbar.
pub fn square(shift: Shift) -> Interval {
    let [a, b, c, d] = shift.map(i32::from);
    let cd = c * d;
    [
        (c + d) * (a + b + c + d),
        cd,
        a * b - cd,
        -a * c - cd,
        -a * d - cd,
        -b * c - cd,
        -b * d - cd,
    ]
}

/// The Feynman-parameter polynomial for a scalar corner integral is fixed by
/// its internal mass squares and all squared differences (ri-rj)², up to a
/// permutation of propagators. These exact keys require no kinematic sample.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub struct ScalarSector {
    pub masses: Vec<Mass>,
    /// Row-major upper triangle (i < j).
    pub intervals: Vec<Interval>,
}

/// Reductions of unit-power scalar corners to A(m²) = ∫dk/(k²-m²+i0).
/// The common integration measure cancels in the following identities.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ElementaryCorner {
    Zero,
    Tadpole(Mass),
    /// At s=0, B(0;a,b) = (A(a)-A(b))/(a-b). For a=b≠0 the
    /// limit gives (d/2-1) A(a)/a. Here a and b are mass squares.
    ZeroInvariantBubble([Mass; 2]),
    /// B(a;0,a) = (d/2-1) A(a)/((d-3)a), for a nonzero mass square.
    OnShellBubble(Mass),
}

fn permutations(values: &mut [usize], first: usize, visit: &mut impl FnMut(&[usize])) {
    if first == values.len() {
        visit(values);
        return;
    }
    for other in first..values.len() {
        values.swap(first, other);
        permutations(values, first + 1, visit);
        values.swap(first, other);
    }
}

impl ScalarSector {
    pub fn from_family(family: &Family) -> Self {
        Self::with_slots(family).0
    }

    /// The returned permutation maps scalar-sector slots to original family
    /// slots. Dotted integrals must carry their powers through this map.
    pub fn with_slots(family: &Family) -> (Self, Vec<usize>) {
        let props = &family.propagators;
        let n = props.len();
        let mut pairs = vec![vec![[0; 7]; n]; n];
        for (i, p) in props.iter().enumerate() {
            for (j, q) in props.iter().enumerate().skip(i + 1) {
                pairs[i][j] = square(std::array::from_fn(|k| p.shift[k] - q.shift[k]));
                pairs[j][i] = pairs[i][j];
            }
        }
        let mut order = (0..n).collect::<Vec<_>>();
        let mut best: Option<(Self, Vec<usize>)> = None;
        permutations(&mut order, 0, &mut |perm| {
            let masses = perm.iter().map(|i| props[*i].mass).collect::<Vec<_>>();
            if best
                .as_ref()
                .is_some_and(|(previous, _)| masses > previous.masses)
            {
                return;
            }
            let mut intervals = Vec::with_capacity(n.saturating_sub(1) * n / 2);
            for (k, i) in perm.iter().enumerate() {
                for j in &perm[k + 1..] {
                    intervals.push(pairs[*i][*j]);
                }
            }
            let candidate = Self { masses, intervals };
            if best
                .as_ref()
                .is_none_or(|(previous, _)| candidate < *previous)
            {
                best = Some((candidate, perm.to_vec()));
            }
        });
        best.expect("the empty set has one permutation")
    }

    /// Including the empty pinch: no mass and no nonzero squared interval.
    pub fn is_scaleless(&self) -> bool {
        self.masses.iter().all(|m| *m == Mass::Zero) && self.intervals.iter().all(|s| *s == [0; 7])
    }

    /// Classify elementary sectors using the one-parameter bubble integral.
    pub fn elementary_corner(&self) -> Option<ElementaryCorner> {
        if self.is_scaleless() {
            return Some(ElementaryCorner::Zero);
        }
        match self.masses.as_slice() {
            [mass] => Some(ElementaryCorner::Tadpole(*mass)),
            [a, b] if self.intervals.as_slice() == [[0; 7]] => {
                Some(ElementaryCorner::ZeroInvariantBubble([*a, *b]))
            }
            [Mass::Zero, mass] => {
                let mut invariant = [0; 7];
                match mass {
                    Mass::Top => invariant[0] = 1,
                    Mass::Higgs => invariant[1] = 1,
                    Mass::Zero => return None,
                }
                (self.intervals.as_slice() == [invariant])
                    .then_some(ElementaryCorner::OnShellBubble(*mass))
            }
            _ => None,
        }
    }
}

impl Family {
    /// All distinct routed sectors including the full and empty sectors.
    pub fn pinches(&self) -> BTreeSet<Self> {
        // Extend a subset of the original slots, before rerouting the subset.
        let mut sets: Vec<Vec<Propagator>> = vec![Vec::new()];
        for p in &self.propagators {
            let n = sets.len();
            for i in 0..n {
                let mut added = sets[i].clone();
                added.push(*p);
                sets.push(added);
            }
        }
        sets.iter().map(|s| Self::canonicalize(s).0).collect()
    }
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct SectorCensus {
    /// Keys count distinct loop-dependent denominators.
    pub diagram_families: BTreeMap<usize, usize>,
    pub routed_pinches: BTreeMap<usize, usize>,
    pub scalar_pinches: BTreeMap<usize, usize>,
    pub scaleless_scalar_pinches: BTreeMap<usize, usize>,
    pub bubbles_reduced_to_tadpoles: usize,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SectorRecord {
    pub family: Family,
    pub diagram_names: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Inventory {
    pub diagram_count: usize,
    pub diagram_families: Vec<SectorRecord>,
    pub census: SectorCensus,
}

fn size_counts(sizes: impl Iterator<Item = usize>) -> BTreeMap<usize, usize> {
    let mut counts = BTreeMap::new();
    for size in sizes {
        *counts.entry(size).or_default() += 1;
    }
    counts
}

impl Inventory {
    pub fn from_graphs(graphs: &[RoutedGraph]) -> Self {
        let mut families: BTreeMap<Family, Vec<String>> = BTreeMap::new();
        for g in graphs {
            families
                .entry(g.family.clone())
                .or_default()
                .push(g.name.clone());
        }
        let diagram_families = families
            .into_iter()
            .map(|(family, diagram_names)| SectorRecord {
                family,
                diagram_names,
            })
            .collect();
        let mut inventory = Self {
            diagram_count: graphs.len(),
            diagram_families,
            census: SectorCensus::default(),
        };
        let originals = inventory.originals();
        let pinches = inventory.pinches();
        let scalars: BTreeSet<_> = pinches.iter().map(ScalarSector::from_family).collect();
        inventory.census = inventory_counts(&originals, &pinches, &scalars);
        inventory
    }

    pub fn originals(&self) -> BTreeSet<Family> {
        self.diagram_families
            .iter()
            .map(|f| f.family.clone())
            .collect()
    }

    pub fn pinches(&self) -> BTreeSet<Family> {
        self.diagram_families
            .iter()
            .flat_map(|f| f.family.pinches())
            .collect()
    }

    /// Count each cross-channel overlap *after* the specified equivalence.
    pub fn shared(&self, other: &Self) -> SectorCensus {
        let a = self.originals();
        let b = other.originals();
        let originals = a.intersection(&b).cloned().collect();
        let a = self.pinches();
        let b = other.pinches();
        let pinches = a.intersection(&b).cloned().collect();
        let a: BTreeSet<_> = a.iter().map(ScalarSector::from_family).collect();
        let b: BTreeSet<_> = b.iter().map(ScalarSector::from_family).collect();
        let scalars = a.intersection(&b).cloned().collect();
        inventory_counts(&originals, &pinches, &scalars)
    }
}

fn inventory_counts(
    originals: &BTreeSet<Family>,
    pinches: &BTreeSet<Family>,
    scalars: &BTreeSet<ScalarSector>,
) -> SectorCensus {
    SectorCensus {
        diagram_families: size_counts(originals.iter().map(|f| f.propagators.len())),
        routed_pinches: size_counts(pinches.iter().map(|f| f.propagators.len())),
        scalar_pinches: size_counts(scalars.iter().map(|s| s.masses.len())),
        bubbles_reduced_to_tadpoles: scalars
            .iter()
            .filter(|s| {
                matches!(
                    s.elementary_corner(),
                    Some(
                        ElementaryCorner::ZeroInvariantBubble(_)
                            | ElementaryCorner::OnShellBubble(_)
                    )
                )
            })
            .count(),
        scaleless_scalar_pinches: size_counts(
            scalars
                .iter()
                .filter(|s| s.is_scaleless())
                .map(|s| s.masses.len()),
        ),
    }
}
