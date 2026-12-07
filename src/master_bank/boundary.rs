//! Pack shared scalar source values into native auxiliary-mass solves. Each
//! requested scalar occurs in one solve, even if many graphs use its pinch.

use super::{CommonBank, SectorCatalog};
use crate::families::{Family, Mass, ScalarSector};
use std::collections::{BTreeMap, BTreeSet};
use std::time::{Duration, Instant};
use symbolica::prelude::*;
use symbolica_amflow::{
    Error, FlowOptions, Integral, IntegralFamily, KinematicPoint, LaurentExpansion, Prescription,
    Propagator, RecursionMode, Result, RunContext, RustRedBackend, solve_integral_projections,
};

#[derive(Clone)]
pub struct BoundaryFamily {
    /// Physical global scalar key of the parent corner.
    pub parent: ScalarSector,
    /// Global master column and 0/1 indices in the parent's scalar key order.
    pub targets: Vec<(usize, Vec<i16>)>,
}

pub struct BoundaryPlan {
    pub groups: Vec<BoundaryFamily>,
    master_count: usize,
}

#[derive(Debug)]
pub struct BoundaryMeasurement {
    pub parent: ScalarSector,
    pub master_count: usize,
    pub wall: Duration,
}

pub struct BankBoundary {
    pub ordered: Vec<LaurentExpansion>,
    pub groups: Vec<BoundaryMeasurement>,
    pub wall: Duration,
}

impl BoundaryPlan {
    pub fn new(
        catalog: &SectorCatalog,
        keys: &[ScalarSector],
    ) -> std::result::Result<Self, String> {
        let wanted: BTreeMap<_, _> = keys
            .iter()
            .cloned()
            .enumerate()
            .map(|(i, k)| (k, i))
            .collect();
        if wanted.len() != keys.len() {
            return Err("duplicate master key in source order".into());
        }
        let mut candidates = Vec::new();
        for key in keys {
            let id = *catalog.index.get(key).ok_or("missing AMF parent sector")?;
            let props = &catalog.sectors[id].propagators;
            let mut subtargets = BTreeMap::new();
            for mask in 1..(1usize << props.len()) {
                let slots: Vec<_> = (0..props.len()).filter(|&i| mask & (1 << i) != 0).collect();
                let sub = Family {
                    propagators: slots.iter().map(|&i| props[i]).collect(),
                };
                if let Some(&c) = wanted.get(&ScalarSector::from_family(&sub)) {
                    let powers = (0..props.len())
                        .map(|i| i16::from(mask & (1 << i) != 0))
                        .collect::<Vec<_>>();
                    subtargets.entry(c).or_insert(powers);
                }
            }
            candidates.push((key.clone(), subtargets));
        }
        let mut pending: BTreeSet<_> = (0..keys.len()).collect();
        let mut groups = Vec::new();
        while !pending.is_empty() {
            // Prefer the smallest parent when two families cover the same
            // number of still missing masters.
            let best = candidates
                .iter()
                .enumerate()
                .max_by_key(|(_, (key, subs))| {
                    (
                        subs.keys().filter(|i| pending.contains(i)).count(),
                        std::cmp::Reverse(key.masses.len()),
                    )
                })
                .map(|(i, _)| i)
                .ok_or("no AMF family covers the remaining masters")?;
            let (parent, targets) = candidates.swap_remove(best);
            let targets: Vec<_> = targets
                .into_iter()
                .filter(|(i, _)| pending.remove(i))
                .collect();
            if targets.is_empty() {
                return Err("AMF family cover stalled".into());
            }
            groups.push(BoundaryFamily { parent, targets });
        }
        groups.sort_by_key(|g| (g.parent.masses.len(), g.targets.len()));
        Ok(Self {
            groups,
            master_count: keys.len(),
        })
    }

    /// Solve the native +i0 AMF boundary, retaining the same global ordering
    /// for all subsequent helicities and all physical transports.
    pub fn solve(
        &self,
        h: &Rational,
        x: &[Rational; 5],
        last: i32,
        options: &FlowOptions,
        ctx: &RunContext,
    ) -> Result<BankBoundary> {
        if options.dimension != 4
            || options.recursion != RecursionMode::Amf
            || options.prescription != Prescription::PlusI0
        {
            return Err(Error::InvalidInput(
                "the physical bank source requires native AMF, D=4−2ε and +i0".into(),
            ));
        }
        let start = Instant::now();
        let inv = [
            Rational::from(1),
            h.clone(),
            x[0].clone(),
            x[1].clone(),
            x[2].clone(),
            x[3].clone(),
            x[4].clone(),
        ];
        let mut data: Vec<Option<LaurentExpansion>> =
            (0..self.master_count).map(|_| None).collect();
        let mut groups = Vec::new();
        for (group_id, group) in self.groups.iter().enumerate() {
            ctx.emit(symbolica_amflow::Progress::Stage {
                name: format!(
                    "ttH native AMF group {}/{}: {}-line parent, {} shared columns",
                    group_id + 1,
                    self.groups.len(),
                    group.parent.masses.len(),
                    group.targets.len()
                ),
            })?;
            let family = numeric_family(&group.parent, &inv, group_id)?;
            let rows: Vec<_> = group
                .targets
                .iter()
                .map(|(_, a)| BTreeMap::from([(Integral(a.clone()), Atom::one())]))
                .collect();
            let group_start = Instant::now();
            // Native projections checkpoint each completed finite-ε solve.
            // An identity row preserves every target and fixes its output slot.
            let ordered = solve_integral_projections(
                &[(family, rows)],
                &KinematicPoint::default(),
                last,
                options,
                &RustRedBackend::default(),
                ctx,
            )?;
            if ordered.len() != group.targets.len() {
                return Err(Error::IncompleteReduction(
                    "missing grouped AMF targets".into(),
                ));
            }
            groups.push(BoundaryMeasurement {
                parent: group.parent.clone(),
                master_count: group.targets.len(),
                wall: group_start.elapsed(),
            });
            for ((c, _), series) in group.targets.iter().zip(ordered) {
                data[*c] = Some(series);
            }
        }
        let ordered = data
            .into_iter()
            .collect::<Option<Vec<_>>>()
            .ok_or_else(|| {
                Error::IncompleteReduction("unfilled global AMF source column".into())
            })?;
        Ok(BankBoundary {
            ordered,
            groups,
            wall: start.elapsed(),
        })
    }
}

fn numeric_family(key: &ScalarSector, values: &[Rational; 7], id: usize) -> Result<IntegralFamily> {
    let n = key.masses.len();
    if n == 0 {
        return Err(Error::InvalidInput(
            "the empty sector has no boundary".into(),
        ));
    }
    let mut distance = vec![vec![Rational::from(0); n]; n];
    let mut k = 0;
    for i in 0..n {
        for j in i + 1..n {
            let s = key.intervals[k]
                .iter()
                .zip(values)
                .filter(|(w, _)| **w != 0)
                .fold(Rational::from(0), |a, (&w, v)| {
                    a + v * &Rational::from(i64::from(w))
                });
            distance[i][j] = s.clone();
            distance[j][i] = s;
            k += 1;
        }
    }
    // qi=ri−r0. An n-line corner has n−1 local external vectors.
    let gram: Vec<Vec<Atom>> = (1..n)
        .map(|i| {
            (1..n)
                .map(|j| {
                    Atom::num(
                        (&distance[0][i] + &distance[0][j] - &distance[i][j]) / Rational::from(2),
                    )
                })
                .collect()
        })
        .collect();
    let propagators = key
        .masses
        .iter()
        .enumerate()
        .map(|(i, mass)| {
            let coefficients: Vec<_> = (1..n).map(|j| i64::from(i == j)).collect();
            let mass_squared = match mass {
                Mass::Zero => Atom::new(),
                Mass::Top => Atom::one(),
                Mass::Higgs => Atom::num(values[1].clone()),
            };
            Propagator::quadratic(&[1], &coefficients, mass_squared, &gram)
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(IntegralFamily {
        name: format!("pp_tth_scalar_source_{id}"),
        loops: vec!["k".into()],
        external: (1..n).map(|i| format!("q{i}")).collect(),
        external_gram: gram,
        propagators,
        physical_propagators: n,
        epsilon: symbol!("pp_tth::bank_epsilon"),
        dimension: 4,
    })
}

impl<F: symbolica::domains::Field> CommonBank<'_, F> {
    pub fn boundary_plan(&self) -> std::result::Result<BoundaryPlan, String> {
        let keys = self.masters().cloned().collect::<Vec<_>>();
        BoundaryPlan::new(self.catalog(), &keys)
    }
}
