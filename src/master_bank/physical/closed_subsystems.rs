//! Dependency-closed parts of the ordered differential equation. The same
//! anchor vector can feed each block; each exact prepared kernel persists
//! independently when a large chart must be built in bounded worker slots.
use super::super::*;
use std::collections::BTreeSet;

#[path = "closed_crossings.rs"]
mod closed_crossings;

fn maximal_closures(dependencies: &[BTreeSet<usize>]) -> Vec<Vec<usize>> {
    let mut closures = Vec::new();
    for root in 0..dependencies.len() {
        let mut found = BTreeSet::new();
        let mut pending = vec![root];
        while let Some(i) = pending.pop() {
            if found.insert(i) {
                pending.extend(dependencies[i].iter().copied());
            }
        }
        closures.push(found);
    }
    closures.sort_by(|a, b| b.len().cmp(&a.len()).then_with(|| a.cmp(b)));
    let mut maximal: Vec<BTreeSet<usize>> = Vec::new();
    for set in closures {
        if !maximal.iter().any(|larger| set.is_subset(larger)) {
            maximal.push(set);
        }
    }
    maximal.sort_by(|a, b| a.len().cmp(&b.len()).then_with(|| a.cmp(b)));
    maximal
        .into_iter()
        .map(|s| s.into_iter().collect())
        .collect()
}

impl PhysicalConnection {
    /// Restrict the exact equation to each maximal derivative closure. Every
    /// global scalar occurs in at least one block. Returned indices select
    /// the corresponding entries of the single original anchor vector.
    /// Overlapping subtopologies can be compared after separate transports.
    pub fn closed_subsystems(&self, catalog: &SectorCatalog) -> Result<Vec<(Vec<usize>, Self)>> {
        self.select_closed_subsystems(catalog, None)
    }

    /// Select only maximal closures containing a specified global master.
    /// This can prepare an individual pentagon in a separately bounded job.
    pub fn select_closed_subsystems(
        &self,
        catalog: &SectorCatalog,
        required: Option<usize>,
    ) -> Result<Vec<(Vec<usize>, Self)>> {
        let n = self.masters.len();
        if required.is_some_and(|i| i >= n) {
            return Err(Error::InvalidInput(
                "selected scalar column is outside the physical basis".into(),
            ));
        }
        let mut dependencies = vec![BTreeSet::new(); n];
        for matrix in self.system.derivatives.values() {
            for (links, row) in dependencies.iter_mut().zip(matrix) {
                links.extend(
                    row.iter()
                        .enumerate()
                        .filter_map(|(i, v)| (!v.is_zero()).then_some(i)),
                );
            }
        }
        let mut blocks = Vec::new();
        for keys in maximal_closures(&dependencies) {
            if required.is_some_and(|column| keys.binary_search(&column).is_err()) {
                continue;
            }
            let start = Instant::now();
            let masters = keys
                .iter()
                .map(|&i| self.masters[i].clone())
                .collect::<Vec<_>>();
            let source_plan = BoundaryPlan::new(catalog, &masters).map_err(Error::InvalidInput)?;
            let derivatives = self
                .system
                .derivatives
                .iter()
                .map(|(&parameter, matrix)| {
                    let part = keys
                        .iter()
                        .map(|&r| keys.iter().map(|&c| matrix[r][c].clone()).collect())
                        .collect();
                    (parameter, part)
                })
                .collect();
            let cached_equation_digest = self.cached_equation_digest.map(|parent| {
                let mut h = blake3::Hasher::new();
                h.update(b"ttH closed derivative submatrix v1\0");
                h.update(parent.as_bytes());
                for &i in &keys {
                    h.update(&(i as u64).to_le_bytes());
                }
                h.finalize()
            });
            let block = Self {
                masters,
                anchor: self.anchor.clone(),
                directions: self.directions.clone(),
                higgs_mass_directions: self.higgs_mass_directions.clone(),
                epsilon_shear: keys.iter().map(|&i| self.epsilon_shear[i]).collect(),
                construction: start.elapsed(),
                scalar_geometry: Duration::ZERO,
                scalar_derivatives: Duration::ZERO,
                restored_derivative_rows: 0,
                restored_projected_system: self.restored_projected_system,
                cumulative_raw_derivatives: Duration::ZERO,
                source_plan,
                cache_directory: self.cache_directory.clone(),
                cached_equation_digest,
                system: AlgebraicKinematicSystem {
                    epsilon: self.system.epsilon,
                    derivatives,
                    roots: self.system.roots.clone(),
                },
                parameters: self.parameters.clone(),
                parameter_origins: self.parameter_origins.clone(),
            };
            blocks.push((keys, block));
        }
        Ok(blocks)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn closures_preserve_cycles_and_shared_downward_rows() {
        let rows = [vec![0], vec![0, 2], vec![1], vec![0], vec![3], vec![2, 3]];
        let links = rows.map(|r| r.into_iter().collect());
        assert_eq!(
            maximal_closures(&links),
            vec![vec![0, 3, 4], vec![0, 1, 2, 3, 5]]
        );
    }
}
