//! Store the final projected, epsilon-sheared equations. The exact row
//! checkpoints serve partial jobs; a completed chart can skip elimination
//! and read these expressions directly on the next process start.
use super::*;
use serde::{Deserialize, Serialize};
use std::io::Write;

#[derive(Serialize, Deserialize)]
struct Chart {
    identity: String,
    masters: Vec<ScalarSector>,
    shear: Vec<i32>,
    local_rows: usize,
    cumulative_raw_seconds: f64,
    // Parameter, row, (column, canonical expression).
    equations: Vec<Vec<Vec<(usize, String)>>>,
}

pub(super) struct SavedChart {
    pub masters: Vec<ScalarSector>,
    pub shear: Vec<i32>,
    pub local_rows: usize,
    pub cumulative: Duration,
    pub system: AlgebraicKinematicSystem,
}

pub(super) struct ChartCache {
    path: PathBuf,
    identity: String,
}

impl ChartCache {
    pub fn new(
        root: &Path,
        catalog: &SectorCatalog,
        x: &[Poly; 7],
        directions: &[[Rational; 5]],
    ) -> Result<Self> {
        let metadata = serde_json::to_vec(&(
            catalog.sector_keys().collect::<Vec<_>>(),
            x.iter()
                .map(|v| v.to_expression().to_canonical_string())
                .collect::<Vec<_>>(),
            directions
                .iter()
                .map(|r| r.clone().map(|v| v.to_string()))
                .collect::<Vec<_>>(),
        ))
        .map_err(|e| Error::Cache(e.to_string()))?;
        let mut h = blake3::Hasher::new();
        for part in [
            b"ttH projected physical chart v1".as_slice(),
            include_bytes!("../../master_bank.rs").as_slice(),
            include_bytes!("../algebra.rs").as_slice(),
            include_bytes!("../generic.rs").as_slice(),
            include_bytes!("../reduction.rs").as_slice(),
            include_bytes!("../connection.rs").as_slice(),
            include_bytes!("../symmetries.rs").as_slice(),
            include_bytes!("../physical.rs").as_slice(),
            metadata.as_slice(),
        ] {
            h.update(part);
        }
        let identity = h.finalize().to_hex().to_string();
        let path = root
            .join("physical-charts")
            .join(format!("{identity}.chart"));
        Ok(Self { path, identity })
    }

    pub fn read(&self, epsilon: Symbol, variables: &[Symbol]) -> Result<Option<SavedChart>> {
        let bytes = match std::fs::read(&self.path) {
            Ok(v) => v,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
            Err(e) => return Err(e.into()),
        };
        if bytes.len() < 33
            || bytes[32] != b'\n'
            || &bytes[..32] != blake3::hash(&bytes[33..]).as_bytes()
        {
            return Err(Error::Cache(
                "invalid projected physical DE payload digest".into(),
            ));
        }
        let chart: Chart =
            serde_json::from_slice(&bytes[33..]).map_err(|e| Error::Cache(e.to_string()))?;
        let n = chart.masters.len();
        if chart.identity != self.identity
            || chart.shear.len() != n
            || n == 0
            || chart.equations.len() != variables.len()
            || chart.local_rows < n
            || !chart.cumulative_raw_seconds.is_finite()
            || chart.cumulative_raw_seconds < 0.
        {
            return Err(Error::Cache(
                "invalid projected physical DE dimensions or chart identity".into(),
            ));
        }
        let mut derivatives = BTreeMap::new();
        for (&z, rows) in variables.iter().zip(chart.equations) {
            if rows.len() != n {
                return Err(Error::Cache(
                    "wrong number of projected derivative rows".into(),
                ));
            }
            let mut m = vec![vec![Atom::zero(); n]; n];
            for (i, r) in rows.into_iter().enumerate() {
                for (j, expr) in r {
                    if j >= n || !m[i][j].is_zero() {
                        return Err(Error::Cache("invalid projected derivative column".into()));
                    }
                    m[i][j] =
                        Atom::parse(expr, "pp_tth", Default::default()).map_err(Error::Cache)?;
                }
            }
            derivatives.insert(z, m);
        }
        Ok(Some(SavedChart {
            masters: chart.masters,
            shear: chart.shear,
            local_rows: chart.local_rows,
            cumulative: Duration::from_secs_f64(chart.cumulative_raw_seconds),
            system: AlgebraicKinematicSystem {
                epsilon,
                derivatives,
                roots: vec![],
            },
        }))
    }

    pub fn write(&self, connection: &PhysicalConnection, local_rows: usize) -> Result<()> {
        let equations = connection
            .parameters
            .iter()
            .map(|p| {
                connection.system.derivatives[p]
                    .iter()
                    .map(|row| {
                        row.iter()
                            .enumerate()
                            .filter_map(|(j, a)| {
                                (!a.is_zero()).then(|| (j, a.to_canonical_string()))
                            })
                            .collect()
                    })
                    .collect()
            })
            .collect();
        let chart = Chart {
            identity: self.identity.clone(),
            masters: connection.masters.clone(),
            shear: connection.epsilon_shear.clone(),
            local_rows,
            cumulative_raw_seconds: connection.cumulative_raw_derivatives.as_secs_f64(),
            equations,
        };
        let payload = serde_json::to_vec(&chart).map_err(|e| Error::Cache(e.to_string()))?;
        std::fs::create_dir_all(self.path.parent().unwrap())?;
        super::super::row_cache::atomic_write(&self.path, |f| {
            f.write_all(blake3::hash(&payload).as_bytes())?;
            f.write_all(b"\n")?;
            f.write_all(&payload)?;
            Ok(())
        })
    }
}
