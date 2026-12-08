//! Store the final projected, epsilon-sheared equations. The exact row
//! checkpoints serve partial jobs; a completed chart can skip elimination
//! and read these expressions directly on the next process start.
use super::*;
use serde::{Deserialize, Serialize};
use std::borrow::Cow;
use std::io::Write;
#[path = "closed_subsystems.rs"]
mod closed_subsystems;

#[derive(Serialize, Deserialize)]
struct Chart<S> {
    identity: String,
    masters: Vec<ScalarSector>,
    shear: Vec<i32>,
    local_rows: usize,
    cumulative_raw_seconds: f64,
    // Parameter, row, (column, canonical expression).
    equations: Vec<Vec<Vec<(usize, S)>>>,
}

/// Canonical expressions normally contain plain UTF-8, so the large chart
/// can be parsed directly from its verified file buffers. Escaped JSON from
/// an older writer also remains readable.
#[derive(Deserialize)]
#[serde(transparent)]
struct ReadExpression<'a>(#[serde(borrow)] Cow<'a, str>);

impl AsRef<str> for ReadExpression<'_> {
    fn as_ref(&self) -> &str {
        &self.0
    }
}

pub(super) struct SavedChart {
    pub equation_digest: blake3::Hash,
    pub masters: Vec<ScalarSector>,
    pub shear: Vec<i32>,
    pub local_rows: usize,
    pub cumulative: Duration,
    pub system: AlgebraicKinematicSystem,
}

// The ordered canonical expressions bind the exact connection. Performance
// measurements in the surrounding checkpoint may differ between preparations.
fn equation_digest<S: AsRef<str>>(equations: &[Vec<Vec<(usize, S)>>]) -> blake3::Hash {
    let mut hash = blake3::Hasher::new();
    hash.update(b"ttH ordered projected equations v1\0");
    hash.update(&(equations.len() as u64).to_le_bytes());
    for matrix in equations {
        hash.update(&(matrix.len() as u64).to_le_bytes());
        for row in matrix {
            hash.update(&(row.len() as u64).to_le_bytes());
            for (column, expression) in row {
                let expression = expression.as_ref();
                hash.update(&(*column as u64).to_le_bytes());
                hash.update(&(expression.len() as u64).to_le_bytes());
                hash.update(expression.as_bytes());
            }
        }
    }
    hash.finalize()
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
        if !x[1].numerator.is_constant() || !x[1].denominator.is_constant() {
            h.update(b"mass-varying Cayley direction v1");
            h.update(include_bytes!("../row_cache/pentagon.rs"));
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
        let chart: Chart<ReadExpression<'_>> =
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
        let equation_digest = equation_digest(&chart.equations);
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
                    m[i][j] = Atom::parse(expr.as_ref(), "pp_tth", Default::default())
                        .map_err(Error::Cache)?;
                }
            }
            derivatives.insert(z, m);
        }
        Ok(Some(SavedChart {
            equation_digest,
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

    pub fn write(
        &self,
        connection: &PhysicalConnection,
        local_rows: usize,
    ) -> Result<blake3::Hash> {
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
        let equation_digest = equation_digest(&chart.equations);
        let payload = serde_json::to_vec(&chart).map_err(|e| Error::Cache(e.to_string()))?;
        std::fs::create_dir_all(self.path.parent().unwrap())?;
        super::super::row_cache::atomic_write(&self.path, |f| {
            f.write_all(blake3::hash(&payload).as_bytes())?;
            f.write_all(b"\n")?;
            f.write_all(&payload)?;
            Ok(())
        })?;
        Ok(equation_digest)
    }
}

#[cfg(test)]
mod tests {
    use super::{ReadExpression, equation_digest};

    #[test]
    fn canonical_read_borrows_plain_and_accepts_escaped_expressions() {
        use std::borrow::Cow;
        let raw: ReadExpression<'_> = serde_json::from_slice(br#""a+b""#).unwrap();
        assert!(matches!(raw.0, Cow::Borrowed("a+b")));
        let escaped: ReadExpression<'_> = serde_json::from_slice(br#""a\u002bb""#).unwrap();
        assert_eq!(raw.as_ref(), escaped.as_ref());
    }

    #[test]
    fn equation_digest_binds_axes_rows_columns_and_expressions() {
        let matrix = vec![
            vec![(0, "a".to_owned()), (1, "b".to_owned())],
            vec![(0, "c".to_owned())],
        ];
        let equations = vec![matrix.clone(), vec![matrix[1].clone(), matrix[0].clone()]];
        let expected = equation_digest(&equations);
        assert_eq!(expected, equation_digest(&equations.clone()));
        for field in 0..4 {
            let mut changed = equations.clone();
            match field {
                0 => changed.swap(0, 1),
                1 => changed[0].swap(0, 1),
                2 => changed[0][1][0].0 = 1,
                _ => changed[0][1][0].1.push('x'),
            }
            assert_ne!(expected, equation_digest(&changed));
        }
    }
}
