//! Checkpoint exact physical DE rows as portable, namespaced Symbolica
//! expressions. A resumed run checks the chart, local column order, algebra
//! schema and payload digest before adding a row to the global connection.
use super::{
    CommonBank, Expansion,
    physical::{Poly, RatField},
};
use crate::families::ScalarSector;
use serde::{Deserialize, Serialize};
use std::{
    collections::BTreeMap,
    fs,
    io::Write,
    path::Path,
    sync::atomic::{AtomicU64, Ordering},
    time::{Duration, Instant},
};
use symbolica::domains::rational_polynomial::FromNumeratorAndDenominator;
use symbolica::prelude::*;
use symbolica_amflow::{Error, Result};
mod crossings;
mod factored;
pub(super) mod pentagon;

type SparseRow = [Expansion<Poly>; 5];
type WireRow = [Vec<(ScalarSector, String)>; 5];
type Matrices = [Vec<Expansion<Poly>>; 5];

#[derive(Serialize, Deserialize)]
struct Record {
    identity: String,
    sector: ScalarSector,
    seconds: f64,
    digest: String,
    rows: WireRow,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    crossing: Option<crossings::Witness>,
}

fn fingerprint_rows(rows: &WireRow) -> Result<String> {
    Ok(
        blake3::hash(&serde_json::to_vec(rows).map_err(|e| Error::Cache(e.to_string()))?)
            .to_hex()
            .to_string(),
    )
}

/// The checkpoint contains the normalized, already coprime numerator and
/// denominator produced by Symbolica. Read their expanded polynomials
/// separately, preserving that invariant without another multivariate GCD.
fn restored_coefficient(a: Atom) -> Result<Poly> {
    let mut numerator = Atom::one();
    let mut denominator = Atom::one();
    let mut factor = |f: AtomView<'_>| {
        if let AtomView::Pow(power) = f {
            let (base, exp) = power.get_base_exp();
            if let Ok(exponent) = Integer::try_from(exp).and_then(i64::try_from)
                && exponent < 0
            {
                denominator *= base.to_owned().pow(-exponent);
                return;
            }
        }
        numerator *= f;
    };
    match a.as_view() {
        AtomView::Mul(m) => m.iter().for_each(&mut factor),
        f => factor(f),
    }
    let numerator = numerator
        .try_to_polynomial::<_, u16>(&Q, None)
        .map_err(|e| Error::Cache(e.to_string()))?;
    let denominator = denominator
        .try_to_polynomial::<_, u16>(&Q, None)
        .map_err(|e| Error::Cache(e.to_string()))?;
    if denominator.is_zero() {
        return Err(Error::Cache(
            "zero denominator in physical derivative checkpoint".into(),
        ));
    }
    Ok(Poly::from_num_den(numerator, denominator, &Z, false))
}

fn read_row(
    path: &Path,
    identity: &str,
    sector: &ScalarSector,
    columns: &BTreeMap<ScalarSector, usize>,
) -> Result<Option<(SparseRow, Duration)>> {
    let bytes = match fs::read(path) {
        Ok(b) => b,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(e.into()),
    };
    let r: Record = serde_json::from_slice(&bytes).map_err(|e| Error::Cache(e.to_string()))?;
    if r.identity != identity
        || &r.sector != sector
        || !r.seconds.is_finite()
        || r.seconds < 0.
        || r.digest != fingerprint_rows(&r.rows)?
    {
        return Err(Error::Cache(format!(
            "invalid physical DE row checkpoint {}",
            path.display()
        )));
    }
    let mut out = std::array::from_fn(|_| Expansion::new());
    for (dest, values) in out.iter_mut().zip(r.rows) {
        for (key, data) in values {
            let &j = columns.get(&key).ok_or_else(|| {
                Error::Cache(
                    "physical DE checkpoint requires a scalar outside this catalogue".into(),
                )
            })?;
            let a = Atom::parse(data, "pp_tth", Default::default()).map_err(Error::Cache)?;
            if dest.insert(j, restored_coefficient(a)?).is_some() {
                return Err(Error::Cache(
                    "repeated scalar in a physical DE checkpoint".into(),
                ));
            }
        }
    }
    Ok(Some((out, Duration::from_secs_f64(r.seconds))))
}

fn write_row(
    path: &Path,
    id: &str,
    sector: &ScalarSector,
    keys: &[ScalarSector],
    row: &SparseRow,
    elapsed: Duration,
    crossing: Option<crossings::Witness>,
) -> Result<()> {
    let rows = std::array::from_fn(|k| {
        row[k]
            .iter()
            .map(|(&c, v)| (keys[c].clone(), v.to_expression().to_canonical_string()))
            .collect()
    });
    let record = Record {
        identity: id.to_owned(),
        sector: sector.clone(),
        seconds: elapsed.as_secs_f64(),
        digest: fingerprint_rows(&rows)?,
        rows,
        crossing,
    };
    atomic_write(path, |f| {
        serde_json::to_writer(f, &record).map_err(|e| Error::Cache(e.to_string()))
    })
}

/// Each pentagon uses twenty dotted four-propagator pinches before finishing
/// its first partial. Key these by the actual lower sector and its canonical
/// powers so interrupted work and adjacent pentagons can reuse the same rows.
struct DottedRows<'a> {
    directory: &'a Path,
    identity: &'a str,
    keys: &'a [ScalarSector],
    columns: &'a BTreeMap<ScalarSector, usize>,
}

impl DottedRows<'_> {
    fn prepare<F: symbolica::domains::Field>(
        &self,
        bank: &mut super::ScalarBank<'_, F>,
        column: usize,
        store: impl Fn(&F::Element) -> Poly,
        restore: impl Fn(Poly) -> F::Element,
    ) -> Result<()> {
        let directory = self.directory.join("dotted-pinches");
        fs::create_dir_all(&directory)?;
        let parent = bank.masters[column];
        for pinch in bank.catalog.sectors[parent].pinches.clone() {
            let sector = &bank.catalog.sectors[pinch.sector].key;
            for dot in 0..pinch.slots.len() {
                let mut powers = vec![1; pinch.slots.len()];
                powers[dot] = 2;
                let cache_key = (0, pinch.sector, powers);
                let descriptor = serde_json::to_vec(&(sector, &cache_key.2))
                    .map_err(|e| Error::Cache(e.to_string()))?;
                let hash = blake3::hash(&descriptor).to_hex();
                let path = directory.join(format!("{hash}.json"));
                let identity = format!("{}/dotted-pinch-v1/{hash}", self.identity);
                if path.try_exists()? && bank.cache.contains_key(&cache_key) {
                    continue;
                }
                if let Some((mut record, _)) = read_row(&path, &identity, sector, self.columns)? {
                    if record[1..].iter().any(|r| !r.is_empty()) {
                        return Err(Error::Cache(
                            "unexpected derivative axes in a dotted-pinch checkpoint".into(),
                        ));
                    }
                    let reduced = std::mem::take(&mut record[0])
                        .into_iter()
                        .map(|(j, v)| (j, restore(v)))
                        .collect();
                    bank.cache.insert(cache_key, reduced);
                } else {
                    let timer = Instant::now();
                    let reduced = bank
                        .reduce_id(0, pinch.sector, cache_key.2.clone())
                        .map_err(Error::IncompleteReduction)?;
                    let mut row = std::array::from_fn(|_| Expansion::new());
                    row[0] = reduced.iter().map(|(&j, v)| (j, store(v))).collect();
                    write_row(
                        &path,
                        &identity,
                        sector,
                        self.keys,
                        &row,
                        timer.elapsed(),
                        None,
                    )?;
                }
            }
        }
        Ok(())
    }
}

pub(super) fn atomic_write(
    path: &Path,
    write: impl FnOnce(&mut fs::File) -> Result<()>,
) -> Result<()> {
    static SEQ: AtomicU64 = AtomicU64::new(0);
    let temporary = path.with_extension(format!(
        "{}.{}.tmp",
        std::process::id(),
        SEQ.fetch_add(1, Ordering::Relaxed)
    ));
    let result = (|| -> Result<()> {
        let mut f = fs::OpenOptions::new()
            .create_new(true)
            .write(true)
            .open(&temporary)?;
        write(&mut f)?;
        f.flush()?;
        f.sync_all()?;
        fs::rename(&temporary, path)?;
        Ok(())
    })();
    if result.is_err() {
        let _ = fs::remove_file(temporary);
    }
    result
}

/// A single five-line sector can take longer than a bounded worker slot.
/// Each completed partial is independently recoverable across processes.
fn pentagon_checkpoints(
    local: &mut super::ScalarBank<'_, RatField>,
    i: usize,
    keys: &[ScalarSector],
    columns: &BTreeMap<ScalarSector, usize>,
    path: &Path,
    id: &str,
    factored: bool,
) -> Result<(SparseRow, Duration)> {
    let mut old: SparseRow = std::array::from_fn(|_| Expansion::new());
    let mut requested = [true; 5];
    let mut cumulative = Duration::ZERO;
    for (k, slot) in old.iter_mut().enumerate() {
        let partial = path.with_extension(format!("axis{k}.json"));
        if let Some((mut data, seconds)) =
            read_row(&partial, &format!("{id}/axis{k}"), &keys[i], columns)?
        {
            *slot = std::mem::take(&mut data[k]);
            requested[k] = false;
            cumulative += seconds;
        }
    }
    if requested.iter().any(|v| *v) {
        let mut timer = Instant::now();
        let dotted = DottedRows {
            directory: path
                .parent()
                .ok_or_else(|| Error::Cache("missing physical row directory".into()))?,
            identity: id,
            keys,
            columns,
        };
        let write = |k: usize, data: &Expansion<Poly>| {
            let elapsed = timer.elapsed();
            let partial = path.with_extension(format!("axis{k}.json"));
            let one = std::array::from_fn(|j| {
                if j == k {
                    data.clone()
                } else {
                    Expansion::new()
                }
            });
            write_row(
                &partial,
                &format!("{id}/axis{k}"),
                &keys[i],
                keys,
                &one,
                elapsed,
                None,
            )
            .map_err(|e| e.to_string())?;
            cumulative += elapsed;
            timer = Instant::now();
            Ok(())
        };
        let fresh = if factored {
            factored::compute(local, i, columns, Some(&dotted), requested, write)
        } else {
            dotted.prepare(local, i, Clone::clone, |v| v)?;
            pentagon::partials(local, i, requested, write)
        }
        .map_err(Error::IncompleteReduction)?;
        for (k, new) in fresh.into_iter().enumerate() {
            if requested[k] {
                old[k] = new
            }
        }
    }
    Ok((old, cumulative))
}

pub(super) fn assemble(
    directory: &Path,
    common: &mut CommonBank<'_, RatField>,
) -> Result<(Matrices, usize, Duration)> {
    let local = &mut common.local;
    let keys = local.masters().cloned().collect::<Vec<_>>();
    let columns: BTreeMap<_, _> = keys
        .iter()
        .cloned()
        .enumerate()
        .map(|(i, k)| (k, i))
        .collect();
    let n = keys.len();
    let metadata = serde_json::to_vec(&(
        local
            .invariants
            .iter()
            .map(|c| c.to_expression().to_canonical_string())
            .collect::<Vec<_>>(),
        local.dimension.to_expression().to_canonical_string(),
    ))
    .map_err(|e| Error::Cache(e.to_string()))?;
    let mut hash = blake3::Hasher::new();
    for source in [
        b"ttH-keyed-physical-DE-v2".as_slice(),
        include_bytes!("../master_bank.rs").as_slice(),
        include_bytes!("connection.rs").as_slice(),
        include_bytes!("reduction.rs").as_slice(),
        include_bytes!("algebra.rs").as_slice(),
        metadata.as_slice(),
    ] {
        hash.update(source);
    }
    let id = hash.finalize().to_hex().to_string();
    let dir = directory.join("physical-de").join(&id);
    fs::create_dir_all(&dir)?;
    // Write any missing expensive sectors before parsing old multivariate
    // polynomials. A bounded job then spends its first CPU time extending the
    // cache even when restored pentagon rows contain hundreds of MB of text.
    let paths = keys
        .iter()
        .map(|key| {
            let bytes = serde_json::to_vec(key).map_err(|e| Error::Cache(e.to_string()))?;
            Ok(dir.join(format!("row-{}.json", blake3::hash(&bytes).to_hex())))
        })
        .collect::<Result<Vec<_>>>()?;
    let crossings = crossings::ChartCrossings::new(local, &columns);
    let benchmark = std::env::var_os("PP_TTH_BENCH_FACTORED_PENTAGONS").is_some();
    let factored = crossings.is_some() || benchmark;
    let mut fresh = (0..n)
        .map(|_| None)
        .collect::<Vec<Option<(SparseRow, Duration)>>>();
    for (i, (key, path)) in keys.iter().zip(&paths).enumerate() {
        if path.try_exists()? {
            continue;
        }
        let mut witness = None;
        let (row, elapsed) = if let Some((map, source)) = crossings
            .as_ref()
            .filter(|_| key.masses.len() == 5)
            .and_then(|c| c.available(i, |j| paths[j].is_file()))
        {
            let start = Instant::now();
            let restored;
            let base = if let Some((row, _)) = &fresh[source] {
                row
            } else {
                restored = read_row(&paths[source], &id, &keys[source], &columns)?
                    .ok_or_else(|| Error::Cache("crossed derivative source disappeared".into()))?;
                &restored.0
            };
            witness = Some(map.witness(&keys[source]));
            (map.transform(base), start.elapsed())
        } else if key.masses.len() == 5 {
            pentagon_checkpoints(local, i, &keys, &columns, path, &id, factored)?
        } else {
            let start = Instant::now();
            let row = local
                .connection_row(i)
                .map_err(Error::IncompleteReduction)?;
            (row, start.elapsed())
        };
        write_row(path, &id, key, &keys, &row, elapsed, witness)?;
        fresh[i] = Some((row, elapsed));
    }
    let mut all: Matrices = std::array::from_fn(|_| Vec::with_capacity(n));
    let mut hits = 0;
    let mut accumulated = Duration::ZERO;
    let restore_started = Instant::now();
    for ((key, path), new) in keys.iter().zip(paths).zip(fresh) {
        let (row, elapsed) = if let Some(value) = new {
            value
        } else {
            hits += 1;
            read_row(&path, &id, key, &columns)?.ok_or_else(|| {
                Error::Cache(format!(
                    "physical DE row disappeared during preparation: {}",
                    path.display()
                ))
            })?
        };
        accumulated += elapsed;
        for (m, r) in all.iter_mut().zip(row) {
            m.push(r);
        }
        if benchmark && key.masses.len() == 5 {
            eprintln!(
                "physical DE: loaded {} of {n} derivative rows in {:.3}s",
                all[0].len(),
                restore_started.elapsed().as_secs_f64()
            );
        }
    }
    let projection_started = Instant::now();
    let projected = common
        .project_connection(all)
        .map_err(Error::IncompleteReduction)?;
    if benchmark {
        eprintln!(
            "physical DE: projected {n} local rows to {} ordered columns in {:.3}s",
            common.masters().count(),
            projection_started.elapsed().as_secs_f64()
        );
    }
    Ok((projected, hits, accumulated))
}

/// The same exact symbolic pentagon construction when the caller does not
/// request persistence. Earlier crossing partners are already in memory.
pub(super) fn in_memory(common: &mut CommonBank<'_, RatField>) -> Result<Matrices> {
    let local = &mut common.local;
    let keys = local.masters().cloned().collect::<Vec<_>>();
    let columns = keys
        .iter()
        .cloned()
        .enumerate()
        .map(|(i, k)| (k, i))
        .collect();
    let Some(crossings) = crossings::ChartCrossings::new(local, &columns) else {
        return common.connection().map_err(Error::IncompleteReduction);
    };
    let mut rows = Vec::with_capacity(keys.len());
    for (i, key) in keys.iter().enumerate() {
        let row = if key.masses.len() != 5 {
            local
                .connection_row(i)
                .map_err(Error::IncompleteReduction)?
        } else if let Some((map, source)) = crossings.available(i, |j| j < i) {
            map.transform(&rows[source])
        } else {
            factored::compute(local, i, &columns, None, [true; 5], |_, _| Ok(()))
                .map_err(Error::IncompleteReduction)?
        };
        rows.push(row);
    }
    let mut matrices: Matrices = std::array::from_fn(|_| Vec::with_capacity(keys.len()));
    for row in rows {
        for (matrix, axis) in matrices.iter_mut().zip(row) {
            matrix.push(axis);
        }
    }
    common
        .project_connection(matrices)
        .map_err(Error::IncompleteReduction)
}

/// Persist the local univariate equations along a genuine six-invariant ray.
/// The exact slopes, anchor and reduction algorithm bind every checkpoint.
pub(super) fn directional(
    directory: &Path,
    common: &mut CommonBank<'_, RatField>,
    direction: &[Poly; 7],
) -> Result<(Vec<Expansion<Poly>>, usize, Duration)> {
    let local = &mut common.local;
    let keys = local.masters().cloned().collect::<Vec<_>>();
    let columns = keys
        .iter()
        .cloned()
        .enumerate()
        .map(|(i, key)| (key, i))
        .collect();
    let inputs = local
        .invariants
        .iter()
        .chain([&local.dimension])
        .chain(direction)
        .map(|v| v.to_expression().to_canonical_string())
        .collect::<Vec<_>>();
    let data = serde_json::to_vec(&inputs).map_err(|e| Error::Cache(e.to_string()))?;
    let mut hash = blake3::Hasher::new();
    for source in [
        b"ttH physical mass-changing derivative v1".as_slice(),
        include_bytes!("../master_bank.rs").as_slice(),
        include_bytes!("algebra.rs").as_slice(),
        include_bytes!("reduction.rs").as_slice(),
        include_bytes!("row_cache/pentagon.rs").as_slice(),
        &data,
    ] {
        hash.update(source);
    }
    let identity = hash.finalize().to_hex().to_string();
    let dir = directory.join("mass-ray-rows").join(&identity);
    fs::create_dir_all(&dir)?;
    let mut rows = Vec::with_capacity(keys.len());
    let mut hits = 0;
    let mut cumulative = Duration::ZERO;
    for (i, key) in keys.iter().enumerate() {
        let label = serde_json::to_vec(key).map_err(|e| Error::Cache(e.to_string()))?;
        let path = dir.join(format!("{}.json", blake3::hash(&label).to_hex()));
        let (mut record, time) = if let Some(old) = read_row(&path, &identity, key, &columns)? {
            hits += 1;
            old
        } else {
            let start = Instant::now();
            let mut record = std::array::from_fn(|_| Expansion::new());
            record[0] =
                pentagon::directional(local, i, direction).map_err(Error::IncompleteReduction)?;
            let time = start.elapsed();
            write_row(&path, &identity, key, &keys, &record, time, None)?;
            (record, time)
        };
        if record[1..].iter().any(|r| !r.is_empty()) {
            return Err(Error::Cache(
                "invalid number of partials in a directional checkpoint".into(),
            ));
        }
        rows.push(std::mem::take(&mut record[0]));
        cumulative += time;
    }
    Ok((
        common
            .project_directional(direction, &rows)
            .map_err(Error::IncompleteReduction)?,
        hits,
        cumulative,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coprime_scalar_checkpoint_preserves_rational_units_and_monomials() {
        for printed in [
            "0",
            "-7/13",
            "x/y^3",
            "(3*x^2-y)/((x+y)*(x-2*y))",
            "(x+1)/(3*x^2*y^3)",
        ] {
            let value = Atom::parse(printed, "pp_tth_row_roundtrip", Default::default())
                .unwrap()
                .to_rational_polynomial::<_, _, u16>(&Q, &Z, None);
            let rebuilt = restored_coefficient(value.to_expression()).unwrap();
            // A different internal variable ordering can reverse the signs
            // of both primitive polynomials. Compare in the fraction field.
            assert!((&rebuilt - &value).numerator.is_zero(), "{printed}");
        }
    }
}
