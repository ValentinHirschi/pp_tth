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
use symbolica::prelude::*;
use symbolica_amflow::{Error, Result};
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
}

fn fingerprint_rows(rows: &WireRow) -> Result<String> {
    Ok(
        blake3::hash(&serde_json::to_vec(rows).map_err(|e| Error::Cache(e.to_string()))?)
            .to_hex()
            .to_string(),
    )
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
            if dest
                .insert(j, a.to_rational_polynomial(&Q, &Z, None))
                .is_some()
            {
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
    i: usize,
    keys: &[ScalarSector],
    row: &SparseRow,
    elapsed: Duration,
) -> Result<()> {
    let rows = std::array::from_fn(|k| {
        row[k]
            .iter()
            .map(|(&c, v)| (keys[c].clone(), v.to_expression().to_canonical_string()))
            .collect()
    });
    let record = Record {
        identity: id.to_owned(),
        sector: keys[i].clone(),
        seconds: elapsed.as_secs_f64(),
        digest: fingerprint_rows(&rows)?,
        rows,
    };
    atomic_write(path, |f| {
        serde_json::to_writer(f, &record).map_err(|e| Error::Cache(e.to_string()))
    })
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
    let mut all: Matrices = std::array::from_fn(|_| Vec::with_capacity(n));
    let mut hits = 0;
    let mut accumulated = Duration::ZERO;
    for (i, key) in keys.iter().enumerate() {
        // Derivatives reduce to this labelled sector and its own pinches.
        // The row can therefore serve different subprocess catalogues.
        let key_bytes = serde_json::to_vec(key).map_err(|e| Error::Cache(e.to_string()))?;
        let path = dir.join(format!("row-{}.json", blake3::hash(&key_bytes).to_hex()));
        let (row, elapsed) = if let Some(stored) = read_row(&path, &id, key, &columns)? {
            hits += 1;
            stored
        } else {
            let start = Instant::now();
            let row = if key.masses.len() == 5 {
                pentagon::row(local, i)
            } else {
                local.connection_row(i)
            }
            .map_err(Error::IncompleteReduction)?;
            let elapsed = start.elapsed();
            write_row(&path, &id, i, &keys, &row, elapsed)?;
            (row, elapsed)
        };
        accumulated += elapsed;
        for (m, r) in all.iter_mut().zip(row) {
            m.push(r);
        }
    }
    Ok((
        common
            .project_connection(all)
            .map_err(Error::IncompleteReduction)?,
        hits,
        accumulated,
    ))
}
