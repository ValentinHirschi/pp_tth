//! Regenerate portable D0409 rows from the signed quadratic forms using plain modular arithmetic.
use serde::Deserialize;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::time::Instant;

const N: usize = 11;
type Powers = [i16; N];
#[derive(Deserialize)]
struct Edge {
    edge: usize,
    loops: [i64; 2],
    shift: [i64; 4],
    massless: bool,
    external: bool,
}
#[path = "../src/d0409/reference.rs"]
mod reference;
#[derive(Deserialize)]
struct Graph {
    edges: Vec<Edge>,
}
#[derive(Deserialize)]
struct Event {
    coordinates: [String; 6],
}
#[derive(Deserialize)]
struct Source {
    native_graph: Graph,
    physical_point: Event,
}
type Entries = Vec<(usize, u64)>;
#[derive(Deserialize)]
struct Heldout {
    seed: Powers,
    ordinals_and_weights: Vec<(usize, u64)>,
}
#[derive(Deserialize)]
struct Extra {
    extra_rows: Vec<Entries>,
    extra_seed_and_operator: Vec<(Powers, usize)>,
    heldout_rows: Vec<Entries>,
    heldout_seed_and_operator: Vec<(Powers, usize)>,
}
#[derive(Deserialize)]
struct Portable {
    prime: u64,
    dimension: String,
    rows: Vec<Entries>,
    columns: Vec<Powers>,
    row_seed_and_operator: Option<Vec<(Powers, usize)>>,
    heldout_rows: Vec<Entries>,
    heldout_row_provenance: Option<Vec<Heldout>>,
    fixed_column_extension: Option<Extra>,
}

fn seeds() -> Vec<Powers> {
    let mut result = vec![];
    for missing in std::iter::once(None).chain((0..8).map(Some)) {
        for degree in 0..=if missing.is_none() { 3 } else { 1 } {
            for a in 0..=degree {
                for b in 0..=degree - a {
                    let mut n = [1; N];
                    n[8..].copy_from_slice(&[-a, -b, -(degree - a - b)]);
                    if let Some(i) = missing {
                        n[i] = 0;
                    }
                    result.push(n);
                }
            }
        }
    }
    result
}
fn main() -> Result<(), String> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let file = std::env::args_os()
        .nth(1)
        .map(PathBuf::from)
        .unwrap_or_else(|| root.join("fixtures/two-loop-gg-d0409-direct-rows.json"));
    let raw = std::fs::read(&file).map_err(|e| e.to_string())?;
    let phi: Portable = serde_json::from_slice(&raw).map_err(|e| e.to_string())?;
    if ![1_000_000_007, 1_000_000_009].contains(&phi.prime) {
        return Err("unsupported fixed comparison prime".into());
    }
    let src: Source =
        serde_json::from_str(include_str!("../fixtures/two-loop-gg-d0409-source.json"))
            .map_err(|e| e.to_string())?;
    let mut edges = src
        .native_graph
        .edges
        .into_iter()
        .filter(|e| !e.external)
        .collect::<Vec<_>>();
    edges.sort_by_key(|e| e.edge);
    if edges.iter().map(|e| e.edge).ne(5..13)
        || reference::determinant(reference::linear_map(&edges)) != 1
    {
        return Err("native eight-line coordinate basis mismatch".into());
    }
    let labels = phi
        .columns
        .iter()
        .copied()
        .enumerate()
        .map(|(i, n)| (n, i))
        .collect::<BTreeMap<_, _>>();
    if labels.len() != phi.columns.len() {
        return Err("duplicate integral column".into());
    }
    let ac = reference::Mod(phi.prime);
    let point = std::iter::once(phi.dimension.as_str())
        .chain(src.physical_point.coordinates.iter().map(String::as_str))
        .map(|s| ac.rational(s))
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| "wrong chart length")?;
    let start = Instant::now();
    let direct = reference::Reference::new(ac, point, &edges)?;
    let training = seeds();
    let canonical = training
        .iter()
        .flat_map(|seed| (0..12).map(move |op| (*seed, op)))
        .collect::<Vec<_>>();
    if phi
        .row_seed_and_operator
        .as_ref()
        .is_some_and(|ids| ids != &canonical)
    {
        return Err("public row provenance differs from canonical seed ordering".into());
    }
    let mut used = BTreeSet::new();
    let mut check = |row: &reference::Row, values: &Entries| -> Result<(), String> {
        let mut expected = vec![];
        for (n, &c) in row {
            let j = *labels
                .get(n)
                .ok_or_else(|| format!("missing real integral column {n:?}"))?;
            used.insert(j);
            expected.push((j, c));
        }
        expected.sort_unstable();
        if &expected != values {
            return Err("raw finite-field coefficient mismatch".into());
        }
        Ok(())
    };
    if canonical.len() != phi.rows.len() {
        return Err("unexpected number of input rows".into());
    }
    for (&(n, op), row) in canonical.iter().zip(&phi.rows) {
        check(&direct.row(n, op), row)?;
    }
    let held = phi.heldout_row_provenance.unwrap_or_else(|| {
        training
            .iter()
            .step_by(5)
            .enumerate()
            .map(|(i, n)| {
                let d = i % 2;
                Heldout {
                    seed: *n,
                    ordinals_and_weights: vec![
                        (2 * ((i + 1) % 6) + d, 1),
                        (2 * ((i + 3) % 6) + d, 2),
                    ],
                }
            })
            .collect()
    });
    if held.len() != phi.heldout_rows.len() {
        return Err("missing held-out coefficient labels".into());
    }
    for (h, actual) in held.iter().zip(&phi.heldout_rows) {
        let mut combined = reference::Row::new();
        for &(op, weight) in &h.ordinals_and_weights {
            if op >= 12 || weight >= phi.prime {
                return Err("invalid held-out operator or coefficient".into());
            }
            for (n, c) in direct.row(h.seed, op) {
                let x = combined.entry(n).or_default();
                *x = (*x + weight * c) % phi.prime;
            }
        }
        combined.retain(|_, c| *c != 0);
        check(&combined, actual)?;
    }
    let mut ext = 0;
    if let Some(extra) = phi.fixed_column_extension {
        for (ids, rows) in [
            (&extra.extra_seed_and_operator, &extra.extra_rows),
            (&extra.heldout_seed_and_operator, &extra.heldout_rows),
        ] {
            if ids.len() != rows.len() {
                return Err("unlabelled column-extension row".into());
            }
            for (&(n, op), row) in ids.iter().zip(rows) {
                check(&direct.row(n, op), row)?;
                ext += 1;
            }
        }
    }
    if used.len() != labels.len() {
        return Err("an exported column was never generated".into());
    }
    let body: Value = json!({"source":"Signed quadratic forms, independent affine scalar-coordinate inversion, and ordinary modular differentiation. No RustRed or Symbolica entry point is called.","fixture_blake3":blake3::hash(&raw).to_hex().to_string(),"prime":phi.prime,"columns":labels.len(),"training_rows":phi.rows.len(),"heldout_combinations":held.len(),"extra_ordinary_rows":ext,"setup_and_comparison_seconds":start.elapsed().as_secs_f64()});
    println!("{body}");
    Ok(())
}
