//! Bounded test of which additional ordinary identities fit the original 2,113 columns.
use super::reference::{Mod, Reference};
use super::{Edge, GeneratedRows, N, Powers, Sample, Sparse, columns_lookup, encode, grid, solve};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
use symbolica::tensors::sparse::{LuLMode, SparseRowReducer};

fn candidates(training: &[Powers]) -> BTreeSet<Powers> {
    let mut seeds = BTreeSet::new();
    for base in grid(4) {
        for i in 0..8 {
            for power in [-1, 0, 2] {
                let mut n = base;
                n[i] = power;
                seeds.insert(n);
            }
            for j in 0..i {
                let mut n = base;
                n[i] = 0;
                n[j] = 0;
                seeds.insert(n);
                let mut n = base;
                n[i] = 0;
                n[j] = 2;
                seeds.insert(n);
            }
        }
    }
    for seed in training {
        seeds.remove(seed);
    }
    seeds
}
type SeedOperator = (Powers, usize);
struct Rows {
    ids: Vec<SeedOperator>,
    encoded: Vec<Sparse>,
    seconds: f64,
}
fn retained(
    generator: &GeneratedRows<N>,
    edges: &[Edge],
    seeds: &BTreeSet<Powers>,
    cols: &[Powers],
    p: u64,
    point: [u64; 7],
) -> Result<Rows, String> {
    let start = Instant::now();
    let lookup = columns_lookup(cols);
    let reference = Reference::new(Mod(p), point, edges)?;
    let f = Zp64::new(p);
    let coords = point.map(|x| f.to_element(x));
    let mut ids = vec![];
    let mut encoded = vec![];
    for &n in seeds {
        for op in 0..12 {
            let row = reference.row(n, op);
            if row.len() < 2 || !row.keys().all(|m| lookup.contains_key(m)) {
                continue;
            }
            let native = generator
                .row(&f, &coords, n, &[(op, 1)])?
                .into_iter()
                .map(|(n, c)| (n, f.from_element(&c)))
                .collect::<BTreeMap<_, _>>();
            if row != native {
                return Err(format!(
                    "column closure direct and RustRed disagree at {p}: {n:?}, {op}"
                ));
            }
            ids.push((n, op));
            encoded.push(encode(&native, &lookup));
        }
    }
    Ok(Rows {
        ids,
        encoded,
        seconds: start.elapsed().as_secs_f64(),
    })
}

#[allow(clippy::too_many_arguments)]
pub(super) fn measure(
    generator: &GeneratedRows<N>,
    edges: &[Edge],
    training: &[Powers],
    cols: &[Powers],
    base: &[Sparse],
    check: &[Sparse],
    sample: &Sample,
    second: &Sample,
) -> Result<(Value, Value), String> {
    let seeds = candidates(training);
    let first = retained(generator, edges, &seeds, cols, super::PRIME, sample.point)?;
    let fresh = retained(
        generator,
        edges,
        &seeds,
        cols,
        super::CHECK_PRIME,
        second.point,
    )?;
    if first.ids != fresh.ids {
        return Err("column closure changed at the second prime".into());
    }
    let f = Zp64::new(super::PRIME);
    let mut echelon = SparseRowReducer::new(cols.len() as u32, f.clone(), LuLMode::None);
    let mut add = |row: &Sparse| {
        let (js, cs): (Vec<_>, Vec<_>) = row
            .iter()
            .map(|&(j, c)| (j as u32, f.to_element(c)))
            .unzip();
        echelon.add_row(&cs, &js).is_some()
    };
    for row in base {
        add(row);
    }
    let used = first.encoded.iter().map(add).collect::<Vec<_>>();
    let partition = |r: &Rows, selector: bool| {
        r.encoded
            .iter()
            .zip(&used)
            .filter(|(_, test)| **test == selector)
            .map(|(row, _)| row.clone())
            .collect::<Vec<_>>()
    };
    let identities = |selector: bool| {
        first
            .ids
            .iter()
            .zip(&used)
            .filter(|(_, test)| **test == selector)
            .map(|(id, _)| *id)
            .collect::<Vec<_>>()
    };
    let (extra, heldout) = (partition(&first, true), partition(&first, false));
    let (extra2, heldout2) = (partition(&fresh, true), partition(&fresh, false));
    let combined = [base, extra.as_slice()].concat();
    let combined2 = [check, extra2.as_slice()].concat();
    let s = solve(super::PRIME, cols, &combined, &sample.targets, &heldout)?;
    let v = solve(
        super::CHECK_PRIME,
        cols,
        &combined2,
        &sample.targets,
        &heldout2,
    )?;
    if s.pivots != v.pivots
        || s.targets.len() != v.targets.len()
        || s.targets.iter().zip(&v.targets).any(|(a, b)| {
            a.column != b.column || a.free.iter().map(|k| k.0).ne(b.free.iter().map(|k| k.0))
        })
    {
        return Err("extended pivot profile or target support changed".into());
    }
    let rows = json!({"extra_rows":extra,"extra_seed_and_operator":identities(true),"heldout_rows":heldout,"heldout_seed_and_operator":identities(false),
        "rank":s.pivots.len(),"pivot_columns":s.pivots,"targets":s.targets});
    let evidence = json!({"search":"For each top ISP monomial through degree four, replace one physical power by -1, 0, or 2; or replace two by (0,0) or (0,2) with the smaller index receiving the second replacement. Exclude existing seeds. Keep nontrivial rows whose entire support is already a matrix column.",
        "new_candidate_seeds":seeds.len(),"direct_operators_scanned_per_prime":seeds.len()*12,"native_rows_rechecked_per_prime":first.ids.len(),
        "selection":"Choose independent extra rows by forward elimination at 1000000007. The remaining nonzero checks use distinct seed-operator pairs. Omit these from both solves and verify all their residuals again at the second prime.",
        "added_independent_rows":extra.len(),"genuine_seed_operator_holdouts":heldout.len(),"combined_rows":combined.len(),"columns":cols.len(),"rank":s.pivots.len(),
        "remaining_free_columns":cols.len()-s.pivots.len(),"target_term_counts":s.targets.iter().map(|t|t.free.len()).collect::<Vec<_>>(),
        "first_prime_generation_and_search_seconds":first.seconds,"second_prime_generation_and_search_seconds":fresh.seconds,
        "first_prime_extended_elimination_seconds":s.seconds,"second_prime_extended_elimination_seconds":v.seconds,
        "second_prime_rank":v.pivots.len(),"second_prime_targets":v.targets});
    Ok((rows, evidence))
}
