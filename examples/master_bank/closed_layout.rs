//! Inspect the labelled sparsity and external permutations directly from a
//! completed physical DE checkpoint, without preparing a numerical kernel.
use pp_tth::{
    families::{Inventory, ScalarSector},
    master_bank::{CommonBank, PublishedBoundary, SectorCatalog},
};
use serde::Deserialize;
use serde_json::{Value, json};
use std::{collections::BTreeSet, path::Path, time::Instant};
use symbolica::domains::{
    Field, Ring,
    finite_field::{FiniteFieldCore, Zp64},
};

#[derive(Deserialize)]
struct Layout<'a> {
    identity: String,
    masters: Vec<ScalarSector>,
    #[serde(borrow)]
    equations: Vec<Vec<Vec<(usize, &'a str)>>>,
}

pub fn inspect(path: &Path, channel: &str, inventories: &Path) -> Result<Value, String> {
    let start = Instant::now();
    let bytes = std::fs::read(path).map_err(|e| e.to_string())?;
    if bytes.len() < 33
        || bytes[32] != b'\n'
        || &bytes[..32] != blake3::hash(&bytes[33..]).as_bytes()
    {
        return Err("invalid projected-chart digest".into());
    }
    let chart: Layout<'_> = serde_json::from_slice(&bytes[33..]).map_err(|e| e.to_string())?;
    let n = chart.masters.len();
    if n == 0
        || chart.equations.is_empty()
        || chart.masters.iter().collect::<BTreeSet<_>>().len() != n
    {
        return Err("projected chart has no coordinates or distinct ordered scalar basis".into());
    }
    let mut deps = vec![BTreeSet::new(); n];
    let mut sizes = vec![0usize; n];
    let mut counts = vec![0usize; n];
    for matrix in &chart.equations {
        if matrix.len() != n {
            return Err("projected-chart row count differs from ordered masters".into());
        }
        for (i, row) in matrix.iter().enumerate() {
            let mut cols = BTreeSet::new();
            for &(j, expression) in row {
                if j >= n || expression.is_empty() || !cols.insert(j) {
                    return Err("invalid projected sparse entry".into());
                }
                sizes[i] += expression.len();
            }
            counts[i] += cols.len();
            deps[i].extend(cols);
        }
    }
    let mut closures = Vec::new();
    for i in 0..n {
        let mut found = BTreeSet::from([i]);
        loop {
            let enlarged = found
                .iter()
                .flat_map(|&r| deps[r].iter().copied())
                .collect::<BTreeSet<_>>();
            if enlarged.is_subset(&found) {
                break;
            }
            found.extend(enlarged);
        }
        closures.push(found);
    }
    let mut maximal = closures
        .iter()
        .filter(|c| {
            !closures
                .iter()
                .any(|other| c.len() < other.len() && c.is_subset(other))
        })
        .cloned()
        .collect::<Vec<_>>();
    maximal.sort_by(|a, b| a.len().cmp(&b.len()).then_with(|| a.cmp(b)));
    maximal.dedup();
    let inv: Value =
        serde_json::from_reader(std::fs::File::open(inventories).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
    let inv: Inventory = serde_json::from_value(inv["channels"][channel]["inventory"].clone())
        .map_err(|e| e.to_string())?;
    let catalog = SectorCatalog::new(&inv);
    let known = catalog.sector_keys().collect::<BTreeSet<_>>();
    if chart.masters.iter().any(|key| !known.contains(key)) {
        return Err("projected scalar basis contains a sector outside the declared channel".into());
    }
    let mut blocks = Vec::new();
    for (i, c) in maximal.iter().enumerate() {
        let keys = c
            .iter()
            .map(|&j| chart.masters[j].clone())
            .collect::<Vec<_>>();
        let mut images = Vec::new();
        for (beams, top_pair) in [(true, false), (false, true), (true, true)] {
            if let Some(map) = catalog.exchanged_columns(&keys, &chart.masters, beams, top_pair) {
                let set = map.iter().copied().collect::<BTreeSet<_>>();
                if let Some(other) = maximal.iter().position(|o| o == &set) {
                    if other != i {
                        images.push(json!({"other_block":other,"exchange_beams":beams,"exchange_top_pair":top_pair,"mapped_global_positions":map}));
                    }
                }
            }
        }
        blocks.push(json!({"global_indices":c,"nonzero_entries":c.iter().map(|&j|counts[j]).sum::<usize>(),
            "canonical_expression_bytes":c.iter().map(|&j|sizes[j]).sum::<usize>(),"exact_external_images":images}));
    }
    Ok(
        json!({"channel":channel,"independent_coordinates":chart.equations.len(),"masters":n,"chart_identity":chart.identity,
        "chart_payload_blake3":blake3::Hash::from_bytes(bytes[..32].try_into().unwrap()).to_hex().to_string(),"chart_bytes":bytes.len(),
        "total_nonzero_entries":counts.iter().sum::<usize>(),"canonical_expression_bytes":sizes.iter().sum::<usize>(),
        "method":"transitive Boolean closure of the union of exact matrix entries; each external image permutes all actual labelled propagators and recanonicalizes their Feynman polynomials",
        "blocks":blocks,"seconds":start.elapsed().as_secs_f64()}),
    )
}

#[derive(Deserialize)]
struct FrozenLayout {
    channel: String,
    blocks: Vec<Block>,
}
#[derive(Deserialize)]
struct Block {
    global_indices: Vec<usize>,
    exact_external_images: Vec<Image>,
}
#[derive(Deserialize)]
struct Image {
    other_block: usize,
    exchange_beams: bool,
    exchange_top_pair: bool,
    mapped_global_positions: Vec<usize>,
}

pub fn verify_crossings(path: &Path) -> Result<Value, String> {
    let start = Instant::now();
    let load = |p: &Path| std::fs::read(p).map_err(|e| e.to_string());
    let input = load(path)?;
    let layout: FrozenLayout = serde_json::from_slice(&input).map_err(|e| e.to_string())?;
    let inv: Value = serde_json::from_slice(&load(Path::new("benchmarks/one-loop-families.json"))?)
        .map_err(|e| e.to_string())?;
    let inv: Inventory =
        serde_json::from_value(inv["channels"][&layout.channel]["inventory"].clone())
            .map_err(|e| e.to_string())?;
    let catalog = SectorCatalog::new(&inv);
    let key_table: Value =
        serde_json::from_slice(&load(Path::new("benchmarks/master-bank-keys.json"))?)
            .map_err(|e| e.to_string())?;
    let keys: Vec<ScalarSector> =
        serde_json::from_value(key_table[&layout.channel].clone()).map_err(|e| e.to_string())?;
    let h = PublishedBoundary::point()
        .higgs_mass_squared
        .to_string()
        .parse::<rug::Rational>()
        .map_err(|e| e.to_string())?;
    let mut samples = Vec::new();
    for (prime, x, d) in [
        (1_000_000_007u64, [131i64, -19, -37, -29, -43], [17i64, 5]),
        (1_000_000_009, [179, -23, -59, -41, -71], [23, 7]),
    ] {
        let f = Zp64::new(prime);
        let h_mod = f.div(
            &f.to_element(h.numer().mod_u(prime as u32).into()),
            &f.to_element(h.denom().mod_u(prime as u32).into()),
        );
        let dim = f.div(&f.nth(d[0].into()), &f.nth(d[1].into()));
        let matrix = |axes: [usize; 5]| {
            let mut inv = [f.one(); 7];
            inv[1] = h_mod;
            for (i, a) in axes.into_iter().enumerate() {
                inv[i + 2] = f.nth(x[a].into());
            }
            let mut bank = CommonBank::new(&catalog, f.clone(), inv, dim)?;
            if !bank.masters().eq(&keys) {
                return Err("a modular chart changed the fixed physical master order".to_owned());
            }
            bank.connection()
        };
        let original = matrix([0, 1, 2, 3, 4])?;
        let mut cells = 0usize;
        let mut nonzero = 0usize;
        let mut directed = 0usize;
        for (beams, top) in [(true, false), (false, true), (true, true)] {
            let mut axes = [0, 1, 2, 3, 4];
            if beams {
                axes.swap(1, 3);
                axes.swap(2, 4);
            }
            if top {
                axes.swap(1, 2);
                axes.swap(3, 4);
            }
            if !layout
                .blocks
                .iter()
                .flat_map(|b| &b.exact_external_images)
                .any(|i| i.exchange_beams == beams && i.exchange_top_pair == top)
            {
                continue;
            }
            let crossed = matrix(axes)?;
            for b in &layout.blocks {
                let basis = b
                    .global_indices
                    .iter()
                    .map(|&i| keys.get(i).cloned().ok_or("invalid declared block index"))
                    .collect::<Result<Vec<_>, _>>()?;
                for image in b
                    .exact_external_images
                    .iter()
                    .filter(|i| i.exchange_beams == beams && i.exchange_top_pair == top)
                {
                    let mapped = catalog
                        .exchanged_columns(&basis, &keys, beams, top)
                        .ok_or("finite-field witness does not permute the physical subbasis")?;
                    let dest = layout
                        .blocks
                        .get(image.other_block)
                        .ok_or("invalid destination block")?;
                    if mapped != image.mapped_global_positions
                        || mapped.iter().copied().collect::<BTreeSet<_>>()
                            != dest.global_indices.iter().copied().collect()
                    {
                        return Err("invalid exact external-label permutation".into());
                    }
                    directed += 1;
                    for (a, &pa) in axes.iter().enumerate() {
                        for (&i, &pi) in b.global_indices.iter().zip(&mapped) {
                            if crossed[a][i].keys().any(|j| !b.global_indices.contains(j))
                                || original[pa][pi].keys().any(|j| !mapped.contains(j))
                            {
                                return Err(
                                    "sampled derivative leaves the claimed closed submatrix".into(),
                                );
                            }
                            for (&j, &pj) in b.global_indices.iter().zip(&mapped) {
                                let left = crossed[a][i].get(&j);
                                let right = original[pa][pi].get(&pj);
                                if left != right {
                                    return Err(format!(
                                        "failed external covariance at p={prime}, axis={a}, row={i}, column={j}"
                                    ));
                                }
                                cells += 1;
                                nonzero += usize::from(left.is_some());
                            }
                        }
                    }
                }
            }
        }
        samples.push(json!({"prime":prime,"dimension":format!("{}/{}",d[0],d[1]),"coordinates":x,"directed_block_maps":directed,"entries_checked_including_zeros":cells,"nonzero_entries_checked":nonzero}));
    }
    Ok(
        json!({"channel":layout.channel,"master_count":keys.len(),"higgs_mass_squared_over_top_mass_squared":h.to_string(),
        "layout_blake3":blake3::hash(&input).to_hex().to_string(),"samples":samples,"seconds":start.elapsed().as_secs_f64(),
        "method":"freshly reduce all five fixed-label derivatives over each prime before and after each permitted external momentum exchange, then check the transformed axis and every mapped matrix row and column"}),
    )
}
