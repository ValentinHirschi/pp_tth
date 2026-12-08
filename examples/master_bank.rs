//! cargo run --release --example master_bank -- benchmarks/one-loop-families.json
#[path = "master_bank/box_oracle.rs"]
mod box_oracle;
#[path = "master_bank/campaign.rs"]
mod campaign;
#[path = "master_bank/closed_layout.rs"]
mod closed_layout;
#[path = "master_bank/physical.rs"]
mod physical;
#[path = "master_bank/physical_blocks.rs"]
mod physical_blocks;
#[path = "master_bank/physical_t0.rs"]
mod physical_t0;
#[path = "master_bank/projective_pentagon.rs"]
mod projective_pentagon;
#[path = "master_bank/public_blocks.rs"]
mod public_blocks;
#[path = "master_bank/published.rs"]
mod published;
#[path = "master_bank/two_loop_event.rs"]
mod two_loop_event;
#[path = "master_bank/two_loop_transport.rs"]
mod two_loop_transport;
use pp_tth::{
    families::{Family, Inventory, Mass, Propagator},
    master_bank::{CommonBank, ScalarBank, SectorCatalog},
};
use serde::Deserialize;
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::time::Instant;
use symbolica::domains::{
    Field, Ring, RingOps,
    finite_field::{FiniteFieldCore, Zp64},
    rational::Q,
};

fn main() -> Result<(), String> {
    let mut args = std::env::args().skip(1);
    let first = args
        .next()
        .unwrap_or_else(|| "benchmarks/one-loop-families.json".into());
    if first == "box-oracle" {
        return box_oracle::stream();
    }
    if first == "pentagon-parameter-check" {
        let file = args
            .next()
            .ok_or("supply the ordered physical scalar solution")?;
        let grids = args.map(std::path::PathBuf::from).collect::<Vec<_>>();
        let result = projective_pentagon::check(std::path::Path::new(&file), &grids)?;
        println!(
            "{}",
            serde_json::to_string_pretty(&result).map_err(|e| e.to_string())?
        );
        return Ok(());
    }
    if first == "chart-crosscheck" {
        let file = args
            .next()
            .ok_or("supply the labelled derivative-closure layout JSON")?;
        let profile = closed_layout::verify_crossings(std::path::Path::new(&file))?;
        println!(
            "{}",
            serde_json::to_string_pretty(&profile).map_err(|e| e.to_string())?
        );
        return Ok(());
    }
    if first == "chart-layout" {
        let file = args.next().ok_or("supply an exact projected chart file")?;
        let channel = args.next().unwrap_or_else(|| "gg".into());
        let profile = closed_layout::inspect(
            std::path::Path::new(&file),
            &channel,
            std::path::Path::new("benchmarks/one-loop-families.json"),
        )?;
        println!(
            "{}",
            serde_json::to_string_pretty(&profile).map_err(|e| e.to_string())?
        );
        return Ok(());
    }
    if first == "pentagon-parameters" {
        let file = args
            .next()
            .ok_or("supply the ordered physical scalar solution")?;
        let order = args
            .next()
            .unwrap_or_else(|| "24".into())
            .parse::<usize>()
            .map_err(|e| e.to_string())?;
        let strength = args
            .next()
            .unwrap_or_else(|| "2".into())
            .parse::<f64>()
            .map_err(|e| e.to_string())?;
        let power = args
            .next()
            .unwrap_or_else(|| "2".into())
            .parse::<i32>()
            .map_err(|e| e.to_string())?;
        let epsilon = args
            .next()
            .unwrap_or_else(|| "0".into())
            .parse::<usize>()
            .map_err(|e| e.to_string())?;
        let result =
            projective_pentagon::run(std::path::Path::new(&file), order, strength, power, epsilon)?;
        println!(
            "{}",
            serde_json::to_string_pretty(&result).map_err(|e| e.to_string())?
        );
        return Ok(());
    }
    if matches!(
        first.as_str(),
        "d0409-analytic" | "d0409-roots" | "d0409-t2-hv"
    ) {
        let path = args
            .next()
            .unwrap_or_else(|| "benchmarks/two-loop-D0409-matched-masters.json".into());
        let data: Value =
            serde_json::from_reader(std::fs::File::open(path).map_err(|e| e.to_string())?)
                .map_err(|e| e.to_string())?;
        let report = match first.as_str() {
            "d0409-roots" => two_loop_event::simple_roots(&data)?,
            "d0409-t2-hv" => two_loop_event::transverse_daughter(&data)?,
            _ => two_loop_event::check_analytic(&data)?,
        };
        println!(
            "{}",
            serde_json::to_string_pretty(&report).map_err(|e| e.to_string())?
        );
        return Ok(());
    }
    if matches!(
        first.as_str(),
        "d0409-daughters" | "d0937-daughters" | "d0409-t2"
    ) {
        let directory = args
            .next()
            .ok_or("supply the 2312.08131v2 ancillary directory")?;
        let event = args
            .next()
            .ok_or("supply the matching native graph projection file")?;
        let routing = args
            .next()
            .ok_or("supply the native eight-line classification")?;
        let result = two_loop_event::run(
            std::path::Path::new(&directory),
            std::path::Path::new(&event),
            std::path::Path::new(&routing),
            &first,
        )?;
        println!(
            "{}",
            serde_json::to_string_pretty(&result).map_err(|e| e.to_string())?
        );
        return Ok(());
    }
    if first == "penta-bubble" {
        let dir = args
            .next()
            .ok_or("penta-bubble requires the 2312.08131v2 ancillary directory")?;
        let family = args.next().unwrap_or_else(|| "T2".into());
        let point = args
            .next()
            .unwrap_or_else(|| "2".into())
            .parse::<usize>()
            .map_err(|e| e.to_string())?;
        let source = args
            .next()
            .unwrap_or_else(|| "0".into())
            .parse::<usize>()
            .map_err(|e| e.to_string())?;
        let height = args
            .next()
            .map(|s| {
                rug::Rational::parse(s)
                    .map(rug::Rational::from)
                    .map(symbolica::prelude::Rational::from)
                    .map_err(|e| e.to_string())
            })
            .transpose()?;
        let reference = args.next().map(std::path::PathBuf::from);
        let result = two_loop_transport::run(
            std::path::Path::new(&dir),
            &family,
            source,
            point,
            height,
            reference.as_deref(),
        )?;
        println!(
            "{}",
            serde_json::to_string_pretty(&result).map_err(|e| e.to_string())?
        );
        return Ok(());
    }
    let is_physical = first == "physical";
    let is_published = first == "published";
    let is_campaign = first == "campaign";
    let path = if is_campaign || is_physical || is_published {
        "benchmarks/one-loop-families.json".to_owned()
    } else {
        first
    };
    let input: Value = serde_json::from_slice(&std::fs::read(path).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    if is_published {
        let channel = args.next().ok_or("published requires gg or qqbar")?;
        let directory = args
            .next()
            .ok_or("published requires the authors' data directory")?;
        let mode = args.next().unwrap_or_else(|| "source".into());
        let oracle = args.next().map(std::path::PathBuf::from);
        let out = published::run(
            &input,
            &channel,
            std::path::Path::new(&directory),
            &mode,
            oracle.as_deref(),
        )?;
        println!(
            "{}",
            serde_json::to_string_pretty(&out).map_err(|e| e.to_string())?
        );
        return Ok(());
    }
    if is_physical {
        let kind = args.next().ok_or("physical requires a selection")?;
        let mode = args.next().unwrap_or_else(|| "connection".into());
        let report = physical::run(&input, &kind, &mode)?;
        println!(
            "{}",
            serde_json::to_string_pretty(&report).map_err(|e| e.to_string())?
        );
        return Ok(());
    }
    if is_campaign {
        let path = args
            .next()
            .ok_or("campaign requires a routed RustRed JSON file or directory")?;
        let result = campaign::compare(&input, std::path::Path::new(&path))?;
        println!(
            "{}",
            serde_json::to_string_pretty(&result).map_err(|e| e.to_string())?
        );
        return Ok(());
    }
    let mut channels = BTreeMap::new();
    let mut pivot_keys = Vec::new();
    for channel in ["gg", "qqbar"] {
        let inventory: Inventory =
            serde_json::from_value(input["channels"][channel]["inventory"].clone())
                .map_err(|e| e.to_string())?;
        let start = Instant::now();
        let catalog = SectorCatalog::new(&inventory);
        let catalogue_time = start.elapsed();
        let probe =
            |i: i64| -> [i64; 7] { [1, 0, 31 + i, -4 - 3 * i, -7 - i, -2 - 2 * i, -6 - 5 * i] };
        let mut locked = None;
        let mut rank = None;
        let mut rows = 0;
        let mut coefficients = 0;
        let mut matrix_nonzero = [0; 5];
        let mut common_rank = 0;
        let mut local_rank = 0;
        let start = Instant::now();
        for (prime, shift) in [
            (1_000_000_007_u64, 0),
            (1_000_000_009, 4),
            (2_147_483_647, 7),
        ] {
            let field = Zp64::new(prime);
            let mut x = probe(shift).map(|n| field.nth(n.into()));
            x[1] = field.div(&field.nth(12.into()), &field.nth(23.into()));
            let bank = ScalarBank::new(&catalog, field.clone(), x, field.nth((11 + shift).into()))?;
            let basis: Vec<_> = bank.masters().cloned().collect();
            if locked.as_ref().is_some_and(|old| old != &basis) {
                return Err(format!(
                    "{channel}: master keys changed between prime probes"
                ));
            }
            locked = Some(basis);
            rank = Some(bank.ranks());
            let mut common = CommonBank::from_local(bank)?;
            local_rank = common.local_rank();
            common_rank = common.masters().count();
            if shift == 0 {
                pivot_keys.push(
                    common
                        .masters()
                        .cloned()
                        .collect::<std::collections::BTreeSet<_>>(),
                );
            }
            let matrices = common.connection()?;
            if shift == 0 {
                matrix_nonzero = matrices.map(|m| m.iter().map(|r| r.len()).sum::<usize>());
            }
            for family in inventory.pinches() {
                let a = vec![1; family.propagators.len()];
                let reduced = common.reduce(&family, &a)?;
                if shift == 0 {
                    rows += 1;
                    coefficients += reduced.len();
                }
                for i in 0..a.len() {
                    let mut dotted = a.clone();
                    dotted[i] = 2;
                    let reduced = common.reduce(&family, &dotted)?;
                    if shift == 0 {
                        rows += 1;
                        coefficients += reduced.len();
                    }
                }
            }
        }
        let modular_time = start.elapsed();
        let start = Instant::now();
        let mut x = probe(0).map(Into::into);
        x[1] = Q.div(&12.into(), &23.into());
        let bank = ScalarBank::new(&catalog, Q, x, 11.into())?;
        if bank.masters().cloned().collect::<Vec<_>>() != locked.unwrap() {
            return Err(format!("{channel}: rational and modular bases differ"));
        }
        eprintln!(
            "{channel} {local_rank} local entries, {common_rank} after differentiated inter-family identities"
        );
        channels.insert(channel,json!({"scalar_sectors":catalog.len(),"rank_by_sector":rank,"pre_symmetry_IBP_rank":local_rank,"independent_master_count":common_rank,
        "routed_unit_and_single_dot_targets":rows,"nonzero_coefficients":coefficients,
        "connection_nonzero_per_axis":matrix_nonzero,"three_prime_reduction_and_connection_seconds":modular_time.as_secs_f64(),"catalog_seconds":catalogue_time.as_secs_f64(),
        "rational_basis_check_seconds":start.elapsed().as_secs_f64()}));
    }
    let [gg, qq]: [_; 2] = pivot_keys
        .try_into()
        .map_err(|_| "missing channel basis sets")?;
    channels.insert("cross_channel_basis",json!({"gg":gg.len(),"qqbar":qq.len(),"identical_common_columns":qq.intersection(&gg).count(),
        "quark_columns_requiring_a_gluon_basis_relation":qq.difference(&gg).count()}));
    channels.insert("D099_RustRed", d099()?);
    channels.insert("triangle_DE_RustRed", triangle_de()?);
    println!(
        "{}",
        serde_json::to_string_pretty(&channels).map_err(|e| e.to_string())?
    );
    Ok(())
}

#[derive(Deserialize)]
struct Tables {
    families: Vec<Value>,
}
#[derive(Deserialize)]
struct Table {
    target_order: Vec<Vec<u16>>,
    master_order: Vec<Vec<u16>>,
    examples: Vec<Oracle>,
}
#[derive(Deserialize)]
struct Oracle {
    prime: u64,
    coordinate_residues: Vec<u64>,
    all_master_coefficients: Vec<Vec<u64>>,
}

fn d099() -> Result<Value, String> {
    let fixture: Tables =
        serde_json::from_str(include_str!("../data/reductions/ibp-comparison.json"))
            .map_err(|e| e.to_string())?;
    let raw = fixture
        .families
        .into_iter()
        .find(|f| f["family"] == "gg_D099")
        .ok_or("D099 missing")?;
    let oracle: Table = serde_json::from_value(raw).map_err(|e| e.to_string())?;
    let family = Family {
        propagators: [
            ([0, 0, 0, 0], Mass::Zero),
            ([0, 0, 1, 0], Mass::Top),
            ([-1, 0, 1, 0], Mass::Top),
            ([0, 1, 0, -1], Mass::Top),
            ([0, 0, 0, -1], Mass::Top),
        ]
        .map(|(shift, mass)| Propagator { shift, mass })
        .to_vec(),
    };
    let catalog = SectorCatalog::from_families([family.clone()]);
    let mut rows = 0;
    let mut entries = 0;
    let mut rank = None;
    let mut independent = None;
    for sample in &oracle.examples {
        let f = Zp64::new(sample.prime);
        let p = &sample.coordinate_residues;
        let h = f.div(&f.nth(12.into()), &f.nth(23.into()));
        let t = |i: usize| f.sub(&f.one(), &f.to_element(p[i]));
        let x = [f.one(), h, f.to_element(p[1]), t(2), t(3), t(4), t(5)];
        let mut bank = ScalarBank::new(&catalog, f.clone(), x, f.to_element(p[0]))?;
        rank = Some(bank.masters().count());
        independent = Some(
            CommonBank::new(&catalog, f.clone(), x, f.to_element(p[0]))?
                .masters()
                .count(),
        );
        let projection: Vec<_> = oracle
            .master_order
            .iter()
            .map(|p| bank.reduce(&family, p))
            .collect::<Result<_, _>>()?;
        for (target, local) in oracle
            .target_order
            .iter()
            .zip(&sample.all_master_coefficients)
        {
            let expected = bank.reduce(&family, target)?;
            let mut received = BTreeMap::new();
            for (&residue, column) in local.iter().zip(&projection) {
                for (&c, v) in column {
                    f.add_mul_assign(
                        received.entry(c).or_insert_with(|| f.zero()),
                        v,
                        &f.to_element(residue),
                    );
                }
            }
            received.retain(|_, v| !f.is_zero(v));
            if expected != received {
                return Err(format!(
                    "D099 bank/RustRed disagreement at prime {} target {target:?}",
                    sample.prime
                ));
            }
            rows += 1;
            entries += local.len();
        }
    }
    Ok(
        json!({"target_rows_checked":rows,"original_laporta_coefficients":entries,"laporta_basis":oracle.master_order.len(),"local_cayley_rank":rank,"independent_physical_rank":independent,"independent_physical_event_prime_pairs":oracle.examples.len()}),
    )
}

#[derive(Deserialize)]
struct TriangleDe {
    basis: Vec<Vec<u16>>,
    coordinates_d_a_b: [u64; 3],
    coefficients: Vec<u64>,
    prime: u64,
}

fn triangle_de() -> Result<Value, String> {
    let fixture: Value =
        serde_json::from_str(include_str!("../data/reductions/ibp-comparison.json"))
            .map_err(|e| e.to_string())?;
    let reference: TriangleDe =
        serde_json::from_value(fixture["physical_ratio_triangle_de_probe"].clone())
            .map_err(|e| e.to_string())?;
    let f = Zp64::new(reference.prime);
    let [d, a, b] = reference.coordinates_d_a_b.map(|k| f.to_element(k));
    let rho = f.div(&f.nth(1562500.into()), &f.nth(3003289.into()));
    let family = Family {
        propagators: [
            ([0, 0, 0, 0], Mass::Zero),
            ([-1, 0, 1, 0], Mass::Top),
            ([0, 1, 0, -1], Mass::Top),
        ]
        .map(|(shift, mass)| Propagator { shift, mass })
        .to_vec(),
    };
    let catalog = SectorCatalog::from_families([family.clone()]);
    let mut bank = CommonBank::new(
        &catalog,
        f.clone(),
        [
            f.one(),
            rho,
            f.nth(11.into()),
            a,
            f.nth((-4).into()),
            f.nth((-8).into()),
            b,
        ],
        d,
    )?;
    let mapping = reference
        .basis
        .iter()
        .map(|p| {
            let v = bank.reduce(&family, p)?;
            if v.len() != 1 || !f.is_one(v.first_key_value().unwrap().1) {
                return Err("incompatible triangle master convention".to_string());
            }
            Ok(*v.first_key_value().unwrap().0)
        })
        .collect::<Result<Vec<_>, _>>()?;
    let matrices = bank.connection()?;
    let mut offset = 0;
    for axis in [1, 4] {
        for &i in &mapping {
            for &j in &mapping {
                let got = matrices[axis][i]
                    .get(&j)
                    .map(|c| f.from_element(c))
                    .unwrap_or(0);
                if got != reference.coefficients[offset] {
                    return Err(format!(
                        "triangle differential equation entry {offset}: bank {got}, RustRed {}",
                        reference.coefficients[offset]
                    ));
                }
                offset += 1;
            }
        }
    }
    Ok(
        json!({"common_masters":mapping.len(),"independent_physical_derivatives":2,"full_matrix_entries_checked":offset}),
    )
}
