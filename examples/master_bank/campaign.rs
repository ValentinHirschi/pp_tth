//! Compare native signed-power reductions to independent routed RustRed tables.
use pp_tth::{
    families::{Family, Inventory},
    master_bank::{CommonBank, SectorCatalog},
    numerator::Coordinate,
};
use serde::Deserialize;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::time::Instant;
use symbolica::prelude::*;

#[derive(Deserialize)]
#[serde(rename_all = "snake_case")]
enum Slot {
    Propagator(usize),
    Isp(usize),
}
#[derive(Deserialize)]
struct Doc {
    family: Family,
    family_index: usize,
    integral_slots: [Slot; 5],
    routes: Vec<(String, String, String)>,
    physical_or_envelope_targets: usize,
    masters: Vec<Vec<i16>>,
    targets: Vec<Vec<i16>>,
    tables: Vec<Probe>,
}
#[derive(Deserialize)]
struct Probe {
    prime: u64,
    residues: [u64; 7],
    values: Vec<Vec<u64>>,
    sample_seconds: f64,
}

pub fn compare(input: &Value, path: &Path) -> Result<Value, String> {
    let inv: Inventory = serde_json::from_value(input["channels"]["gg"]["inventory"].clone())
        .map_err(|e| e.to_string())?;
    let catalog = SectorCatalog::new(&inv);
    let mut banks = BTreeMap::new();
    let mut files: Vec<PathBuf> = if path.is_file() {
        vec![path.into()]
    } else {
        std::fs::read_dir(path)
            .map_err(|e| e.to_string())?
            .filter_map(|r| r.ok().map(|e| e.path()))
            .filter(|p| {
                p.file_stem()
                    .and_then(|s| s.to_str())
                    .and_then(|s| s.strip_prefix("actual-"))
                    .is_some_and(|s| s.parse::<usize>().is_ok())
                    && p.extension().is_some_and(|s| s == "json")
            })
            .collect()
    };
    files.sort();
    if files.is_empty() {
        return Err("no routed RustRed campaign files".into());
    }
    let (mut actual, mut with_controls, mut rows, mut elements) = (0, 0, 0, 0);
    let (mut laporta_seconds, mut bank_seconds) = (0., 0.);
    let mut covered = BTreeSet::new();
    let mut families = BTreeSet::new();
    let mut worst = (0.0, 0usize);
    for file in files {
        let doc: Doc = serde_json::from_slice(&std::fs::read(&file).map_err(|e| e.to_string())?)
            .map_err(|e| format!("{file:?}: {e}"))?;
        if !families.insert(doc.family_index) {
            return Err(format!("duplicate family {}", doc.family_index));
        }
        actual += doc.physical_or_envelope_targets;
        with_controls += doc.targets.len();
        covered.extend(
            doc.routes
                .iter()
                .map(|(ch, _, id)| (ch.clone(), id.clone())),
        );
        let slots = doc.integral_slots.map(|s| match s {
            Slot::Propagator(i) => Coordinate::Propagator(i),
            Slot::Isp(i) => Coordinate::Isp(i),
        });
        for sample in doc.tables {
            let f = Zp64::new(sample.prime);
            let signature = (sample.prime, sample.residues);
            if !banks.contains_key(&signature) {
                let [d, h, s, t13, t14, t23, t24] = sample.residues.map(|v| f.to_element(v));
                let b =
                    CommonBank::new(&catalog, f.clone(), [f.one(), h, s, t13, t14, t23, t24], d)?;
                banks.insert(signature, b);
            }
            let bank = banks.get_mut(&signature).unwrap();
            let start = Instant::now();
            let local = doc
                .masters
                .iter()
                .map(|p| bank.reduce_target(&doc.family, &slots, p))
                .collect::<Result<Vec<_>, _>>()?;
            for (p, laporta) in doc.targets.iter().zip(&sample.values) {
                let ans = bank.reduce_target(&doc.family, &slots, p)?;
                let mut expected = BTreeMap::new();
                if laporta.len() != local.len() {
                    return Err("truncated RustRed target row".into());
                }
                for (&a, vector) in laporta.iter().zip(&local) {
                    for (&j, v) in vector {
                        f.add_mul_assign(
                            expected.entry(j).or_insert_with(|| f.zero()),
                            &f.to_element(a),
                            v,
                        );
                    }
                }
                expected.retain(|_, v| !f.is_zero(v));
                if expected != ans {
                    let difference = expected
                        .keys()
                        .chain(ans.keys())
                        .find(|k| expected.get(k) != ans.get(k))
                        .unwrap();
                    let show = |v: Option<&FiniteFieldElement<u64>>| {
                        v.map(|x| f.from_element(x)).unwrap_or(0)
                    };
                    return Err(format!(
                        "family {} signed {p:?}, prime {}, sample {:?}, global column {difference}: covariant {}, RustRed {}",
                        doc.family_index,
                        sample.prime,
                        sample.residues,
                        show(ans.get(difference)),
                        show(expected.get(difference))
                    ));
                }
                rows += 1;
                elements += laporta.len();
            }
            if sample.values.len() != doc.targets.len() {
                return Err("truncated RustRed target table".into());
            }
            let dt = start.elapsed().as_secs_f64();
            bank_seconds += dt;
            laporta_seconds += sample.sample_seconds;
            if dt > worst.0 {
                worst = (dt, doc.family_index);
            }
        }
    }
    Ok(
        json!({"families":families.len(),"channel_graphs":covered.len(),"native_unique_per_family_targets":actual,
        "target_rows_with_controls":with_controls,"distinct_prime_kinematic_points":banks.len(),"target_rows_validated":rows,
        "laporta_matrix_elements_before_projection":elements,"covariant_validation_seconds_including_column_projection":bank_seconds,
        "laporta_selected_row_elimination_seconds":laporta_seconds,"largest_covariant_table_seconds":worst.0,"largest_covariant_table_family":worst.1}),
    )
}
