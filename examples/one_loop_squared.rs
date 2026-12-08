//! Export the complex colour-resolved one-loop helicity amplitudes behind the
//! one-loop squared component |M^(1)|^2 (see ONE_LOOP_SQUARED.md).
//!
//! This is NOT the two-loop interference 2 Re<M^(0)|M^(2)>. It writes amplitudes only;
//! `one_loop_squared/archive_squared.py` compacts them into the archived fixtures and
//! `one_loop_squared/replay_squared.py` forms the squares.
//!
//! Scalar sources are independent of the native AMF transport of the full channel:
//!   * archived 500 GeV point: OneLOop ordered scalar bank (eps^-2..eps^0 for every master,
//!     eps^1..eps^3 for tadpoles and bubbles) -> M^(1) through eps^0 only;
//!   * authors' 1 TeV point: Buccioni et al. AMFlow masters fitted through eps^3
//!     (`master-bank-<ch>-conditioned-values.json`, archived gzipped in
//!     one_loop_squared/fixtures) with the elementary positive orders overlaid
//!     -> M^(1) through eps^2;
//!   * per-flavour closed light-quark loop L (bare and renormalized) through eps^2 from
//!     LightQuarkCalculator (massless bubble, RustFlow), with the Born colour amplitudes.
//!
//! usage: one_loop_squared OUT_DIR [--masters DIR] [--light-cache DIR]
//!   --masters      directory holding master-bank-{qqbar,gg}-conditioned-values.json
//!                  (default: OUT_DIR/masters, as unpacked by one_loop_squared/export_squared.sh)
//!   --light-cache  massless-bubble boundary cache (default: OUT_DIR/light-boundary-cache)
//!
//! Run inside the per-user Symbolica permit with one thread, e.g.
//!   RAYON_NUM_THREADS=1 flock "/tmp/pp-tth-symbolica-$UID.lock" \
//!     target/release/examples/one_loop_squared OUT_DIR
//! Recorded paths are relative to the repository or to OUT_DIR; inputs carry SHA-256.
#[allow(dead_code)]
#[path = "support/full_comparison.rs"]
mod full_comparison;
#[allow(dead_code)]
#[path = "support/ordered_scalar_bank.rs"]
mod ordered_scalar_bank;

use full_comparison::{Publication, physical_events_with_charts, published_event};
use ordered_scalar_bank::OrderedBank;
use pp_tth::{
    calculator::LightQuarkCalculator,
    families::{Channel, ScalarSector},
    kinematics::PhaseSpacePoint,
    master_bank::BankPoint,
    virtual_amplitude::{VirtualProcess, VirtualProjection},
};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    collections::BTreeMap,
    fs,
    path::{Path, PathBuf},
    time::Instant,
};
use symbolica::domains::float::RealLike;
use symbolica_amflow::{LaurentExpansion, Precision};

const ROOT: &str = env!("CARGO_MANIFEST_DIR");

fn sha256(path: &Path) -> Result<String, String> {
    let bytes = fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(format!("{:x}", Sha256::digest(bytes)))
}

/// Repository-relative description of an input file with its content hash.
fn described(path: &Path, label: &str) -> Result<Value, String> {
    let shown = path
        .strip_prefix(ROOT)
        .map(|p| p.display().to_string())
        .unwrap_or_else(|_| label.to_owned());
    Ok(json!({"path": shown, "sha256": sha256(path)?}))
}

fn verified_digits(error: f64, magnitude: f64) -> u32 {
    if error == 0.0 {
        45
    } else {
        (-(error / magnitude.max(1.0)).log10()).floor().clamp(0.0, 45.0) as u32
    }
}

/// Authors-point masters fitted through eps^3 with their absolute errors.
fn conditioned_series(
    path: &Path,
    masters: &[ScalarSector],
) -> Result<(Vec<LaurentExpansion>, Value), String> {
    let v: Value = serde_json::from_str(&fs::read_to_string(path).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    let rows = v["master_rows"].as_array().ok_or("missing master_rows")?;
    if rows.len() != masters.len() {
        return Err(format!("{} rows for {} masters", rows.len(), masters.len()));
    }
    let p = Precision::decimal(50).map_err(|e| e.to_string())?;
    let mut out = Vec::new();
    for (j, row) in rows.iter().enumerate() {
        let key: ScalarSector =
            serde_json::from_value(row["key"].clone()).map_err(|e| e.to_string())?;
        if key != masters[j] {
            return Err(format!("conditioned master {j} differs from the native order"));
        }
        let mut data = LaurentExpansion {
            coefficients: BTreeMap::new(),
            comparison_errors: BTreeMap::new(),
            verified_digits: None,
            working_bits: p.bits,
            samples: 0,
            validation_samples: 0,
            refinements: 1,
        };
        for c in row["coefficients"].as_array().ok_or("missing coefficients")? {
            let power = c["power"].as_i64().ok_or("power")? as i32;
            let s = |k: &str| c[k].as_str().ok_or(format!("missing {k}")).map(str::to_owned);
            let z = p.parse(&s("re")?, &s("im")?).map_err(|e| e.to_string())?;
            let sigma = p.parse(&s("absolute_error")?, "0").map_err(|e| e.to_string())?.re;
            let digits = verified_digits(sigma.to_f64(), p.norm(&z).to_f64());
            data.verified_digits = Some(data.verified_digits.map_or(digits, |x| x.min(digits)));
            data.coefficients.insert(power, z);
            data.comparison_errors.insert(power, sigma);
        }
        out.push(data);
    }
    let meta = json!({
        "file": described(path, &format!("masters/{}", path.file_name().and_then(|n| n.to_str()).unwrap_or("?")))?,
        "fit_highest_power": v["fit_highest_power"],
        "minimum_digits_by_order": v["minimum_digits_by_order"],
        "max_relative_uncertainty_by_order": v["max_relative_uncertainty_by_order"],
        "uncertainty": v["uncertainty"],
        "source": v["source"], "repository": v["repository"], "original_sha256": v["original_sha256"],
        "scheme": v["scheme"],
    });
    Ok((out, meta))
}

fn demand(weights: &VirtualProjection, series: &[LaurentExpansion]) -> (Value, Value) {
    let need = weights.required_master_orders();
    let mut missing = BTreeMap::new();
    let mut by_lines: BTreeMap<usize, (usize, usize)> = BTreeMap::new();
    for (i, n) in need.iter().enumerate() {
        if let Some(k) = n {
            let lines = weights.master_order()[i].masses.len();
            let absent: Vec<i32> =
                (-2..=*k).filter(|eps| !series[i].coefficients.contains_key(eps)).collect();
            let e = by_lines.entry(lines).or_default();
            e.0 += 1;
            if !absent.is_empty() {
                e.1 += 1;
                missing.insert(
                    i,
                    json!({"lines": lines, "required_through": k, "missing_orders": absent}),
                );
            }
        }
    }
    let summary: BTreeMap<String, Value> = by_lines
        .into_iter()
        .map(|(l, (used, miss))| {
            (format!("{l}_lines"), json!({"used_columns": used, "columns_missing_orders": miss}))
        })
        .collect();
    (json!(missing), json!(summary))
}

fn channel_name(ch: Channel) -> &'static str {
    match ch {
        Channel::Gg => "gg",
        Channel::Qqbar => "qqbar",
    }
}

struct Event {
    name: &'static str,
    point: PhaseSpacePoint,
    at: BankPoint,
    mu_squared: f64,
}

fn write_json(path: &Path, doc: &Value) -> Result<(), String> {
    fs::write(path, serde_json::to_string(doc).map_err(|e| e.to_string())?)
        .map_err(|e| format!("{}: {e}", path.display()))
}

fn main() -> Result<(), String> {
    let mut args = std::env::args().skip(1);
    let usage = "usage: one_loop_squared OUT_DIR [--masters DIR] [--light-cache DIR]";
    let out = PathBuf::from(args.next().ok_or(usage)?);
    let mut masters = out.join("masters");
    let mut cache = out.join("light-boundary-cache");
    while let Some(flag) = args.next() {
        let value = PathBuf::from(args.next().ok_or(usage)?);
        match flag.as_str() {
            "--masters" => masters = value,
            "--light-cache" => cache = value,
            _ => return Err(usage.into()),
        }
    }
    fs::create_dir_all(&out).map_err(|e| e.to_string())?;
    let oracle = Path::new(ROOT).join("benchmarks/oracle");
    let bank = OrderedBank::load(&oracle)?;
    let publication = Publication::load()?;
    let archived = physical_events_with_charts()?
        .into_iter()
        .find(|(n, _, _)| n == "archived")
        .ok_or("missing archived event")?;
    let (authors_at, authors_point) = published_event()?;
    let events = [
        Event { name: "archived", point: archived.1, at: archived.2, mu_squared: 1.0 },
        Event {
            name: "authors",
            point: authors_point,
            at: authors_at,
            mu_squared: publication.mu.powi(2),
        },
    ];
    let mut timing = BTreeMap::new();
    let total = Instant::now();

    // Light-quark loop and Born colour amplitudes (per flavour, n_light = 1).
    let t = Instant::now();
    let light = LightQuarkCalculator::with_cache(&cache)?;
    timing.insert("light_boundary_seconds".to_owned(), json!(t.elapsed().as_secs_f64()));
    timing.insert("light_boundary_reused_from_cache".to_owned(), json!(light.reused_boundary()));
    for e in &events {
        let t = Instant::now();
        let q = light.evaluate(&e.point, e.mu_squared, 1)?;
        let g = light.evaluate_gg(&e.point, e.mu_squared, 1)?;
        timing.insert(format!("light_{}_seconds", e.name), json!(t.elapsed().as_secs_f64()));
        let doc = json!({"point": e.name, "mu_squared": e.mu_squared,
            "momenta": e.point.momenta(), "top_mass": e.point.top_mass(), "higgs_mass": e.point.higgs_mass(),
            "qqbar": q, "gg": g});
        write_json(&out.join(format!("light_{}.json", e.name)), &doc)?;
        eprintln!("light-quark loop at {} done", e.name);
    }

    let mut inputs = BTreeMap::new();
    for f in ["ordered_scalar_bank.csv", "ordered_scalar_errors.csv", "ordered_elementary_positive.csv"] {
        inputs.insert(f.to_owned(), described(&oracle.join(f), f)?);
    }
    for ch in [Channel::Qqbar, Channel::Gg] {
        let name = channel_name(ch);
        let t = Instant::now();
        let process = VirtualProcess::new(ch)?;
        timing.insert(format!("{name}_compile_seconds"), json!(t.elapsed().as_secs_f64()));
        for e in &events {
            let t = Instant::now();
            // Requirement listing for the complete depth eps^2.
            let deep = process.project_at(&e.point, 2)?;
            let needed = deep.highest_master_power_needed();
            let (series, source_meta) = if e.name == "archived" {
                (
                    bank.series("archived", name, deep.master_order())?,
                    json!({
                        "bank": inputs["ordered_scalar_bank.csv"],
                        "errors": inputs["ordered_scalar_errors.csv"],
                        "positive": inputs["ordered_elementary_positive.csv"],
                        "source": "OneLOop 3.6 binary128 ordered scalars eps^-2..0; Feynman-parameter tadpole/bubble eps^1..3"}),
                )
            } else {
                let path = masters.join(format!("master-bank-{name}-conditioned-values.json"));
                let (mut s, meta) = conditioned_series(&path, deep.master_order())?;
                let replaced =
                    bank.supplement_elementary("authors", name, deep.master_order(), &mut s, needed)?;
                (s, json!({"conditioned": meta, "positive": inputs["ordered_elementary_positive.csv"],
                    "elementary_positive_cells_replaced": replaced}))
            };
            let (missing_deep, summary_deep) = demand(&deep, &series);
            let complete_last = if missing_deep.as_object().is_some_and(|m| m.is_empty()) {
                2
            } else {
                let mut last = -3;
                for l in (-2..=1).rev() {
                    let w = process.project_at(&e.point, l)?;
                    let (m, _) = demand(&w, &series);
                    if m.as_object().is_some_and(|m| m.is_empty()) {
                        last = l;
                        break;
                    }
                }
                last
            };
            if complete_last < -2 {
                return Err(format!("{name}/{}: no complete order", e.name));
            }
            let weights =
                if complete_last == 2 { deep } else { process.project_at(&e.point, complete_last)? };
            let source_name = if e.name == "archived" {
                "OneLOop ordered scalars with Feynman-parameter elementary positive orders"
            } else {
                "Buccioni et al. AMFlow masters fitted through eps^3 (conditioned) with independent elementary positive orders"
            };
            let result = weights.assemble_supplied(
                &e.at,
                weights.master_order(),
                &series,
                source_name,
                e.mu_squared,
            )?;
            timing.insert(
                format!("{name}_{}_projection_seconds", e.name),
                json!(t.elapsed().as_secs_f64()),
            );
            let doc = json!({
                "component": "one_loop_squared amplitude input",
                "channel": name, "point": e.name, "mu_squared": e.mu_squared,
                "momenta": e.point.momenta(), "top_mass": e.point.top_mass(), "higgs_mass": e.point.higgs_mass(),
                "complete_through_epsilon_power": complete_last,
                "requirements_for_epsilon_2": {"highest_master_power_needed": needed,
                    "missing_columns": missing_deep, "by_propagator_count": summary_deep},
                "scalar_source": source_meta,
                "result": result,
            });
            write_json(&out.join(format!("full_{name}_{}.json", e.name)), &doc)?;
            eprintln!("{name}/{} complete through eps^{complete_last}", e.name);
        }
    }
    timing.insert("total_seconds".to_owned(), json!(total.elapsed().as_secs_f64()));
    fs::write(
        out.join("export_timing.json"),
        serde_json::to_string_pretty(&json!(timing)).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    Ok(())
}
