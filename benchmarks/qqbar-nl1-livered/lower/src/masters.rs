//! One-loop scalar masters for the q qbar family at an exact chart.
//!
//! Boundary: the git-committed (f2128c54) native RustFlow AMF scalar bank of the 33 ordered q qbar masters at
//! the archived binary64 anchor (eps^-2..eps^1, 415-bit values printed to 90 digits), embedded at compile time
//! and bound to the native basis by per-key and list SHA-256. It is a transport boundary only: the target event
//! is reached by a certified real mass ray and native measured-error transport (no event values are read).
use pp_tth::{
    families::{Inventory, ScalarSector},
    master_bank::{BankPoint, CommonBank, PhysicalConnection, SectorCatalog},
};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
use symbolica::domains::float::{Complex, Float};
use symbolica::domains::{integer::Integer, rational::Rational};
use symbolica::prelude::*;
use symbolica_amflow::{FlowOptions, LaurentExpansion, RunContext};

/// Public committed bank (repository path benchmarks/qqbar-native-amf-8192/results/scalar_bank.json).
pub const BANK_JSON: &str = include_str!("../../../qqbar-native-amf-8192/results/scalar_bank.json");
/// Public pp-tth family table (repository path benchmarks/one-loop-families.json).
pub const FAMILIES_JSON: &str = include_str!("../../../one-loop-families.json");
pub const BANK_LAST: i32 = 1;
const PARSE_BITS: u32 = 320;
/// relative floor on bank coefficients: the bank's external binary128 confirmation reached 6.3e-33.
const BANK_REL_FLOOR: f64 = 1e-32;

pub struct Boundary {
    pub catalog: SectorCatalog,
    pub columns: Vec<ScalarSector>,
    pub source: BankPoint,
    pub series: Vec<LaurentExpansion>,
    pub meta: Value,
}

fn canon(v: &Value) -> String {
    match v {
        Value::Object(m) => {
            let mut keys: Vec<&String> = m.keys().collect();
            keys.sort();
            format!("{{{}}}", keys.iter().map(|k| format!("{}:{}", serde_json::to_string(k).unwrap(), canon(&m[*k]))).collect::<Vec<_>>().join(","))
        }
        Value::Array(a) => format!("[{}]", a.iter().map(canon).collect::<Vec<_>>().join(",")),
        _ => serde_json::to_string(v).unwrap(),
    }
}
fn sha(s: &str) -> String {
    Sha256::digest(s.as_bytes()).iter().map(|x| format!("{x:02x}")).collect()
}
fn rat(v: &Value) -> Result<Rational, String> {
    let s = v.as_str().ok_or("bank: rational string expected")?;
    let (p, q) = s.split_once('/').ok_or("bank: p/q expected")?;
    let p: Integer = p.parse().map_err(|_| "bank: numerator")?;
    let q: Integer = q.parse().map_err(|_| "bank: denominator")?;
    Ok(Rational::from((p, q)))
}
fn fl(v: &Value) -> Result<Float, String> {
    Float::parse(v.as_str().ok_or("bank: decimal string expected")?, Some(PARSE_BITS))
}

impl Boundary {
    pub fn load() -> Result<Boundary, String> {
        let table: Value = serde_json::from_str(FAMILIES_JSON).map_err(|e| e.to_string())?;
        let inventory: Inventory = serde_json::from_value(table["channels"]["qqbar"]["inventory"].clone()).map_err(|e| e.to_string())?;
        let catalog = SectorCatalog::new(&inventory);
        let bank: Value = serde_json::from_str(BANK_JSON).map_err(|e| e.to_string())?;
        if bank["schema"] != json!("pp-tth/qqbar-native-amf-8192/scalar-bank/1") || bank["channel"] != json!("qqbar") {
            return Err("bank schema/channel mismatch".into());
        }
        let pt = &bank["point"];
        let coords = pt["coordinates"].as_array().ok_or("bank coordinates")?;
        let names = ["s12", "t13", "t14", "t23", "t24"];
        let mut c: Vec<Rational> = vec![];
        for (k, n) in names.iter().enumerate() {
            if coords[k]["coordinate"] != json!(n) {
                return Err("bank coordinate order".into());
            }
            c.push(rat(&coords[k]["binary64_anchor_exact"])?);
        }
        let source = BankPoint { higgs_mass_squared: rat(&pt["h_exact"])?, coordinates: [c[0].clone(), c[1].clone(), c[2].clone(), c[3].clone(), c[4].clone()] };
        let invariants = std::array::from_fn(|i| match i {
            0 => Rational::from(1),
            1 => source.higgs_mass_squared.clone(),
            _ => source.coordinates[i - 2].clone(),
        });
        let columns = CommonBank::new(&catalog, Q, invariants, Rational::from((17, 5))).map_err(|e| e.to_string())?.masters().cloned().collect::<Vec<_>>();
        let data = bank["masters_data"].as_array().ok_or("masters_data")?;
        if data.len() != columns.len() {
            return Err(format!("bank has {} masters, native basis {}", data.len(), columns.len()));
        }
        let mut keys = vec![];
        let mut series = vec![];
        for (j, col) in columns.iter().enumerate() {
            let key = serde_json::to_value(col).map_err(|e| e.to_string())?;
            let h = sha(&canon(&key));
            let d = &data[j];
            if d["column"] != json!(j) || d["key_sha256"] != json!(h) {
                return Err(format!("bank column {j} key hash does not match the native basis: refusing"));
            }
            keys.push(key);
            let mut e = LaurentExpansion {
                coefficients: BTreeMap::new(),
                comparison_errors: BTreeMap::new(),
                verified_digits: Some(12),
                working_bits: PARSE_BITS,
                samples: 0,
                validation_samples: 0,
                refinements: 1,
            };
            for p in -2..=BANK_LAST {
                let o = &d["orders"][p.to_string()];
                let re = fl(&o["re"])?;
                let im = fl(&o["im"])?;
                let mag = (re.to_f64().abs()).max(im.to_f64().abs());
                let ce = o["comparison_error"].as_str().ok_or("comparison_error")?.parse::<f64>().map_err(|e| e.to_string())?;
                let err = ce.max(BANK_REL_FLOOR * mag);
                e.coefficients.insert(p, Complex::new(re, im));
                e.comparison_errors.insert(p, Float::with_val(PARSE_BITS, err));
            }
            series.push(e);
        }
        let list = sha(&canon(&Value::Array(keys)));
        if bank["ordered_keys_sha256"] != json!(list) {
            return Err("bank ordered key list hash mismatch: refusing".into());
        }
        let meta = json!({"boundary":"git f2128c54 benchmarks/qqbar-native-amf-8192/results/scalar_bank.json (native RustFlow AMF, 415 bits, 90-digit print)",
            "bank_json_sha256": sha(BANK_JSON), "ordered_keys_sha256": list, "masters": columns.len(), "orders": [-2, BANK_LAST],
            "coefficient_error": format!("max(stored AMF comparison error, {BANK_REL_FLOOR:e} x |coefficient|)")});
        Ok(Boundary { catalog, columns, source, series, meta })
    }
}

pub struct Transported {
    pub depth: i32,
    pub shear_max: i32,
    /// coefficients[w][j], order w-2
    pub series: Vec<LaurentExpansion>,
    pub verified_digits: u32,
    pub meta: Value,
}

/// Certified mass ray from the bank anchor to `target`; transported masters through the largest order the
/// bank depth supports (bank last - epsilon shear), capped at `want`.
pub fn transport(b: &Boundary, target: &BankPoint, want: i32) -> Result<Transported, String> {
    let t = std::time::Instant::now();
    let (connection, certificate) =
        PhysicalConnection::certified_mass_ray(&b.catalog, b.source.clone(), target, None).map_err(|e| format!("mass ray: {e}"))?;
    let construction = t.elapsed().as_secs_f64();
    if connection.masters != b.columns {
        return Err("mass-changing differential equation permuted the scalar master basis".into());
    }
    let shear_max = connection.epsilon_shear.iter().copied().max().unwrap_or(0);
    let shear_vec = connection.epsilon_shear.clone();
    let depth = want.min(BANK_LAST - shear_max);
    if depth < -2 {
        return Err(format!("bank depth {BANK_LAST} cannot support any order with epsilon shear {shear_max}"));
    }
    let options = FlowOptions { digits: 2, guard_digits: 16, workers: 1, ..Default::default() };
    let context = RunContext::default();
    let t = std::time::Instant::now();
    let bank = connection.prepare_supplied(&b.source, &b.columns, b.series.clone(), depth, &options, &context).map_err(|e| format!("prepare_supplied: {e}"))?;
    let preparation = t.elapsed().as_secs_f64();
    let t = std::time::Instant::now();
    let sol = bank.evaluate_at_with_measured_errors(target, &options, &context).map_err(|e| format!("transport: {e}"))?;
    let transport = t.elapsed().as_secs_f64();
    let mut series = vec![];
    for j in 0..b.columns.len() {
        let mut e = LaurentExpansion {
            coefficients: BTreeMap::new(),
            comparison_errors: BTreeMap::new(),
            verified_digits: Some(sol.verified_digits),
            working_bits: sol.working_bits,
            samples: 0,
            validation_samples: 0,
            refinements: 1,
        };
        for (w, row) in sol.coefficients.iter().enumerate() {
            e.coefficients.insert(w as i32 - 2, row[j].clone());
            e.comparison_errors.insert(w as i32 - 2, sol.errors[w][j].clone());
        }
        series.push(e);
    }
    let meta = json!({"route":"certified real mass ray (five invariants and h vary together) from the bank anchor to the exact event chart",
        "epsilon_shear_max": shear_max, "epsilon_shear": shear_vec, "transported_last_per_column": avail_last(&series), "transported_last_order": depth, "requested_last_order": want,
        "verified_digits": sol.verified_digits, "working_bits": sol.working_bits, "accepted_charts": sol.diagnostics.steps,
        "real_contour_certificate": certificate,
        "seconds": {"connection_construction": construction, "bind_and_kernel": preparation, "transport": transport}});
    Ok(Transported { depth, shear_max, series, verified_digits: sol.verified_digits, meta })
}

/// Per column: largest k such that every order -2..=k carries both a coefficient and an error (-3 if none).
pub fn avail_last(series: &[LaurentExpansion]) -> Vec<i32> {
    series
        .iter()
        .map(|e| {
            let mut k = -3;
            while e.coefficients.contains_key(&(k + 1)) && e.comparison_errors.contains_key(&(k + 1)) {
                k += 1;
            }
            k
        })
        .collect()
}

/// Cells (column, order) demanded by `need` but absent (coefficient or error) from `series`.
pub fn missing_cells(need: &[Option<i32>], series: &[LaurentExpansion]) -> Vec<(usize, i32)> {
    let av = avail_last(series);
    let mut out = vec![];
    for (j, n) in need.iter().enumerate() {
        if let Some(n) = n {
            for k in (av[j] + 1)..=*n {
                out.push((j, k));
            }
        }
    }
    out
}
