//! Provenance checks. Every embedded public data file is hashed at run time and compared with the SHA-256 of
//! the committed repository file; the native projection master order of every evaluated event is hashed and
//! must equal the committed bank's ordered key list hash, which the elementary subcrate is bound to as well.
//! Any mismatch refuses the evaluation.
use crate::{lower::Base, masters};
use qqbar_elementary as qe;
use serde_json::{Value, json};
use sha2::{Digest, Sha256};

/// SHA-256 of the committed public files (repository-relative paths).
pub const BANK_SHA256: &str = "e59da6915f1c89b0a8f00425cf84eca8f712ade9e387530d8ce2cdd94aaaeef7";
pub const FAMILIES_SHA256: &str = "634f47d80b336e5461241a5a06e0823433ad0775ef25a134afa364cba8182613";
pub const NEARBY2_OBS_SHA256: &str = "e46eedfed0f4c69c7af7f5c2460d71bd0e9b570b9205051cc43b593204da1283";
pub const NEARBY2_BORN_SHA256: &str = "913b8568c3ccec97b0866c8462ef5ad2eeadb7e7086949d60f6de41d26a3517e";

pub fn sha(b: &[u8]) -> String {
    Sha256::digest(b).iter().map(|x| format!("{x:02x}")).collect()
}

/// Same canonical compact sorted JSON as the bank key hashes.
pub fn canon(v: &Value) -> String {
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

/// Embedded data hashes (refuses on any mismatch).
pub fn data() -> Result<Value, String> {
    let files = [
        ("benchmarks/qqbar-native-amf-8192/results/scalar_bank.json", masters::BANK_JSON, BANK_SHA256),
        ("benchmarks/one-loop-families.json", masters::FAMILIES_JSON, FAMILIES_SHA256),
        ("benchmarks/qqbar-native-amf-8192/results/observables_nearby2.csv", crate::controls::NEARBY2_OBS, NEARBY2_OBS_SHA256),
        ("benchmarks/qqbar-native-amf-8192/results/born_nearby2.csv", crate::controls::NEARBY2_BORN, NEARBY2_BORN_SHA256),
    ];
    let mut m = serde_json::Map::new();
    for (path, text, want) in files {
        let got = sha(text.as_bytes());
        if got != want {
            return Err(format!("provenance refused: embedded {path} has SHA-256 {got}, expected {want}"));
        }
        m.insert(path.into(), json!(got));
    }
    Ok(Value::Object(m))
}

/// Per-event provenance block (deterministic; goes into the output).
pub fn event(b: &Base) -> Result<Value, String> {
    let data = data()?;
    let order: Vec<Value> = b.order.iter().map(|c| serde_json::to_value(c).map_err(|e| e.to_string())).collect::<Result<_, _>>()?;
    let proj = sha(canon(&Value::Array(order)).as_bytes());
    if proj != qe::graft::BANK_ORDERED_KEYS_SHA256 {
        return Err(format!("provenance refused: projection master order hash {proj} is not the bound bank key list {}", qe::graft::BANK_ORDERED_KEYS_SHA256));
    }
    let bank_list = crate::lower::with_setup(|s| Ok(s.boundary.meta["ordered_keys_sha256"].clone()))?;
    if bank_list != json!(proj) {
        return Err("provenance refused: projection master order hash differs from the loaded bank list".into());
    }
    let mut elementary = json!({"package": "qqbar-elementary", "schema": qe::SCHEMA, "bank_ordered_keys_sha256": qe::graft::BANK_ORDERED_KEYS_SHA256});
    if let Some(e) = b.graft_meta.get("elementary") {
        let binding = e.get("binding").cloned().unwrap_or(Value::Null);
        elementary["columns_0_10_key_binding_sha256"] = json!(sha(canon(&binding).as_bytes()));
        elementary["supply_object_sha256"] = b.graft_meta["graft_object_sha256"].clone();
        elementary["columns"] = e["columns"].clone();
        elementary["orders"] = e["orders"].clone();
    }
    Ok(json!({
        "package": format!("{} {}", env!("CARGO_PKG_NAME"), env!("CARGO_PKG_VERSION")),
        "data_sha256": data,
        "projection_master_order_sha256": proj,
        "elementary": elementary,
        "heavy_route": b.heavy_route,
        "transport_verified_digits": b.tr.verified_digits,
    }))
}
