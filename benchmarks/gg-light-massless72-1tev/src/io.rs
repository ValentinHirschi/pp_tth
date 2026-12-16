//! Input-pinned loader: the manifest is compiled into the binary; every file is read from ROOT/<repo-relative path>,
//! its size and SHA-256 are verified on the stored bytes, .gz files are inflated in-crate. No fallback paths.
use crate::gz::gunzip;
use crate::sha::sha256_hex;
use serde_json::Value;
use std::collections::BTreeMap;

pub const MANIFEST: &str = include_str!("../inputs/MANIFEST.json");
pub const PARTITION: &str = include_str!("../inputs/partition.json");
pub const PARTITION_SHA256: &str = "da94136f5d3c39afce7cc2dd2ad2ab20c190212b4c28a33277cb1d701b5efb8e";
pub const ANCHORS: &str = include_str!("../inputs/anchors.json");

#[derive(Clone, Default)]
pub struct IoTamper {
    pub missing: Option<String>, // X11: look for this key under a path that does not exist
    pub flip_byte: Option<String>, // X21: flip one byte of this key after reading (simulated corruption)
}

pub struct Inputs {
    pub v: BTreeMap<String, Value>,
    pub report: Vec<Value>,
    pub ok: bool,
    pub git_commit: String,
}

pub fn load_all(root: &str, t: &IoTamper) -> Inputs {
    let man: Value = serde_json::from_str(MANIFEST).expect("compiled manifest");
    let mut v = BTreeMap::new();
    let mut report = vec![];
    let mut ok = true;
    for (key, e) in man["files"].as_object().unwrap() {
        let rel = e["path"].as_str().unwrap();
        if rel.starts_with('/') || rel.split('/').any(|c| c == "..") {
            ok = false;
            report.push(serde_json::json!({"key": key, "error": "non-relative path"}));
            continue;
        }
        let path = if t.missing.as_deref() == Some(key) { format!("{root}/{rel}.missing-tamper") } else { format!("{root}/{rel}") };
        let mut bytes = match std::fs::read(&path) {
            Ok(b) => b,
            Err(_) => {
                ok = false;
                report.push(serde_json::json!({"key": key, "path": rel, "error": "missing"}));
                continue;
            }
        };
        if t.flip_byte.as_deref() == Some(key) && !bytes.is_empty() {
            let i = bytes.len() / 2;
            bytes[i] ^= 1;
        }
        let h = sha256_hex(&bytes);
        let size_ok = bytes.len() as u64 == e["size"].as_u64().unwrap();
        let sha_ok = h == e["sha256"].as_str().unwrap();
        if !(size_ok && sha_ok) {
            ok = false;
            report.push(serde_json::json!({"key": key, "path": rel, "size_ok": size_ok, "sha256_ok": sha_ok}));
            continue;
        }
        let text = if e["mode"] == "gzip-json" {
            match gunzip(&bytes) {
                Ok(b) => b,
                Err(err) => {
                    ok = false;
                    report.push(serde_json::json!({"key": key, "path": rel, "error": err}));
                    continue;
                }
            }
        } else {
            bytes
        };
        match serde_json::from_slice::<Value>(&text) {
            Ok(j) => {
                report.push(serde_json::json!({"key": key, "path": rel, "size": e["size"], "sha256": h, "inflated_bytes": text.len(), "ok": true}));
                v.insert(key.clone(), j);
            }
            Err(err) => {
                ok = false;
                report.push(serde_json::json!({"key": key, "path": rel, "error": err.to_string()}));
            }
        }
    }
    Inputs { v, report, ok, git_commit: man["git_commit"].as_str().unwrap().to_string() }
}
