//! Bundled interface contract `data/contract.json` (compact, key-sorted, ASCII JSON; schema pp-tth-nl1-v1),
//! hash-checked at every load. The roster (8 roles, 87 stable IDs) is read from it, never from a packet.
use crate::util::sha_hex;
use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::OnceLock;

pub const CONTRACT_JSON: &str = include_str!("../data/contract.json");
pub const CONTRACT_SHA256: &str = "5fb8a336089cc8abd758fc9afd93e99992bc4580165d79787efc68f2a3b347b5";
pub const PACKET_SCHEMA: &str = "pp-tth-nl1-v1";
pub const N_IDS: usize = 87;

pub struct Contract {
    pub roster: BTreeMap<String, BTreeMap<String, String>>,
    pub a_line: String,
    pub b_line: String,
}

fn load() -> Result<Contract, String> {
    if sha_hex(CONTRACT_JSON.as_bytes()) != CONTRACT_SHA256 {
        return Err("bundled contract hash mismatch".into());
    }
    let v: Value = crate::strict::parse(CONTRACT_JSON.as_bytes())?;
    if v["schema"] != PACKET_SCHEMA {
        return Err("contract schema mismatch".into());
    }
    let mut roster = BTreeMap::new();
    let mut seen = BTreeSet::new();
    for (role, members) in v["roster"].as_object().ok_or("contract roster missing")? {
        let mut m = BTreeMap::new();
        for (id, hv) in members.as_object().ok_or("roster role not an object")? {
            let hs = hv.as_str().ok_or("roster hash not a string")?;
            if !seen.insert(id.clone()) {
                return Err(format!("contract roster: ID {id} in two roles"));
            }
            m.insert(id.clone(), hs.to_string());
        }
        roster.insert(role.clone(), m);
    }
    if seen.len() != N_IDS || roster.len() != 8 {
        return Err("contract roster size mismatch".into());
    }
    Ok(Contract { roster, a_line: v["A"].as_str().unwrap_or("").into(), b_line: v["B"].as_str().unwrap_or("").into() })
}

pub fn contract() -> &'static Contract {
    static C: OnceLock<Contract> = OnceLock::new();
    C.get_or_init(|| load().expect("bundled contract"))
}
