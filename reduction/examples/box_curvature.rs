//! Prove the reconstructed heavy-box connection is flat over Q(d,s,a,b).
use pp_tth_reduction::reconstruct::{box_connection, check_connection_curvature_exact};
use serde_json::{Value, json};
use std::{env, fs, path::Path};

fn main() -> Result<(), String> {
    let args: Vec<_> = env::args().skip(1).collect();
    if args.len() != 2 {
        return Err("usage: box_curvature BOX_MAP.json PROOF.json".into());
    }
    let bytes = fs::read(&args[0]).map_err(|e| e.to_string())?;
    let map = serde_json::from_slice::<Value>(&bytes).map_err(|e| e.to_string())?;
    let names = box_connection::names();
    let names: Vec<_> = names.iter().map(String::as_str).collect();
    let mut report = check_connection_curvature_exact(&map, &names, &box_connection::AXES)?;
    report["schema"] = json!("pp-tth-native-exact-curvature-v1");
    report["map"] = json!(Path::new(&args[0]).file_name().and_then(|s| s.to_str()));
    report["map_blake3"] = json!(blake3::hash(&bytes).to_hex().as_str());
    let mut proof = serde_json::to_vec_pretty(&report).map_err(|e| e.to_string())?;
    proof.push(b'\n');
    fs::write(&args[1], proof).map_err(|e| e.to_string())?;
    println!(
        "proved {} exact entries in {} s",
        report["entries_proved_zero"], report["wall_seconds"]
    );
    Ok(())
}
