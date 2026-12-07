//! Export a D0409 matrix that can be solved without RustRed or a Symbolica license.
use pp_tth_reduction::d0409::campaign;
use std::path::{Path, PathBuf};

fn main() -> Result<(), String> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let out = std::env::args_os()
        .nth(1)
        .map(PathBuf::from)
        .unwrap_or_else(|| root.join("fixtures"));
    let numer =
        std::fs::read_to_string(root.join("../benchmarks/two-loop-D0409-scalar-requests.json"))
            .map_err(|e| e.to_string())?;
    let (matrix, report, pinches) = campaign(&numer)?;
    let matrix_path = out.join("two-loop-gg-d0409-ibp-rows.json");
    let mut raw = serde_json::to_vec(&matrix).map_err(|e| e.to_string())?;
    raw.push(b'\n');
    std::fs::write(&matrix_path, &raw).map_err(|e| e.to_string())?;
    let summary = serde_json::json!({"matrix_blake3":blake3::hash(&raw).to_hex().to_string(),"matrix_bytes":raw.len(),"measurement":report});
    let mut raw = serde_json::to_vec_pretty(&summary).map_err(|e| e.to_string())?;
    raw.push(b'\n');
    std::fs::write(out.join("two-loop-gg-d0409-ibp-metrics.json"), &raw)
        .map_err(|e| e.to_string())?;
    let mut raw = serde_json::to_vec(&pinches).map_err(|e| e.to_string())?;
    raw.push(b'\n');
    std::fs::write(out.join("two-loop-gg-d0409-top-pinches.json"), &raw)
        .map_err(|e| e.to_string())?;
    println!(
        "{} rows, {} columns, rank {}, {} physical targets, {} bytes",
        matrix["rows"].as_array().unwrap().len(),
        matrix["columns"].as_array().unwrap().len(),
        matrix["rank"],
        matrix["targets"].as_array().unwrap().len(),
        summary["matrix_bytes"]
    );
    Ok(())
}
