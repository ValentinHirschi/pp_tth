//! Bind benchmark denominators to exact loop momenta in a native HEPKit graph inventory.
use pp_tth_reduction::two_loop_nf::graph::inventory_report;
use std::{fs, path::PathBuf};
fn main() -> Result<(), String> {
    let mut args = std::env::args_os().skip(1);
    let out = PathBuf::from(
        args.next()
            .ok_or("usage: two_loop_match output.json inventory.jsonl ...")?,
    );
    let inputs: Vec<_> = args
        .map(|p| fs::read_to_string(p).map_err(|e| e.to_string()))
        .collect::<Result<_, _>>()?;
    if inputs.is_empty() {
        return Err("at least one native inventory is required".into());
    }
    let report = inventory_report(&inputs)?;
    if report["checked_unique_graphs"] == 0 {
        return Err("native input contained no graph records".into());
    }
    let tmp = out.with_extension(format!("tmp-{}", std::process::id()));
    fs::write(
        &tmp,
        serde_json::to_vec_pretty(&report).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    fs::rename(tmp, out).map_err(|e| e.to_string())
}
