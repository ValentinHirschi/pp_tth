use pp_tth_reduction::d0409::e12::audit;
fn main() -> Result<(), String> {
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    if args.len() != 2 {
        return Err("usage: d0409_e12_native expanded-daughters.json validation.json".into());
    }
    let raw = std::fs::read_to_string(&args[0]).map_err(|e| e.to_string())?;
    let out = audit(&raw)?;
    let mut bytes = serde_json::to_vec_pretty(&out).map_err(|e| e.to_string())?;
    bytes.push(b'\n');
    std::fs::write(&args[1], bytes).map_err(|e| e.to_string())?;
    println!("{}", out["runs"]);
    Ok(())
}
