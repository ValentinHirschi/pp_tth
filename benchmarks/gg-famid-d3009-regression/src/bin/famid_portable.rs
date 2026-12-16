//! famid_portable verify FIXTURE_DIR [--out REPORT]   exact regression; exit code = lowest failing layer (0 = PASS)
//! famid_portable version
use famid_portable::*;
use std::io::Write;

fn write_new(path: &str, s: &str) -> Result<(), String> {
    use std::os::unix::fs::OpenOptionsExt;
    let mut f = std::fs::OpenOptions::new().write(true).create_new(true).mode(0o600).open(path).map_err(|e| e.kind().to_string())?;
    f.write_all(s.as_bytes()).and_then(|_| f.sync_all()).map_err(|e| e.kind().to_string())
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let usage = "usage: famid_portable verify FIXTURE_DIR [--out NEW_REPORT_PATH] | famid_portable version";
    match a.first().map(|s| s.as_str()) {
        Some("version") if a.len() == 1 => { println!("famid_portable {VERSION} fixture schema {FIXTURE_SCHEMA}"); return; }
        Some("verify") if a.len() == 2 || (a.len() == 4 && a[2] == "--out") => {}
        _ => { eprintln!("{usage}"); std::process::exit(2); }
    }
    let out = a.get(3).cloned();
    if let Some(o) = &out { if std::fs::symlink_metadata(o).is_ok() { eprintln!("--out exists (never overwritten)"); std::process::exit(2); } }
    let rep = match read_fixture_dir(std::path::Path::new(&a[1])) {
        Ok((m, files)) => verify_bytes(&m, &files),
        Err(f) => Report { failures: vec![f], info: Default::default() },
    };
    let v = rep.to_json();
    let s = serde_json::to_string_pretty(&v).unwrap() + "\n";
    if let Some(o) = &out { if let Err(e) = write_new(o, &s) { eprintln!("report not written: {e}"); std::process::exit(2); } }
    let first = v["failures"].as_array().and_then(|f| f.first()).map(|f| f.to_string()).unwrap_or_else(|| "none".into());
    println!("famid_portable {VERSION}: verdict {} exit {} first_failure {first} use_authorized false", v["verdict"].as_str().unwrap_or("?"), rep.code());
    if out.is_none() { print!("{s}"); }
    std::process::exit(rep.code());
}
