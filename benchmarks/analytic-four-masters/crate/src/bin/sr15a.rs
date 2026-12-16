//! sr15a: analytic-only enclosures from an exact kinematics fixture.
//!   sr15a solve FIXTURE.json OUT.json AUDIT.json
//! Exit codes: 0 pass, 1 a control or read-back check failed, 2 usage, 3 no Symbolica licence (silent), 5 error.
#[allow(dead_code)]
#[path = "../analytic.rs"]
mod analytic;

fn main() {
    if !symbolica::license::LicenseManager::is_licensed() { std::process::exit(3); }
    let a: Vec<String> = std::env::args().collect();
    if a.len() != 5 || a[1] != "solve" { eprintln!("usage: sr15a solve FIXTURE.json OUT.json AUDIT.json"); std::process::exit(2); }
    let fx = std::fs::read(&a[2]).unwrap_or_else(|_| { eprintln!("cannot read fixture"); std::process::exit(2) });
    match analytic::solve_fixture(&fx, &a[3], &a[4]) {
        Ok(true) => {}
        Ok(false) => std::process::exit(1),
        Err(e) => { eprintln!("FAIL: {e}"); std::process::exit(5) }
    }
}
