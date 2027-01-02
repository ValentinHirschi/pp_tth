//! The commit of the program, for its answers.
use std::path::Path;
use std::process::Command;

fn git(arguments: &[&str]) -> Option<String> {
    let found = Command::new("git").args(arguments).output().ok().filter(|o| o.status.success())?;
    Some(String::from_utf8(found.stdout).ok()?.trim().to_owned())
}

fn main() {
    // A build without git (from an archive) can name its commit in this variable.
    println!("cargo:rerun-if-env-changed=PP_TTH_COMMIT");
    // The sources of this program, and the place where git notes every change of HEAD.
    for package in [".", "../twoloop_data", "../twoloop_grid", "../twoloop_scheme", "../factor_live", "../oneloop_live", "../quark_nl1"] {
        for name in ["src", "Cargo.toml", "Cargo.lock", "build.rs"] {
            let path = format!("{package}/{name}");
            if Path::new(&path).exists() {
                println!("cargo:rerun-if-changed={path}");
            }
        }
    }
    if let Some(log) = git(&["rev-parse", "--git-path", "logs/HEAD"]).filter(|p| Path::new(p).exists()) {
        println!("cargo:rerun-if-changed={log}");
    }
    // Only if this file belongs to that history, not if an archive lies in another one.
    let ours = git(&["ls-files", "--error-unmatch", "build.rs"]).is_some();
    let commit = std::env::var("PP_TTH_COMMIT").ok().or_else(|| git(&["rev-parse", "HEAD"]).filter(|_| ours)).unwrap_or_default();
    let good = commit.len() == 40 && commit.bytes().all(|b| b.is_ascii_hexdigit());
    let changed = ours && git(&["status", "--porcelain", "--untracked-files=no", "--", ".."]).is_none_or(|t| !t.is_empty());
    println!("cargo:rustc-env=TWOLOOP_COMMIT={}", if good { &commit } else { "" });
    println!("cargo:rustc-env=TWOLOOP_CHANGED={}", if changed { "yes" } else { "" });
}
