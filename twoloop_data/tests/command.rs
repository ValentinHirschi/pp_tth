//! The commands as a user types them.
use std::io::Write;
use std::process::{Command, Output, Stdio};

fn run(place: &std::path::Path, arguments: &[&str], input: &str) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_twoloop-data"))
        .args(arguments)
        .env("PP_TTH_DATA_DIR", place)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(input.as_bytes()).unwrap();
    child.wait_with_output().unwrap()
}

#[test]
fn pack_install_status_verify() {
    let folder = std::env::temp_dir().join(format!("twoloop-data-command-{}", std::process::id()));
    let (source, place, tar) = (folder.join("source"), folder.join("place"), folder.join("part.tar"));
    std::fs::create_dir_all(source.join("loops/a")).unwrap();
    std::fs::write(source.join("loops/a/one"), "1").unwrap();
    std::fs::write(source.join("loops/a/two"), "22").unwrap();
    let tar = tar.to_str().unwrap();

    // the list of files from standard input
    let packed = run(&place, &["pack", source.to_str().unwrap(), "small", tar, "-"], "loops/a/one\nloops/a/two\n");
    assert!(packed.status.success(), "{}", String::from_utf8_lossy(&packed.stderr));
    let part: serde_json::Value = serde_json::from_slice(&packed.stdout).unwrap();

    let wrong = run(&place, &["install", tar, "--sha256", &"0".repeat(64)], "");
    assert_eq!(wrong.status.code(), Some(2));
    assert!(!place.join("loops").exists());
    let good = run(&place, &["install", tar, "--sha256", part["sha256"].as_str().unwrap()], "");
    assert!(good.status.success(), "{}", String::from_utf8_lossy(&good.stderr));
    assert_eq!(std::fs::read_to_string(place.join("loops/a/two")).unwrap(), "22");

    // from a folder of this machine that brings its own list
    let mut listed = part.clone();
    listed["about"] = "a small part".into();
    listed["channels"] = serde_json::json!(["gg"]);
    std::fs::write(folder.join("release-list.json"), serde_json::json!({ "format": "pp_tth-release-1", "url": "", "parts": [listed] }).to_string()).unwrap();
    let second = folder.join("second");
    let address = format!("file://{}", folder.display());
    let fetched = run(&second, &["fetch", "--channel", "gg", "--url", &address], "");
    assert!(fetched.status.success(), "{}", String::from_utf8_lossy(&fetched.stderr));
    assert_eq!(std::fs::read_to_string(second.join("loops/a/one")).unwrap(), "1");
    assert!(std::path::Path::new(tar).exists(), "the copy stays as it is");

    let status: serde_json::Value = serde_json::from_slice(&run(&place, &["status", "--json"], "").stdout).unwrap();
    assert!(status["parts"].as_array().unwrap().iter().any(|p| p["part"] == "small" && p["files"] == 2));
    assert!(run(&place, &["verify", "--deep"], "").status.success());
    std::fs::write(place.join("loops/a/two"), "23").unwrap();
    assert_eq!(run(&place, &["verify"], "").status.code(), Some(1));
    assert_eq!(run(&place, &["verify", "--no-such-option"], "").status.code(), Some(2));
    std::fs::remove_dir_all(&folder).unwrap();
}

/// A new form of a part takes its old files away, but not an index that own nodes can name.
#[test]
fn an_index_of_integrals_stays() {
    let folder = std::env::temp_dir().join(format!("twoloop-data-index-{}", std::process::id()));
    let (source, place, tar) = (folder.join("source"), folder.join("place"), folder.join("part.tar"));
    for name in ["slots/old", "slots/new", "loops/a/old", "loops/a/new"] {
        std::fs::create_dir_all(source.join(name).parent().unwrap()).unwrap();
        std::fs::write(source.join(name), name).unwrap();
    }
    for age in ["old", "new"] {
        let list = format!("slots/{age}\nloops/a/{age}\n");
        let packed = run(&place, &["pack", source.to_str().unwrap(), "small", tar.to_str().unwrap(), "-"], &list);
        let part: serde_json::Value = serde_json::from_slice(&packed.stdout).unwrap();
        let done = run(&place, &["install", tar.to_str().unwrap(), "--sha256", part["sha256"].as_str().unwrap()], "");
        assert!(done.status.success(), "{}", String::from_utf8_lossy(&done.stderr));
        std::fs::remove_file(&tar).unwrap();
    }
    assert!(place.join("loops/a/new").exists() && !place.join("loops/a/old").exists());
    assert!(place.join("slots/new").exists() && place.join("slots/old").exists());
    std::fs::remove_dir_all(&folder).unwrap();
}
