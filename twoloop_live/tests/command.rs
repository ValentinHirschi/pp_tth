//! What the program refuses before it needs any data.
use std::io::Write;
use std::process::{Command, Stdio};

fn ask(request: &str) -> (Option<i32>, String, String) {
    let mut program = Command::new(env!("CARGO_BIN_EXE_twoloop-live"));
    let program = program.stdin(Stdio::piped()).stdout(Stdio::piped()).stderr(Stdio::piped());
    let mut child = program.spawn().unwrap();
    child.stdin.take().unwrap().write_all(request.as_bytes()).unwrap();
    let out = child.wait_with_output().unwrap();
    let text = |x: Vec<u8>| String::from_utf8(x).unwrap();
    (out.status.code(), text(out.stdout), text(out.stderr))
}

fn refused(rest: &str, why: &str) {
    let (code, out, error) = ask(&format!("{{\"charts\": [\"qqbar\"], {rest}}}"));
    assert_eq!(code, Some(3), "{rest}: {error}");
    assert!(out.is_empty(), "{rest}: an answer beside the refusal");
    assert!(error.contains(why), "{rest}: {error}");
}

const N600: &str = r#""invariants": ["12", "-147/50", "-19/5", "-399/100", "-73/25"]"#;

#[test]
fn other_masses_are_refused_also_with_invariants() {
    refused(&format!("{N600}, \"higgs_mass\": 126"), "m_H/m_t");
    refused(&format!("{N600}, \"top_mass\": 172.5"), "m_H/m_t");
    refused(&format!("{N600}, \"higgs_mass\": 0"), "m_H/m_t");
}

#[test]
fn what_is_no_event_and_what_is_no_word() {
    refused(r#""invariants": ["5", "-1", "-1", "-1", "-1"]"#, "threshold");
    refused(r#""invariants": ["12", "x", "-1", "-1", "-1"]"#, "not a fraction");
    refused(&format!("{N600}, \"no_such_word\": 1"), "unknown field");
    refused("\"threads\": 1", "either momenta or invariants");
    let (code, _, error) = ask(&format!("{{\"charts\": [], \"records\": \"none\", {N600}}}"));
    assert_eq!(code, Some(3), "{error}");
    assert!(error.contains("nothing was asked for"), "{error}");
}
