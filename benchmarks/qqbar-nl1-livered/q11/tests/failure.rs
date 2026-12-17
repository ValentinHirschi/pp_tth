// sr27-BB: failure semantics written from the pre-registration before the candidate was built.
//  * strict gate verdict (missing, unknown, false and inconsistent aggregate)
//  * every implemented gate forced false through the actual library wrappers, the CLI and q11-timing (fail direction)
//  * consumers reject failed rows, historical ok:true rows with a failed gate, malformed inputs and invalid relations
// Run with --test-threads=1 (the test hook is process global).
use serde_json::{Value, json};
use std::io::Write;
use std::process::{Command, Stdio};

const A: &str = "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n";
const F: &str = "NL1v1 16/1 -5/1 -7/2 -4/1 -11/2 1\n";
const FM: &str = "NL1v1 16/1 -5/1 -7/2 -4/1 -11/2 -1\n";
const FD3P: &str = "NL1v1 16/1 -4999/1000 -7/2 -4/1 -11/2 1\n";
const FD3M: &str = "NL1v1 16/1 -5001/1000 -7/2 -4/1 -11/2 1\n";
const FD4P: &str = "NL1v1 16/1 -49999/10000 -7/2 -4/1 -11/2 1\n";
const FD4M: &str = "NL1v1 16/1 -50001/10000 -7/2 -4/1 -11/2 1\n";

fn cheap() -> hepkit_q11::Schedule {
    hepkit_q11::Schedule { n_lo: 8, n_hi: 10, lam: 2.5, lam2: 1.5, pw: 3, fit_ds: vec![4, 5, 6, 7], hold: 8 }
}
fn good_gates() -> Value {
    let mut g = serde_json::Map::new();
    for k in hepkit_q11::GATES {
        g.insert(k.into(), json!({"pass": true}));
    }
    Value::Object(g)
}

#[test]
fn gate_inventory_and_strict_verdict() {
    assert_eq!(hepkit_q11::GATES.len(), 7);
    assert!(!hepkit_q11::GATES.iter().any(|g| g.starts_with("P5")), "P5 is not implemented");
    let ok = json!({"all_internal_gates_pass": true, "gates": good_gates()});
    assert!(hepkit_q11::gate_verdict(&ok).is_ok());
    for g in hepkit_q11::GATES {
        // aggregate true but one gate false: the released probe accepted this
        let mut d = ok.clone();
        d["gates"][g]["pass"] = json!(false);
        let e = hepkit_q11::gate_verdict(&d).unwrap_err();
        assert!(e.contains(g), "{e}");
        // missing gate with a true aggregate
        let mut d = ok.clone();
        d["gates"].as_object_mut().unwrap().remove(g);
        assert!(hepkit_q11::gate_verdict(&d).unwrap_err().contains(g));
        // non-boolean pass
        let mut d = ok.clone();
        d["gates"][g]["pass"] = json!("true");
        assert!(hepkit_q11::gate_verdict(&d).is_err());
    }
    let mut d = ok.clone();
    d["gates"]["P5_extra"] = json!({"pass": true});
    assert!(hepkit_q11::gate_verdict(&d).unwrap_err().contains("P5_extra"));
    let mut d = ok.clone();
    d["all_internal_gates_pass"] = json!(false);
    assert!(hepkit_q11::gate_verdict(&d).is_err());
    let mut d = ok.clone();
    d.as_object_mut().unwrap().remove("all_internal_gates_pass");
    assert!(hepkit_q11::gate_verdict(&d).is_err());
    assert!(hepkit_q11::gate_verdict(&json!({"all_internal_gates_pass": true})).is_err());
    assert!(hepkit_q11::test_force_gate_failure(Some("P5_anything")).is_err());
}

#[test]
fn every_gate_forced_false_through_library_wrappers() {
    let q = hepkit_q11::Q11::with_schedule(cheap()).unwrap();
    for g in hepkit_q11::GATES {
        hepkit_q11::test_force_gate_failure(Some(g)).unwrap();
        // contract entry point (production schedule)
        let e = hepkit_q11::evaluate(A).unwrap_err();
        assert!(e.contains(g) && e.contains("no value released"), "{g}: {e}");
        // reusable evaluator and free functions
        assert!(q.evaluate(A).unwrap_err().contains(g));
        assert!(q.evaluate_full(A).unwrap_err().contains(g));
        assert!(hepkit_q11::evaluate_full(A, &cheap()).unwrap_err().contains(g));
        let r = q.evaluate_raw(A).unwrap();
        assert!(r.line.is_none(), "{g}: raw path released a line");
        assert!(!r.all_internal_gates_pass);
        assert!(r.failed_gates.iter().any(|x| x == g), "{g}: {:?}", r.failed_gates);
        assert_eq!(r.diagnostics["gates"][g]["forced_failure"], true);
        assert_eq!(r.diagnostics["gates"][g]["pass"], false);
        assert_eq!(r.diagnostics["all_internal_gates_pass"], false);
    }
    hepkit_q11::test_force_gate_failure(None).unwrap();
    // the default-schedule Q11 path also refuses under a forced gate
    hepkit_q11::test_force_gate_failure(Some("P8_mu_round_trip")).unwrap();
    assert!(hepkit_q11::Q11::setup().evaluate(A).unwrap_err().contains("P8_mu_round_trip"));
    hepkit_q11::test_force_gate_failure(None).unwrap();
}

#[test]
fn schedule_and_input_bounds_on_free_paths() {
    let mut bad = cheap();
    bad.n_lo = bad.n_hi;
    assert!(hepkit_q11::evaluate_full(A, &bad).is_err());
    assert!(hepkit_q11::evaluate_raw(A, &bad).is_err());
    let long = "N".repeat(hepkit_q11::MAX_INPUT_BYTES + 1);
    assert!(hepkit_q11::evaluate_raw(&long, &cheap()).unwrap_err().contains("longer"));
    assert!(hepkit_q11::identity_check(&long).is_err());
    assert!(hepkit_q11::validate(&long, 54).is_err());
}

fn cli(exe: &str, env: Option<&str>, args: &[&str], input: &[u8]) -> (i32, String, String) {
    let mut c = Command::new(exe);
    c.args(args).stdin(Stdio::piped()).stdout(Stdio::piped()).stderr(Stdio::piped()).env_remove("HEPKIT_Q11_TEST_FORCE_GATE_FAIL");
    if let Some(g) = env {
        c.env("HEPKIT_Q11_TEST_FORCE_GATE_FAIL", g);
    }
    let mut c = c.spawn().unwrap();
    c.stdin.take().unwrap().write_all(input).ok();
    let o = c.wait_with_output().unwrap();
    (o.status.code().unwrap_or(-1), String::from_utf8_lossy(&o.stdout).into(), String::from_utf8_lossy(&o.stderr).into())
}

#[test]
fn every_gate_forced_false_through_cli() {
    let exe = env!("CARGO_BIN_EXE_hepkit-q11");
    for g in hepkit_q11::GATES {
        let (rc, out, err) = cli(exe, Some(g), &[], A.as_bytes());
        assert_eq!(rc, 1, "{g}: {err}");
        assert!(out.is_empty(), "{g}: stdout not empty");
        assert!(err.contains(g) && err.contains("no value released"), "{g}: {err}");
    }
    let (rc, out, _) = cli(exe, Some("P5_bogus"), &[], A.as_bytes());
    assert_eq!(rc, 2);
    assert!(out.is_empty());
    // invalid input is still exit 2 with empty stdout under the hook
    let (rc, out, _) = cli(exe, Some("P1_identity"), &[], b"NL1v1 1/1 -13/3 -44/13 -44/9 -67/11 1\n");
    assert_eq!(rc, 2);
    assert!(out.is_empty());
    // unforced: the CLI line is byte-identical to the library contract line
    let (rc, out, err) = cli(exe, None, &[], A.as_bytes());
    assert_eq!(rc, 0, "{err}");
    assert_eq!(out, format!("{}\n", hepkit_q11::evaluate(A).unwrap()));
}

fn tmp(name: &str, v: &Value) -> String {
    let p = format!("{}/sr27_{}.json", env!("CARGO_TARGET_TMPDIR"), name);
    std::fs::write(&p, serde_json::to_string(v).unwrap()).unwrap();
    p
}
fn timing(env: Option<&str>, args: &[&str]) -> (i32, Value, String) {
    let (rc, out, err) = cli(env!("CARGO_BIN_EXE_q11-timing"), env, args, b"");
    let v = if out.trim().is_empty() { Value::Null } else { serde_json::from_str(&out).unwrap() };
    (rc, v, err)
}
fn sha(s: &str) -> String {
    use sha2::Digest;
    sha2::Sha256::digest(s.as_bytes()).iter().map(|x| format!("{:02x}", x)).collect()
}
/// synthetic usable record: V group = base + slope * t13 shift (linear), u small
fn rec(input: &str, shift: f64, u: &str) -> Value {
    let ids: Vec<&str> = hepkit_q11::ROSTER.iter().map(|x| x.0).collect();
    let pw: serde_json::Map<String, Value> = ids.iter().map(|i| (i.to_string(), json!(vec![["1.0", "0.5"]; 7]))).collect();
    let pu: serde_json::Map<String, Value> = ids.iter().map(|i| (i.to_string(), json!(vec![1e-12; 7]))).collect();
    let v: Vec<Value> = (0..6).map(|k| json!([format!("{:e}", 1.0 + k as f64 + 1e3 * shift), format!("{:e}", -2.0 + 1e3 * shift)])).collect();
    json!({"file": "synthetic", "input": input, "ok": true, "line": format!("line {}", sha(input)),
        "diag": {"all_internal_gates_pass": true, "gates": good_gates(), "event_sha256": sha(input), "schedule": "synthetic",
            "S_orders": [-3, -2, -1, 0, 1, 2, 3], "V_orders": [-4, -3, -2, -1, 0, 1], "per_word_S4_hi": pw, "per_word_u": pu,
            "V_S4_exp_mt": v, "u_V_S4": vec![u; 6]}})
}
/// sr27-checked-BB: consumers now require a contract line consistent with the record; synthetic records get one
/// recomputed from their (possibly modified) diag group series. Unparseable values give an inconsistent line, which
/// the consumer never reaches because the series check fails first.
fn relined(mut r: Value) -> Value {
    let dec = |x: f64| format!("{:.16e}", if x == 0.0 { 0.0 } else { x });
    let f = |v: &Value| -> f64 { v.as_str().map(|s| s.parse().unwrap_or(f64::NAN)).or(v.as_f64()).unwrap_or(f64::NAN) };
    let d = &r["diag"];
    let coeffs: Vec<Value> = (0..5).map(|k| {
        let (re, im, u) = (f(&d["V_S4_exp_mt"][k][0]), f(&d["V_S4_exp_mt"][k][1]), f(&d["u_V_S4"][k]));
        json!([dec(re), dec(im), dec(u), dec(u)])
    }).collect();
    let line = serde_json::to_string(&json!({"schema": "pp-tth-nl1-v1", "event_sha256": d["event_sha256"], "role": "q11", "coeffs": coeffs})).unwrap();
    r["line"] = json!(line);
    r
}
fn run_of(r: Vec<Value>) -> Value {
    json!({"events": r.into_iter().map(relined).collect::<Vec<_>>()})
}

#[test]
fn consumers_reject_failed_rows_and_malformed_inputs() {
    let good = run_of(vec![rec(A, 0.0, "1e-9")]);
    let pg = tmp("good", &good);
    let (rc, v, err) = timing(None, &["compare", &pg, &pg]);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(v["compare"]["complete"], true);
    assert_eq!(v["compare"]["comparisons"][0]["u_a_covers_difference"], true);
    // failed record (ok false) and historical ok:true record with P1 false: rejected, never a successful comparison
    let mut failed = rec(A, 0.0, "1e-9");
    failed["ok"] = json!(false);
    let mut hist = rec(A, 0.0, "1e-9");
    hist["diag"]["gates"]["P1_identity"]["pass"] = json!(false);
    hist["diag"]["all_internal_gates_pass"] = json!(true);
    let mut nogate = rec(A, 0.0, "1e-9");
    nogate["diag"]["gates"].as_object_mut().unwrap().remove("P6_group_uncertainty");
    let mut dupord = rec(A, 0.0, "1e-9");
    dupord["diag"]["S_orders"] = json!([-3, -3, -1, 0, 1, 2, 3]);
    let mut badsha = rec(A, 0.0, "1e-9");
    badsha["input"] = json!(F);
    for (n, r) in [("failed", failed), ("hist", hist), ("nogate", nogate), ("dupord", dupord), ("badsha", badsha)] {
        let p = tmp(n, &run_of(vec![r]));
        let (rc, v, _) = timing(None, &["compare", &pg, &p]);
        assert_eq!(rc, 3, "{n}");
        assert_eq!(v["compare"]["complete"], false, "{n}");
        assert!(v["compare"]["comparisons"].as_array().unwrap().is_empty(), "{n}");
        assert_eq!(v["compare"]["rejected_run2"].as_array().unwrap().len(), 1, "{n}");
    }
    // nonfinite and negative uncertainties, nonfinite values: input errors (exit 2, no stdout)
    for (n, u) in [("uinf", "inf"), ("unan", "NaN"), ("uneg", "-1e-9")] {
        let p = tmp(n, &run_of(vec![rec(A, 0.0, u)]));
        let (rc, v, _) = timing(None, &["compare", &pg, &p]);
        assert_eq!(rc, 2, "{n}");
        assert!(v.is_null());
    }
    let mut vnan = rec(A, 0.0, "1e-9");
    vnan["diag"]["V_S4_exp_mt"][2][0] = json!("NaN");
    let (rc, _, _) = timing(None, &["compare", &pg, &tmp("vnan", &run_of(vec![vnan]))]);
    assert_eq!(rc, 2);
    // repeats: refused unless explicitly allowed, then listed
    let rep = tmp("rep", &run_of(vec![rec(A, 0.0, "1e-9"), rec(A, 0.0, "1e-9")]));
    assert_eq!(timing(None, &["compare", &pg, &rep]).0, 2);
    let (rc, v, _) = timing(None, &["compare", "--allow-repeats", &pg, &rep]);
    assert_eq!(rc, 0);
    assert_eq!(v["compare"]["repeats_run2"].as_array().unwrap().len(), 1);
    // missing matches are reported on both sides and make the comparison incomplete
    let other = tmp("other", &run_of(vec![rec(F, 0.0, "1e-9")]));
    let (rc, v, _) = timing(None, &["compare", &pg, &other]);
    assert_eq!(rc, 3);
    assert_eq!(v["compare"]["missing_in_run2"].as_array().unwrap().len(), 1);
    assert_eq!(v["compare"]["missing_in_run1"].as_array().unwrap().len(), 1);
    // zero uncertainty with a nonzero difference is an uncovered miss, not a pass
    let z1 = tmp("z1", &run_of(vec![rec(A, 0.0, "0")]));
    let z2 = tmp("z2", &run_of(vec![rec(A, 1e-6, "0")]));
    let (rc, v, _) = timing(None, &["compare", &z1, &z2]);
    assert_eq!(rc, 0);
    assert_eq!(v["compare"]["comparisons"][0]["u_a_covers_difference"], false);
    assert!(v["compare"]["comparisons"][0]["role"][0]["ratio_to_u_a_re_im"][0].is_null());
}

#[test]
fn relation_checked_cross_event_controls() {
    // xcmp: distinct indices, verified orientation pair, signed zeros compared bitwise
    let mut a = rec(F, 0.0, "1e-9");
    let mut b = rec(FM, 0.0, "1e-9");
    a["diag"]["V_S4_exp_mt"][2][1] = json!("0.0");
    b["diag"]["V_S4_exp_mt"][2][1] = json!("-0.0");
    let p = tmp("xpair", &run_of(vec![a.clone(), b.clone(), rec(A, 0.0, "1e-9")]));
    let (rc, v, err) = timing(None, &["xcmp", &p, "0", "1"]);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(v["xcmp"]["relation"], "orientation_pair_verified");
    assert_eq!(v["xcmp"]["numeric_equal"], true);
    assert_eq!(v["xcmp"]["bitwise_equal"], false);
    assert_eq!(timing(None, &["xcmp", &p, "0", "0"]).0, 2, "same index");
    assert_eq!(timing(None, &["xcmp", &p, "0", "2"]).0, 2, "not an orientation pair");
    // without recorded input lines: refused, or conditional arithmetic with pass null and exit 3
    let (mut a2, mut b2) = (a, b);
    a2.as_object_mut().unwrap().remove("input");
    b2.as_object_mut().unwrap().remove("input");
    let p2 = tmp("xnoinput", &run_of(vec![a2, b2]));
    assert_eq!(timing(None, &["xcmp", &p2, "0", "1"]).0, 2);
    let (rc, v, _) = timing(None, &["xcmp", "--conditional", &p2, "0", "1"]);
    assert_eq!(rc, 3);
    assert!(v["xcmp"]["pass_3u"].is_null());
    assert_eq!(v["xcmp"]["relation"], "conditional_arithmetic_only");
    // infinite u can no longer make xcmp pass
    let pinf = tmp("xinf", &run_of(vec![rec(F, 0.0, "inf"), rec(FM, 1.0, "inf")]));
    assert_eq!(timing(None, &["xcmp", &pinf, "0", "1"]).0, 2);
    // cont: five distinct, verified symmetric single-invariant shifts with d3 = 10 d4
    let evs = vec![rec(F, 0.0, "1e-15"), rec(FD3P, 1e-3, "1e-15"), rec(FD3M, -1e-3, "1e-15"), rec(FD4P, 1e-4, "1e-15"), rec(FD4M, -1e-4, "1e-15")];
    let pc = tmp("cont", &run_of(evs.clone()));
    let (rc, v, err) = timing(None, &["cont", &pc, "0", "1", "2", "3", "4"]);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(v["cont"]["relation"]["verified"], true);
    assert_eq!(v["cont"]["relation"]["component"], "t13");
    assert!(v["cont"]["resolved_rows"].as_u64().unwrap() > 0);
    assert_eq!(v["cont"]["pass"], true, "{}", v["cont"]);
    assert_eq!(timing(None, &["cont", &pc, "0", "0", "0", "0", "0"]).0, 2, "same index five times");
    assert_eq!(timing(None, &["cont", &pc, "0", "3", "4", "1", "2"]).0, 2, "d3 = d4/10 is the wrong relation");
    // constant values: no resolved row, never a pass
    let flat: Vec<Value> = [F, FD3P, FD3M, FD4P, FD4M].iter().map(|e| rec(e, 0.0, "1e-15")).collect();
    let (rc, v, _) = timing(None, &["cont", &tmp("flat", &run_of(flat)), "0", "1", "2", "3", "4"]);
    assert_eq!(rc, 0);
    assert_eq!(v["cont"]["resolved_rows"], 0);
    assert_eq!(v["cont"]["pass"], false);
}

#[test]
fn timing_run_separates_forced_failure_and_consumers_reject_it() {
    let ev = format!("{}/sr27_A.nl1", env!("CARGO_TARGET_TMPDIR"));
    std::fs::write(&ev, A).unwrap();
    let (rc, v, err) = timing(Some("P6_group_uncertainty"), &["run", &ev]);
    assert_eq!(rc, 3, "{err}");
    let r = &v["events"][0];
    assert_eq!(r["ok"], false);
    assert!(r.get("line").is_none(), "failed record carries a line");
    assert!(r["failed_gates"].as_array().unwrap().iter().any(|g| g == "P6_group_uncertainty"));
    assert_eq!(r["failed_raw_diagnostics"]["gates"]["P6_group_uncertainty"]["forced_failure"], true);
    let pf = tmp("forced_run", &v);
    let pg = tmp("good_A", &run_of(vec![rec(A, 0.0, "1e-9")]));
    let (rc, c, _) = timing(None, &["compare", &pg, &pf]);
    assert_eq!(rc, 3);
    assert_eq!(c["compare"]["complete"], false);
    assert!(c["compare"]["comparisons"].as_array().unwrap().is_empty());
    assert_eq!(timing(Some("bogus"), &["run", &ev]).0, 2);
}
