// sr27-checked-BB (A294 mandatory T2/R6): written before the corrections and run red on the BB46 source first.
//  * nonfinite / overflowing derived arithmetic in every consumer mode is an input error (exit 2, empty stdout)
//  * duplicate JSON keys, legacy digests, non-string inputs, inconsistent historical lines, malformed repeated rows
//  * reference joins in both directions, duplicate alternates and trusted fixture-event binding
//  * usage errors instead of vacuous success
//  * both raw interfaces directly, every gate through q11-timing run (production input) and controls
//  * selected-participant failures: every selected xcmp/cont position (and the reference primary and alternate) with
//    a false or missing gate on an otherwise usable record, and with a real failed row, after a clean success
//  * an exactly constructed planar event (Gram determinant exactly zero) and isolated scaled-threshold overflows
// Run with --test-threads=1 (the test hook is process global). Tests named *production* run the production schedule.
use serde_json::{Value, json};
use std::io::Write;
use std::process::{Command, Stdio};

const A: &str = "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n";
const B: &str = "NL1v1 3431/220 -841/192 -603/182 -119/24 -5327/880 1\n";
const F: &str = "NL1v1 16/1 -5/1 -7/2 -4/1 -11/2 1\n";
const FM: &str = "NL1v1 16/1 -5/1 -7/2 -4/1 -11/2 -1\n";
const FD3P: &str = "NL1v1 16/1 -4999/1000 -7/2 -4/1 -11/2 1\n";
const FD3M: &str = "NL1v1 16/1 -5001/1000 -7/2 -4/1 -11/2 1\n";
const FD4P: &str = "NL1v1 16/1 -49999/10000 -7/2 -4/1 -11/2 1\n";
const FD4M: &str = "NL1v1 16/1 -50001/10000 -7/2 -4/1 -11/2 1\n";
const BELOW: &str = "NL1v1 1/1 -13/3 -44/13 -44/9 -67/11 1\n";
const A_FLIP: &str = "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 -1\n";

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
fn sha(s: &str) -> String {
    use sha2::Digest;
    sha2::Sha256::digest(s.as_bytes()).iter().map(|x| format!("{:02x}", x)).collect()
}
fn dec(x: f64) -> String {
    format!("{:.16e}", if x == 0.0 { 0.0 } else { x })
}
/// contract-shaped line consistent with the record (digest, coefficients and uncertainties at orders -4..0)
fn line_for(digest: &str, v: &[(f64, f64)], u: &[f64]) -> String {
    let coeffs: Vec<Value> = (0..5).map(|k| json!([dec(v[k].0), dec(v[k].1), dec(u[k]), dec(u[k])])).collect();
    serde_json::to_string(&json!({"schema": "pp-tth-nl1-v1", "event_sha256": digest, "role": "q11", "ids": {}, "method": "synthetic",
        "status": "diagnostic", "issues": [], "coeffs": coeffs})).unwrap()
}
/// synthetic usable record with V (6 orders -4..1) = base + 1e3 * shift, group u and per-word series
fn rec_v(input: &str, v: Vec<(String, String)>, u: &str) -> Value {
    let ids: Vec<&str> = hepkit_q11::ROSTER.iter().map(|x| x.0).collect();
    let pw: serde_json::Map<String, Value> = ids.iter().map(|i| (i.to_string(), json!(vec![["1.0", "0.5"]; 7]))).collect();
    let pu: serde_json::Map<String, Value> = ids.iter().map(|i| (i.to_string(), json!(vec![1e-12; 7]))).collect();
    let pv: serde_json::Map<String, Value> = ids.iter().map(|i| (i.to_string(), json!(vec![["0.25", "-0.125"]; 6]))).collect();
    let puv: serde_json::Map<String, Value> = ids.iter().map(|i| (i.to_string(), json!(vec![1e-12; 6]))).collect();
    let vf: Vec<(f64, f64)> = v.iter().map(|(a, b)| (a.parse().unwrap(), b.parse().unwrap())).collect();
    let uf: f64 = u.parse().unwrap();
    let d = sha(input);
    json!({"file": "synthetic", "input": input, "ok": true, "line": line_for(&d, &vf, &vec![uf; 6]),
        "diag": {"all_internal_gates_pass": true, "gates": good_gates(), "event_sha256": d, "schedule": "synthetic",
            "S_orders": [-3, -2, -1, 0, 1, 2, 3], "V_orders": [-4, -3, -2, -1, 0, 1], "per_word_S4_hi": pw, "per_word_u": pu,
            "V_S4_exp_mt": v.iter().map(|(a, b)| json!([a, b])).collect::<Vec<_>>(), "u_V_S4": vec![u; 6],
            "per_word_V_exp_mt": pv, "per_word_u_V": puv}})
}
fn rec(input: &str, shift: f64, u: &str) -> Value {
    rec_v(input, (0..6).map(|k| (format!("{:e}", 1.0 + k as f64 + 1e3 * shift), format!("{:e}", -2.0 + 1e3 * shift))).collect(), u)
}
fn run_of(r: Vec<Value>) -> Value {
    json!({"events": r})
}
fn tmp_text(name: &str, s: &str) -> String {
    let p = format!("{}/sr27c_{}", env!("CARGO_TARGET_TMPDIR"), name);
    std::fs::write(&p, s).unwrap();
    p
}
fn tmp(name: &str, v: &Value) -> String {
    tmp_text(&format!("{name}.json"), &serde_json::to_string(v).unwrap())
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
fn timing(env: Option<&str>, args: &[&str]) -> (i32, Value, String) {
    let (rc, out, err) = cli(env!("CARGO_BIN_EXE_q11-timing"), env, args, b"");
    let v = if out.trim().is_empty() { Value::Null } else { serde_json::from_str(&out).unwrap() };
    (rc, v, err)
}
/// input error: exit 2 and nothing on stdout
fn assert_input_error(args: &[&str], what: &str) {
    let (rc, out, err) = cli(env!("CARGO_BIN_EXE_q11-timing"), None, args, b"");
    assert_eq!(rc, 2, "{what}: rc {rc}, stdout {out:.300}, stderr {err:.300}");
    assert!(out.is_empty(), "{what}: stdout not empty");
}
/// input error (exit 2, nothing on stdout) whose stderr contains every needle (the specific reason)
fn assert_input_error_reason(args: &[&str], what: &str, needles: &[&str]) {
    let (rc, out, err) = cli(env!("CARGO_BIN_EXE_q11-timing"), None, args, b"");
    assert_eq!(rc, 2, "{what}: rc {rc}, stdout {out:.300}, stderr {err:.300}");
    assert!(out.is_empty(), "{what}: stdout not empty");
    for n in needles {
        assert!(err.contains(n), "{what}: stderr lacks {n:?}: {err:.600}");
    }
}
fn fixture(re: &str, alt_name: Option<&str>) -> Value {
    let mut g = serde_json::Map::new();
    for (name, sid) in hepkit_q11::ROSTER {
        let c = json!({"re": vec![re; 5], "im": vec!["0.0"; 5], "unc_re": vec!["1e-20"; 5], "unc_im": vec!["1e-20"; 5], "round_re": vec!["0"; 5], "round_im": vec!["0"; 5]});
        g.insert(sid.to_string(), json!({"name": alt_name.unwrap_or(name), "charts": {"exp|mu=mt": c}}));
    }
    json!({"graphs": g})
}

#[test]
fn overflow_and_nonfinite_arithmetic_is_an_input_error_in_every_mode() {
    let good = tmp("good", &run_of(vec![rec(A, 0.0, "1e-9")]));
    // compare: two finite 1e308 uncertainties overflow their sum
    let big = tmp("bigu", &run_of(vec![rec(A, 0.0, "1e308")]));
    assert_input_error(&["compare", &big, &big], "compare u sum overflow");
    // compare: opposite +-1e308 components with zero u bypass the finite check through the null branch
    let hi = |s: &str| rec_v(A, (0..6).map(|_| (s.to_string(), "0.0".to_string())).collect(), "0");
    let p1 = tmp("plus", &run_of(vec![hi("1e308")]));
    let p2 = tmp("minus", &run_of(vec![hi("-1e308")]));
    assert_input_error(&["compare", &p1, &p2], "compare overflowing difference with zero u");
    // per-word overflow: opposite huge word values
    let mut wa = rec(A, 0.0, "1e-9");
    let mut wb = rec(A, 0.0, "1e-9");
    wa["diag"]["per_word_S4_hi"]["D042"][3] = json!(["1.5e308", "1.5e308"]);
    wb["diag"]["per_word_S4_hi"]["D042"][3] = json!(["-1.5e308", "-1.5e308"]);
    assert_input_error(&["compare", &tmp("wa", &run_of(vec![wa])), &tmp("wb", &run_of(vec![wb]))], "compare word overflow");
    // xcmp: overflowing difference with zero u on a verified orientation pair
    let xa = rec_v(F, (0..6).map(|_| ("1e308".to_string(), "0.0".to_string())).collect(), "0");
    let xb = rec_v(FM, (0..6).map(|_| ("-1e308".to_string(), "0.0".to_string())).collect(), "0");
    assert_input_error(&["xcmp", &tmp("xo", &run_of(vec![xa, xb])), "0", "1"], "xcmp overflow");
    // cont: with every u = 1e307 the first overflow is 100 * u_centre
    let shifts = [0.0, 1e-3, -1e-3, 1e-4, -1e-4];
    let evs: Vec<Value> = [F, FD3P, FD3M, FD4P, FD4M].iter().enumerate().map(|(i, e)| rec(e, shifts[i], "1e307")).collect();
    assert_input_error_reason(&["cont", &tmp("co", &run_of(evs)), "0", "1", "2", "3", "4"], "cont 100 u_centre overflow", &["100 u_centre"]);
    // cont: small centre u and large flank u isolate the 10 * u_sum overflow (u_sum itself stays finite), for the
    // d3 pair and the d4 pair separately
    for (tag, big, reason) in [("co3", [1usize, 2], "10 u_sum_1e3"), ("co4", [3usize, 4], "10 u_sum_1e4")] {
        let evs: Vec<Value> = [F, FD3P, FD3M, FD4P, FD4M].iter().enumerate()
            .map(|(i, e)| rec(e, shifts[i], if big.contains(&i) { "1e307" } else { "1e-9" })).collect();
        assert_input_error_reason(&["cont", &tmp(tag, &run_of(evs)), "0", "1", "2", "3", "4"], tag, &[reason]);
    }
    // finite zero cases stay results: zero u with a zero difference is ratio 0 and within 3u; zero u in cont completes
    let (rc, v, err) = timing(None, &["xcmp", &tmp("xz", &run_of(vec![rec(F, 0.0, "0"), rec(FM, 0.0, "0")])), "0", "1"]);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(v["xcmp"]["pass_3u"], true);
    assert_eq!(v["xcmp"]["rows"][0]["ratio_to_u_sum_re_im"], json!([0.0, 0.0]));
    let evs: Vec<Value> = [F, FD3P, FD3M, FD4P, FD4M].iter().enumerate().map(|(i, e)| rec(e, shifts[i], "0")).collect();
    let (rc, v, err) = timing(None, &["cont", &tmp("cz", &run_of(evs)), "0", "1", "2", "3", "4"]);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(v["cont"]["pass"], true, "{}", v["cont"]);
    // reference: alternate deltas overflow (ours +1e308, alt -1e308)
    let fx = tmp("fx", &fixture("1.0", None));
    let evf = tmp_text("A.nl1", A);
    let mut ra = rec(A, 0.0, "1e-9");
    let mut rb = rec(A, 0.0, "1e-9");
    for (name, _) in hepkit_q11::ROSTER {
        ra["diag"]["per_word_V_exp_mt"][name] = json!(vec![["1e308", "0.0"]; 6]);
        rb["diag"]["per_word_V_exp_mt"][name] = json!(vec![["-1e308", "0.0"]; 6]);
    }
    let pra = tmp("ra", &run_of(vec![ra]));
    let prb = tmp("rb", &run_of(vec![rb]));
    assert_input_error(&["reference", "--event", &evf, &fx, &pra, &prb], "reference alternate delta overflow");
    // reference: fixture group accumulation overflows
    let fbig = tmp("fbig", &fixture("1e308", None));
    assert_input_error(&["reference", "--event", &evf, &fbig, &good], "reference accumulation overflow");
}

#[test]
fn duplicate_json_keys_are_rejected() {
    let r = rec(A, 0.0, "1e-9");
    let s = serde_json::to_string(&run_of(vec![r])).unwrap();
    let good = tmp_text("dup_good.json", &s);
    // a false gate verdict hidden by a later duplicate "pass": true
    let s1 = s.replacen("\"P1_identity\":{\"pass\":true}", "\"P1_identity\":{\"pass\":false,\"pass\":true}", 1);
    assert_ne!(s1, s);
    assert_input_error(&["compare", &good, &tmp_text("dup1.json", &s1)], "duplicate gate pass key");
    // duplicate order arrays and duplicate record keys
    let s2 = s.replacen("\"S_orders\":", "\"S_orders\":[0],\"S_orders\":", 1);
    assert_input_error(&["compare", &good, &tmp_text("dup2.json", &s2)], "duplicate order key");
    let s3 = s.replacen("\"ok\":true", "\"ok\":false,\"ok\":true", 1);
    assert_input_error(&["compare", &good, &tmp_text("dup3.json", &s3)], "duplicate ok key");
    // escaped spelling of the same key is still a duplicate
    let s4 = s.replacen("\"ok\":true", "\"ok\":false,\"\\u006fk\":true", 1);
    assert_input_error(&["compare", &good, &tmp_text("dup4.json", &s4)], "escaped duplicate key");
    // fixture with a duplicate graph entry
    let fx = serde_json::to_string(&fixture("1.0", None)).unwrap();
    let f2 = fx.replacen("\"graphs\":{", "\"graphs\":{\"e0e82bb7a54bb704b208d7cdad52b92b\":{},", 1);
    let evf = tmp_text("A2.nl1", A);
    assert_input_error(&["reference", "--event", &evf, &tmp_text("fdup.json", &f2), &good], "duplicate fixture key");
}

#[test]
fn records_need_canonical_digest_valid_input_and_consistent_line() {
    let good = tmp("g2", &run_of(vec![rec(A, 0.0, "1e-9")]));
    let rejected = |name: &str, r: Value| {
        let p = tmp(name, &run_of(vec![r]));
        let (rc, v, err) = timing(None, &["compare", &good, &p]);
        assert_eq!(rc, 3, "{name}: {err}");
        assert_eq!(v["compare"]["complete"], false, "{name}");
        assert!(v["compare"]["comparisons"].as_array().unwrap().is_empty(), "{name}");
        assert_eq!(v["compare"]["rejected_run2"].as_array().unwrap().len(), 1, "{name}");
    };
    // legacy row: empty digest and no input must not join anything
    let mut r = rec(A, 0.0, "1e-9");
    r.as_object_mut().unwrap().remove("input");
    r["diag"]["event_sha256"] = json!("");
    rejected("legacy_empty", r.clone());
    r["diag"]["event_sha256"] = json!(sha(A).to_uppercase());
    rejected("legacy_upper", r);
    // present non-string input is not "missing"
    let mut r = rec(A, 0.0, "1e-9");
    r["input"] = json!(5);
    rejected("input_number", r);
    // inadmissible input that hashes to its digest
    let mut r = rec(BELOW, 0.0, "1e-9");
    r["diag"]["event_sha256"] = json!(sha(BELOW));
    rejected("input_inadmissible", r);
    // historical line inconsistent with the diagnostics (coefficient or digest)
    let mut r = rec(A, 0.0, "1e-9");
    let l = r["line"].as_str().unwrap().replacen("\"coeffs\":[[\"1.", "\"coeffs\":[[\"9.", 1);
    r["line"] = json!(l);
    rejected("line_coeff", r);
    let mut r = rec(A, 0.0, "1e-9");
    r["line"] = json!(r["line"].as_str().unwrap().replace(&sha(A), &sha(B)));
    rejected("line_digest", r);
    let mut r = rec(A, 0.0, "1e-9");
    r["line"] = json!(5);
    rejected("line_number", r);
    // a legacy row without input but with a canonical digest and consistent line remains usable
    let mut r = rec(A, 0.0, "1e-9");
    r.as_object_mut().unwrap().remove("input");
    let (rc, v, err) = timing(None, &["compare", &good, &tmp("legacy_ok", &run_of(vec![r]))]);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(v["compare"]["complete"], true);
}

#[test]
fn repeated_rows_are_validated_before_suppression() {
    let mut bad = rec(A, 0.0, "1e-9");
    bad["diag"]["per_word_u"]["D127"] = json!([1e-12, 1e-12]);
    let p = tmp("rep_bad", &run_of(vec![rec(A, 0.0, "1e-9"), bad]));
    assert_input_error(&["compare", "--allow-repeats", &p, &p], "malformed repeated row");
    let mut nan = rec(A, 0.0, "1e-9");
    nan["diag"]["V_S4_exp_mt"][1][1] = json!("NaN");
    let p = tmp("rep_nan", &run_of(vec![rec(A, 0.0, "1e-9"), nan]));
    assert_input_error(&["compare", "--allow-repeats", &p, &p], "nonfinite repeated row");
}

#[test]
fn reference_joins_alternates_and_binds_the_fixture_event() {
    let fx = tmp("rfx", &fixture("1.0", None));
    let evf = tmp_text("rA.nl1", A);
    let evb = tmp_text("rB.nl1", B);
    let runa = tmp("runa", &run_of(vec![rec(A, 0.0, "1e-9")]));
    let runab = tmp("runab", &run_of(vec![rec(A, 0.0, "1e-9"), rec(B, 0.0, "1e-9")]));
    // verified single-event comparison
    let (rc, v, err) = timing(None, &["reference", "--event", &evf, &fx, &runa, &runa]);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(v["reference"]["complete"], true);
    assert_eq!(v["reference"]["event_binding"], "trusted_event_file");
    // alternate with an extra event: listed, incomplete
    let (rc, v, _) = timing(None, &["reference", "--event", &evf, &fx, &runa, &runab]);
    assert_eq!(rc, 3);
    assert_eq!(v["reference"]["complete"], false);
    assert_eq!(v["reference"]["alt_unmatched"].as_array().unwrap().len(), 1);
    // primary with more than the fixture event: refused
    assert_input_error(&["reference", "--event", &evf, &fx, &runab], "run with extra event");
    // duplicate alternate rows are an input error, never silently first-used
    let altdup = tmp("altdup", &run_of(vec![rec(A, 0.0, "1e-9"), rec(A, 0.0, "1e-9")]));
    assert_input_error(&["reference", "--event", &evf, &fx, &runa, &altdup], "duplicate alternate");
    // trusted event that is not in the run: no match, refused
    assert_input_error(&["reference", "--event", &evb, &fx, &runa], "event not in run");
    // inadmissible trusted event
    let evbad = tmp_text("rbad.nl1", BELOW);
    assert_input_error(&["reference", "--event", &evbad, &fx, &runa], "inadmissible event");
    // fixture digest must agree when present, and must be a string
    let mut f2 = fixture("1.0", None);
    f2["event_sha256"] = json!(sha(B));
    assert_input_error(&["reference", "--event", &evf, &tmp("rfx2", &f2), &runa], "fixture digest mismatch");
    f2["event_sha256"] = json!(7);
    assert_input_error(&["reference", "--event", &evf, &tmp("rfx3", &f2), &runa], "fixture digest not a string");
    // without a trusted event: conditional arithmetic only, verdict null, exit 3
    let (rc, v, _) = timing(None, &["reference", &fx, &runa]);
    assert_eq!(rc, 3);
    assert_eq!(v["reference"]["event_binding"], "conditional_arithmetic_only");
    assert!(v["reference"]["complete"].is_null());
    // alternate uncertainties are validated
    let mut altbad = rec(A, 0.0, "1e-9");
    altbad["diag"]["per_word_u_V"]["D148"] = json!(["inf", 0, 0, 0, 0, 0]);
    assert_input_error(&["reference", "--event", &evf, &fx, &runa, &tmp("altbad", &run_of(vec![altbad]))], "alternate u nonfinite");
    // fixture identity is never inferred from stable ids alone: names must agree
    assert_input_error(&["reference", "--event", &evf, &tmp("rfx4", &fixture("1.0", Some("D999"))), &runa], "fixture name mismatch");
}

#[test]
fn usage_errors_instead_of_vacuous_success() {
    let evf = tmp_text("uA.nl1", A);
    let pick = tmp_text("upick.txt", A);
    for args in [
        vec!["identity"],
        vec!["mutants"],
        vec!["witness"],
        vec!["validate", evf.as_str(), "54", "extra"],
        vec!["truth", evf.as_str(), "40", "extra"],
        vec!["pick", pick.as_str(), "extra"],
        vec!["run", "--schedule", "prod"],
        vec!["run", "--schedule"],
        vec!["controls", evf.as_str(), evf.as_str()],
        vec!["xcmp", "--conditional"],
        vec!["reference", "--event"],
        vec!["compare", "--allow-repeats", evf.as_str()],
    ] {
        assert_input_error(&args, &format!("{args:?}"));
    }
    // missing and corrupted control inputs
    assert_input_error(&["compare", "/nonexistent/sr27c.json", "/nonexistent/sr27c.json"], "missing file");
    let trunc = tmp_text("trunc.json", "{\"events\": [");
    assert_input_error(&["compare", &trunc, &trunc], "truncated JSON");
}

#[test]
fn raw_interfaces_directly_cheap_schedule() {
    // the cheap schedule fails the convergence gates by design; forcing a gate must add exactly that gate to the
    // unforced failure set, identically through the free and the method raw interface
    let q = hepkit_q11::Q11::with_schedule(cheap()).unwrap();
    hepkit_q11::test_force_gate_failure(None).unwrap();
    let free = hepkit_q11::evaluate_raw(A, &cheap()).unwrap();
    let meth = q.evaluate_raw(A).unwrap();
    assert_eq!(free.failed_gates, meth.failed_gates);
    assert_eq!(free.line.is_some(), free.failed_gates.is_empty());
    assert_eq!(free.line.is_some(), free.verdict_error.is_none());
    assert_eq!(free.diagnostics["V_S4_exp_mt"], meth.diagnostics["V_S4_exp_mt"], "free and method raw differ");
    let base: Vec<String> = free.failed_gates.clone();
    for g in hepkit_q11::GATES {
        hepkit_q11::test_force_gate_failure(Some(g)).unwrap();
        for r in [hepkit_q11::evaluate_raw(A, &cheap()).unwrap(), q.evaluate_raw(A).unwrap()] {
            assert!(r.line.is_none(), "{g}");
            let mut want: Vec<String> = hepkit_q11::GATES.iter().filter(|h| **h == g || base.iter().any(|b| b == *h)).map(|h| h.to_string()).collect();
            want.sort();
            let mut got = r.failed_gates.clone();
            got.sort();
            assert_eq!(got, want, "{g}: forced failure must add exactly the targeted gate");
            assert_eq!(r.diagnostics["gates"][g]["forced_failure"], true, "{g}");
            assert_eq!(r.diagnostics["gates"][g]["computed_pass"], json!(!base.iter().any(|b| b == g)), "{g}");
            assert!(r.verdict_error.as_ref().unwrap().contains(g));
            assert_eq!(r.diagnostics["V_S4_exp_mt"], free.diagnostics["V_S4_exp_mt"], "{g}: forced failure changed numbers");
        }
    }
    hepkit_q11::test_force_gate_failure(None).unwrap();
    // invalid input and invalid schedules through both raw interfaces are Err, never a line
    assert!(hepkit_q11::evaluate_raw(BELOW, &cheap()).is_err());
    assert!(q.evaluate_raw(BELOW).is_err());
    let mut bad = cheap();
    bad.lam2 = f64::NAN;
    assert!(hepkit_q11::evaluate_raw(A, &bad).is_err());
}

#[test]
fn production_raw_interfaces_exactly_targeted() {
    // production schedule: unforced line equals the contract line; a forced gate yields exactly that gate
    hepkit_q11::test_force_gate_failure(None).unwrap();
    let sch = hepkit_q11::Schedule::default();
    let ok = hepkit_q11::evaluate_raw(A, &sch).unwrap();
    assert!(ok.failed_gates.is_empty() && ok.verdict_error.is_none() && ok.all_internal_gates_pass);
    hepkit_q11::test_force_gate_failure(Some("P2_longitudinal")).unwrap();
    let r = hepkit_q11::evaluate_raw(A, &sch).unwrap();
    hepkit_q11::test_force_gate_failure(None).unwrap();
    assert!(r.line.is_none());
    assert_eq!(r.failed_gates, vec!["P2_longitudinal".to_string()]);
    assert_eq!(r.diagnostics["gates"]["P2_longitudinal"]["computed_pass"], true);
    assert_eq!(r.diagnostics["V_S4_exp_mt"], ok.diagnostics["V_S4_exp_mt"]);
    let (rc, out, err) = cli(env!("CARGO_BIN_EXE_hepkit-q11"), None, &[], A.as_bytes());
    assert_eq!(rc, 0, "{err}");
    assert_eq!(out, format!("{}\n", ok.line.unwrap()));
}

#[test]
fn production_every_gate_through_timing_run_controls_and_consumers() {
    let ev = tmp_text("pA.nl1", A);
    let (rc, good, err) = timing(None, &["run", &ev]);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(good["events"][0]["ok"], true);
    let pg = tmp("prod_good", &good);
    let (rc, v, err) = timing(None, &["compare", &pg, &pg]);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(v["compare"]["complete"], true);
    let fx = tmp("pfx", &fixture("1.0", None));
    // xcmp partner: A with the opposite orientation; the otherwise passing pair succeeds first
    let (rc, v, err) = timing(None, &["xcmp", &tmp("pair_ok", &run_of(vec![rec(A, 0.0, "1e-9"), rec(A_FLIP, 0.0, "1e-9")])), "0", "1"]);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(v["xcmp"]["relation"], "orientation_pair_verified");
    assert_eq!(v["xcmp"]["pass_3u"], true);
    for g in hepkit_q11::GATES {
        let (rc, v, err) = timing(Some(g), &["run", &ev]);
        assert_eq!(rc, 3, "{g}: {err}");
        assert_eq!(v["test_forced_gate_failure"], g);
        let r = &v["events"][0];
        assert_eq!(r["ok"], false, "{g}");
        assert!(r.get("line").is_none(), "{g}: failed record carries a line");
        assert_eq!(r["failed_gates"], json!([g]), "{g}: exactly the targeted gate");
        let gates = &r["failed_raw_diagnostics"]["gates"];
        assert_eq!(gates[g]["forced_failure"], true);
        assert_eq!(gates[g]["computed_pass"], true, "{g}: production input passes unforced");
        for h in hepkit_q11::GATES {
            if h != g {
                assert_eq!(gates[h]["pass"], true, "{g}: {h}");
            }
        }
        let pf = tmp(&format!("forced_{g}"), &v);
        for args in [vec!["compare", pg.as_str(), pf.as_str()], vec!["compare", pf.as_str(), pg.as_str()]] {
            let (rc, c, _) = timing(None, &args);
            assert_eq!(rc, 3, "{g}");
            assert_eq!(c["compare"]["complete"], false);
            assert!(c["compare"]["comparisons"].as_array().unwrap().is_empty());
        }
        // a failed row can never be the reference run or alternate
        assert_input_error(&["reference", "--event", &ev, &fx, &pf], &format!("{g}: reference on failed run"));
        let (rc, c, _) = timing(None, &["reference", "--event", &ev, &fx, &pg, &pf]);
        assert_eq!(rc, 3, "{g}");
        assert_eq!(c["reference"]["complete"], false);
        // the real failed row in either selected xcmp position, next to an otherwise passing orientation partner
        // (distinct indices, verified relation otherwise): input error naming the failed record
        let failed = v["events"][0].clone();
        let p0 = tmp(&format!("xf0_{g}"), &json!({"events": [failed.clone(), rec(A_FLIP, 0.0, "1e-9")]}));
        assert_input_error_reason(&["xcmp", &p0, "0", "1"], &format!("{g}: xcmp failed row at 0"), &["event 0: record not ok"]);
        let p1 = tmp(&format!("xf1_{g}"), &json!({"events": [rec(A_FLIP, 0.0, "1e-9"), failed]}));
        assert_input_error_reason(&["xcmp", &p1, "0", "1"], &format!("{g}: xcmp failed row at 1"), &["event 1: record not ok"]);
    }
    // controls with a forced failure: no line anywhere, null repeat equality, exit 3
    let (rc, v, err) = timing(Some("P3_light_convention"), &["controls", &ev, &ev, &ev]);
    assert_eq!(rc, 3, "{err}");
    for t in ["A", "A_repeat", "X_exchange_p1p2", "O_orientation_flip"] {
        assert_eq!(v[t]["ok"], false, "{t}");
        assert!(v[t].get("line").is_none(), "{t}");
        assert_eq!(v[t]["failed_gates"], json!(["P3_light_convention"]), "{t}");
    }
    assert!(v["A_repeat_line_bitwise_equal"].is_null());
    // missing control input
    assert_input_error(&["controls", &ev, &ev, "/nonexistent/sr27c.nl1"], "controls missing input");
}

/// otherwise passing xcmp pair (F/Fm) and cont family (F, Fd3p, Fd3m, Fd4p, Fd4m) with verified relations
fn xcmp_ok() -> Vec<Value> {
    vec![rec(F, 0.0, "1e-9"), rec(FM, 0.0, "1e-9")]
}
fn cont_ok() -> Vec<Value> {
    [F, FD3P, FD3M, FD4P, FD4M].iter().zip([0.0, 1e-3, -1e-3, 1e-4, -1e-4]).map(|(e, s)| rec(e, s, "1e-9")).collect()
}
/// the gate mutations of an otherwise usable ok:true record: gate `g` false, or gate `g` missing. `ok`, `input`,
/// `line`, digest, series and the aggregate `all_internal_gates_pass: true` are kept, so only the gate entry differs.
fn gate_mutants(r: &Value, g: &str) -> Vec<(&'static str, Value)> {
    let mut f = r.clone();
    f["diag"]["gates"][g]["pass"] = json!(false);
    let mut m = r.clone();
    m["diag"]["gates"].as_object_mut().unwrap().remove(g);
    for x in [&f, &m] {
        assert_eq!(x["ok"], true);
        assert_eq!(x["input"], r["input"]);
        assert_eq!(x["line"], r["line"]);
        assert_eq!(x["diag"]["event_sha256"], r["diag"]["event_sha256"]);
        assert_eq!(x["diag"]["all_internal_gates_pass"], true);
    }
    vec![("false", f), ("missing", m)]
}

#[test]
fn selected_participants_with_a_false_or_missing_gate_are_rejected_at_every_position() {
    // clean success first, with exact relations verified from the recorded inputs
    let (rc, v, err) = timing(None, &["xcmp", &tmp("sel_x_ok", &run_of(xcmp_ok())), "0", "1"]);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(v["xcmp"]["relation"], "orientation_pair_verified");
    assert_eq!(v["xcmp"]["pass_3u"], true);
    let (rc, v, err) = timing(None, &["cont", &tmp("sel_c_ok", &run_of(cont_ok())), "0", "1", "2", "3", "4"]);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(v["cont"]["relation"]["verified"], true);
    assert!(v["cont"]["resolved_rows"].as_u64().unwrap() > 0);
    assert_eq!(v["cont"]["pass"], true);
    for g in hepkit_q11::GATES {
        for pos in 0..2 {
            for (kind, bad) in gate_mutants(&xcmp_ok()[pos], g) {
                let mut evs = xcmp_ok();
                evs[pos] = bad;
                // the relation is still exact: same invariants, opposite orientations
                let (d, oa, ob) = hepkit_q11::event_difference(evs[0]["input"].as_str().unwrap(), evs[1]["input"].as_str().unwrap()).unwrap();
                assert!(d.iter().all(|x| x == "0/1") && oa == -ob);
                let p = tmp(&format!("sel_x_{g}_{pos}_{kind}"), &run_of(evs));
                assert_input_error_reason(&["xcmp", &p, "0", "1"], &format!("xcmp {g} {kind} at {pos}"), &[&format!("event {pos}:"), g]);
            }
        }
        for pos in 0..5 {
            for (kind, bad) in gate_mutants(&cont_ok()[pos], g) {
                let mut evs = cont_ok();
                evs[pos] = bad;
                let p = tmp(&format!("sel_c_{g}_{pos}_{kind}"), &run_of(evs));
                assert_input_error_reason(&["cont", &p, "0", "1", "2", "3", "4"], &format!("cont {g} {kind} at {pos}"), &[&format!("event {pos}:"), g]);
            }
        }
        // compare: the mutated row is rejected for exactly this gate, in either run
        let good = tmp("sel_cmp_good", &run_of(vec![rec(A, 0.0, "1e-9")]));
        for (kind, bad) in gate_mutants(&rec(A, 0.0, "1e-9"), g) {
            let pb = tmp(&format!("sel_cmp_{g}_{kind}"), &run_of(vec![bad]));
            for (args, side) in [([good.as_str(), pb.as_str()], "rejected_run2"), ([pb.as_str(), good.as_str()], "rejected_run1")] {
                let (rc, v, err) = timing(None, &["compare", args[0], args[1]]);
                assert_eq!(rc, 3, "compare {g} {kind}: {err}");
                assert_eq!(v["compare"]["complete"], false);
                assert!(v["compare"]["comparisons"].as_array().unwrap().is_empty());
                let rej = v["compare"][side].as_array().unwrap();
                assert_eq!(rej.len(), 1);
                assert!(rej[0]["reason"].as_str().unwrap().contains(g), "compare {g} {kind}: {}", rej[0]);
            }
        }
    }
}

#[test]
fn reference_primary_and_alternate_with_a_false_or_missing_gate() {
    let fx = tmp("selr_fx", &fixture("1.0", None));
    let evf = tmp_text("selr_A.nl1", A);
    let good = rec(A, 0.0, "1e-9");
    let pg = tmp("selr_good", &run_of(vec![good.clone()]));
    let (rc, v, err) = timing(None, &["reference", "--event", &evf, &fx, &pg, &pg]);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(v["reference"]["complete"], true);
    for g in hepkit_q11::GATES {
        for (kind, bad) in gate_mutants(&good, g) {
            let pb = tmp(&format!("selr_{g}_{kind}"), &run_of(vec![bad]));
            // primary: refused (exit 2, empty stdout), the reason names the rejected row and the gate
            assert_input_error_reason(&["reference", "--event", &evf, &fx, &pb, &pg], &format!("reference primary {g} {kind}"),
                &["rejected rows", "\"index\":0", g]);
            // alternate: completed but incomplete (exit 3), the rejected alternate row names the gate
            let (rc, v, err) = timing(None, &["reference", "--event", &evf, &fx, &pg, &pb]);
            assert_eq!(rc, 3, "reference alternate {g} {kind}: {err}");
            assert_eq!(v["reference"]["complete"], false);
            assert_eq!(v["reference"]["arithmetic_complete"], false);
            let rej = v["reference"]["rejected_alt"].as_array().unwrap();
            assert_eq!(rej.len(), 1);
            assert!(rej[0]["reason"].as_str().unwrap().contains(g), "{}", rej[0]);
        }
    }
}

#[test]
fn production_real_failed_rows_at_every_selected_xcmp_and_cont_position() {
    // real failed rows: one production run with a forced gate over the six events of the xcmp pair and cont family
    let g = "P4_words_finite_converged";
    let files: Vec<String> = [("F", F), ("Fm", FM), ("Fd3p", FD3P), ("Fd3m", FD3M), ("Fd4p", FD4P), ("Fd4m", FD4M)].iter()
        .map(|(n, e)| tmp_text(&format!("real_{n}.nl1"), e)).collect();
    let mut args = vec!["run"];
    args.extend(files.iter().map(|s| s.as_str()));
    let (rc, run, err) = timing(Some(g), &args);
    assert_eq!(rc, 3, "{err}");
    let real: Vec<Value> = run["events"].as_array().unwrap().clone();
    assert_eq!(real.len(), 6);
    for (r, e) in real.iter().zip([F, FM, FD3P, FD3M, FD4P, FD4M]) {
        assert_eq!(r["ok"], false);
        assert!(r.get("line").is_none());
        assert_eq!(r["input"], e);
        assert_eq!(r["failed_gates"], json!([g]));
        assert_eq!(r["failed_raw_diagnostics"]["gates"][g]["computed_pass"], true);
    }
    // xcmp: the real failed F or Fm row replaces the same event in the otherwise passing pair
    for pos in 0..2 {
        let mut evs = xcmp_ok();
        evs[pos] = real[pos].clone();
        let p = tmp(&format!("real_x_{pos}"), &run_of(evs));
        assert_input_error_reason(&["xcmp", &p, "0", "1"], &format!("xcmp real failed row at {pos}"), &[&format!("event {pos}: record not ok")]);
    }
    // cont: the real failed row of the same event at each of the five selected positions
    let cont_real = [&real[0], &real[2], &real[3], &real[4], &real[5]];
    for pos in 0..5 {
        let mut evs = cont_ok();
        evs[pos] = cont_real[pos].clone();
        let p = tmp(&format!("real_c_{pos}"), &run_of(evs));
        assert_input_error_reason(&["cont", &p, "0", "1", "2", "3", "4"], &format!("cont real failed row at {pos}"), &[&format!("event {pos}: record not ok")]);
    }
}

// ---------------------------------------------------------------------------- exact planar construction
/// exact rational with i128 parts (reduced, positive denominator); every operation is overflow-checked
#[derive(Clone, Copy, PartialEq, Debug)]
struct Q(i128, i128);
fn gcd(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}
fn q(n: i128, d: i128) -> Q {
    assert!(d != 0);
    let g = gcd(n, d);
    let s = if d < 0 { -1 } else { 1 };
    Q(s * n / g, s * d / g)
}
impl std::ops::Add for Q {
    type Output = Q;
    fn add(self, o: Q) -> Q {
        let g = gcd(self.1, o.1);
        let n = self.0.checked_mul(o.1 / g).unwrap().checked_add(o.0.checked_mul(self.1 / g).unwrap()).unwrap();
        q(n, (self.1 / g).checked_mul(o.1).unwrap())
    }
}
impl std::ops::Sub for Q {
    type Output = Q;
    fn sub(self, o: Q) -> Q {
        self + Q(-o.0, o.1)
    }
}
impl std::ops::Mul for Q {
    type Output = Q;
    fn mul(self, o: Q) -> Q {
        let (g1, g2) = (gcd(self.0, o.1).max(1), gcd(o.0, self.1).max(1));
        q((self.0 / g1).checked_mul(o.0 / g2).unwrap(), (self.1 / g2).checked_mul(o.1 / g1).unwrap())
    }
}
fn qi(n: i128) -> Q {
    Q(n, 1)
}
fn tok(x: Q) -> String {
    format!("{}/{}", x.0, x.1)
}
type V4 = [Q; 4];
fn dot(a: &V4, b: &V4) -> Q {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}
fn scale(c: Q, a: &V4) -> V4 {
    [c * a[0], c * a[1], c * a[2], c * a[3]]
}
/// Planar 2 -> 3 point with rational momenta, all y components exactly zero (so p1..p5 span at most three dimensions
/// and the Gram determinant of (p1,p2,p3,p4) is exactly zero). Rest frame of p1 + p2, units of mt:
///   m = 1250/1733 (m^2 = h), p5 = m (5/3, -4/3, 0, 0), p3 = (E3, x, 0, z), p4 = (E3, x, 0, -z) with x = 2m/3,
///   z = x^2/2, E3 = 1 + x^2/2, beams along the unit direction (3/5, 0, 4/5) with energy W/2, W = 2 E3 + 5m/3.
/// Returns the event line and the exact invariants (s, t13, t14, t23, t24).
fn planar_construction() -> (String, [Q; 5]) {
    let (zero, one, two) = (qi(0), qi(1), qi(2));
    let m = q(1250, 1733);
    assert_eq!(m * m, q(hepkit_q11::H_EXACT.0 as i128, hepkit_q11::H_EXACT.1 as i128), "m^2 = h exactly");
    let p5: V4 = [q(5, 3) * m, q(-4, 3) * m, zero, zero];
    let x = q(2, 3) * m;
    let z = x * x * q(1, 2);
    let e3 = one + x * x * q(1, 2);
    let p3: V4 = [e3, x, zero, z];
    let p4: V4 = [e3, x, zero, zero - z];
    let w = two * e3 + q(5, 3) * m;
    let half_w = w * q(1, 2);
    let p1 = scale(half_w, &[one, q(3, 5), zero, q(4, 5)]);
    let p2 = scale(half_w, &[one, q(-3, 5), zero, q(-4, 5)]);
    // exact mass shells and momentum conservation, all y components zero
    assert_eq!(dot(&p1, &p1), zero);
    assert_eq!(dot(&p2, &p2), zero);
    assert_eq!(dot(&p3, &p3), one);
    assert_eq!(dot(&p4, &p4), one);
    assert_eq!(dot(&p5, &p5), m * m);
    for k in 0..4 {
        assert_eq!(p1[k] + p2[k], p3[k] + p4[k] + p5[k], "momentum conservation component {k}");
    }
    assert!([&p1, &p2, &p3, &p4, &p5].iter().all(|p| p[2] == zero), "planar: every y component is zero");
    // positive energies, and p3, p4 not collinear with the beam (a genuinely planar, not collinear, configuration)
    assert!([&p1, &p2, &p3, &p4, &p5].iter().all(|p| p[0].0 > 0));
    assert!(p3[1] * p1[3] != p3[3] * p1[1] && p4[1] * p1[3] != p4[3] * p1[1]);
    let s = two * dot(&p1, &p2);
    let t = |a: &V4, b: &V4| one - two * dot(a, b);
    let inv = [s, t(&p1, &p3), t(&p1, &p4), t(&p2, &p3), t(&p2, &p4)];
    let line = format!("NL1v1 {} {} {} {} {} 1\n", tok(inv[0]), tok(inv[1]), tok(inv[2]), tok(inv[3]), tok(inv[4]));
    (line, inv)
}
/// frozen output of `planar_construction` (the construction must reproduce it exactly)
const PLANAR: &str = "NL1v1 8612387899914304/730599330219201 -1112105457790951/730599330219201 -175124468643439/81177703357689 -37327998273271/9019744817521 -2559553100134951/730599330219201 1\n";
const PLANAR_SHA256: &str = "dd17b7421451c93a408a43677b5b52b64ed2204bbb6c3f12cbb600089ab57323";

#[test]
fn exact_planar_event_takes_the_gram_branch() {
    let (line, inv) = planar_construction();
    assert_eq!(line, PLANAR, "planar construction changed: {line:?} sha256 {}", sha(&line));
    assert_eq!(sha(&line), PLANAR_SHA256);
    let gram = "Gram determinant of (p1,p2,p3,p4) not negative";
    // above threshold: s - 4 - h > 0 and (s - 4 - h)^2 > 16 h, exactly
    let h = q(hepkit_q11::H_EXACT.0 as i128, hepkit_q11::H_EXACT.1 as i128);
    let xs = inv[0] - qi(4) - h;
    assert!(xs.0 > 0 && (xs * xs - qi(16) * h).0 > 0, "planar event must be above threshold");
    // library: the exact Gram branch, nothing earlier and nothing later
    let e = hepkit_q11::check_input(&line).unwrap_err();
    assert!(e.contains(gram), "{e}");
    // ordinary CLI: exit 2, empty stdout, the same reason
    let (rc, out, err) = cli(env!("CARGO_BIN_EXE_hepkit-q11"), None, &[], line.as_bytes());
    assert_eq!(rc, 2, "{err}");
    assert!(out.is_empty());
    assert!(err.contains(gram), "{err}");
    // q11-timing run: an error record without line, exit 3
    let (rc, v, err) = timing(None, &["run", &tmp_text("planar.nl1", &line)]);
    assert_eq!(rc, 3, "{err}");
    assert_eq!(v["events"][0]["ok"], false);
    assert!(v["events"][0].get("line").is_none());
    assert!(v["events"][0]["error"].as_str().unwrap().contains(gram));
    // the point is on the Gram boundary: moving t24 by +-1/10^6 accepts exactly one side; the other side keeps the
    // Gram error (no other check decides)
    let side = |d: Q| -> Result<(), String> {
        let l = format!("NL1v1 {} {} {} {} {} 1\n", tok(inv[0]), tok(inv[1]), tok(inv[2]), tok(inv[3]), tok(inv[4] + d));
        hepkit_q11::check_input(&l)
    };
    let (plus, minus) = (side(q(1, 1000000)), side(q(-1, 1000000)));
    assert!(plus.is_ok() != minus.is_ok(), "exactly one side admissible: {plus:?} {minus:?}");
    let rejected = if plus.is_ok() { minus } else { plus };
    assert!(rejected.unwrap_err().contains(gram));
}
