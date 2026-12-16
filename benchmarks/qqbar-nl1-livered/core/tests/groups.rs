//! Group-callback entry. All callbacks here are test fixtures (see tests/common); they exercise plumbing,
//! enforcement and the exact signed sum only. No physics values, no stored numbers.
mod common;
use common::*;
use qqlive_core::groups::*;
use qqlive_core::packet::{Status, parse_packet};
use qqlive_core::groups;
use qqlive_core::util::*;

const A: &str = include_str!("events/A.nl1");
const B: &str = include_str!("events/B.nl1");
const C: &str = include_str!("events/C.nl1");
const D: &str = include_str!("events/D.nl1");
const E: &str = include_str!("events/E.nl1");

fn mutate_packet(p: &str, f: &dyn Fn(&mut serde_json::Value)) -> String {
    let mut v: serde_json::Value = serde_json::from_str(p).unwrap();
    f(&mut v);
    serde_json::to_string(&v).unwrap()
}

#[test]
fn groups_exact_signed_sum_and_unauthenticated_status() {
    let mut shas = std::collections::BTreeSet::new();
    let flipped = A.replace(" 1\n", " -1\n");
    for line in [A, B, C, D, E, flipped.as_str()] {
        let r = groups::evaluate_groups(line, &fixture_callbacks()).unwrap();
        assert_eq!(r.event_sha256, sha_hex(line.as_bytes()));
        assert_eq!(r.status, GroupStatus::CompleteUnauthenticated, "validated claims are never adopted");
        let order: Vec<&str> = r.packets.iter().map(|p| p.role.as_str()).collect();
        assert_eq!(order, ["q36", "mixed8", "topline8", "topside6", "q11", "triangle6", "penta4", "crossline8"]);
        // independent exact sum (signs kept) over the very packets the callbacks returned
        let texts: Vec<String> = GROUPS.iter().flat_map(|(_, roles)| roles.iter().map(|ro| fixture_packet(line, ro, Status::Validated, &[], false, FIXTURE_METHOD))).collect();
        let mut negatives = 0;
        for k in 0..5 {
            for part in 0..2 {
                let mut acc = rz();
                let mut err = rz();
                for t in &texts {
                    let p = parse_packet(t).unwrap();
                    let v = &p.coeffs[k][part].as_ref().unwrap().value;
                    if v.is_negative() {
                        negatives += 1;
                    }
                    acc = &acc + v;
                    err = &err + &p.coeffs[k][part + 2].as_ref().unwrap().value;
                }
                assert_eq!(r.values[k][part], acc);
                assert_eq!(r.errors[k][part].as_ref().unwrap(), &err);
            }
        }
        assert!(negatives > 0, "fixture must exercise signed terms");
        let j: serde_json::Value = serde_json::from_str(&r.json).unwrap();
        assert_eq!(j["schema"], SCHEMA);
        assert_eq!(j["status"], "complete_unauthenticated");
        assert_eq!(j["n_ids"], 87);
        assert_eq!(j["status_claims"]["penta4"], "validated");
        assert!(!r.json.contains("complete_validated"));
        assert_eq!(j["exact_eps_m4_to_0"][0][0]["value"], rstr(&r.values[0][0]));
        // crate-root JSON entry is the same report
        assert_eq!(qqlive_core::evaluate_groups(line, &fixture_callbacks()).unwrap(), r.json);
        assert!(shas.insert(r.event_sha256.clone()));
    }
}

fn diag_penta4(l: &str) -> Result<String, String> {
    Ok(fixture_packet(l, "penta4", Status::Diagnostic, &["uncertainty of the finite part not yet available".into()], true, FIXTURE_METHOD) + "\n")
}

#[test]
fn groups_diagnostic_and_unavailable_uncertainty() {
    let cb = GroupCallbacks { penta4: diag_penta4, ..fixture_callbacks() };
    let r = groups::evaluate_groups(C, &cb).unwrap();
    assert_eq!(r.status, GroupStatus::CompleteDiagnostic);
    assert!(r.errors[4][0].is_none(), "missing uncertainty is never zero");
    assert!(r.errors[4][1].is_some());
    let j: serde_json::Value = serde_json::from_str(&r.json).unwrap();
    assert!(j["coeffs_eps_m4_to_0"][4][2].is_null());
    assert_eq!(j["status_claims"]["penta4"], "diagnostic");
}

// ---- refusal fixtures (each a distinct plain fn) ----
fn bad_empty(_: &str) -> Result<String, String> {
    Ok(String::new())
}
fn bad_err(_: &str) -> Result<String, String> {
    Err("source not ready".into())
}
fn bad_extra_line(l: &str) -> Result<String, String> {
    Ok(fx_q11(l)? + &fx_q11(l)?)
}
fn bad_blank_tail(l: &str) -> Result<String, String> {
    Ok(fx_q11(l)? + "\n")
}
fn bad_no_lf(l: &str) -> Result<String, String> {
    Ok(fx_q11(l)?.trim_end().to_string())
}
fn bad_crlf(l: &str) -> Result<String, String> {
    Ok(fx_q11(l)?.replace('\n', "\r\n"))
}
fn bad_trailing_space(l: &str) -> Result<String, String> {
    Ok(fx_q11(l)?.replace('\n', " \n"))
}
fn bad_trailing_data(l: &str) -> Result<String, String> {
    Ok(fx_q11(l)?.replace('\n', "{}\n"))
}
fn bad_order(l: &str) -> Result<String, String> {
    fixture_lines(l, &["topside6", "topline8"])
}
fn bad_spoof_role(l: &str) -> Result<String, String> {
    fixture_lines(l, &["penta4"])
}
fn bad_dup_role(l: &str) -> Result<String, String> {
    fixture_lines(l, &["q36", "q36"])
}
fn bad_one_of_two(l: &str) -> Result<String, String> {
    fixture_lines(l, &["q36"])
}
fn bad_wrong_event(_: &str) -> Result<String, String> {
    fixture_lines(B, &["q11"])
}
fn bad_huge_exp(l: &str) -> Result<String, String> {
    Ok(mutate_packet(fx_q11(l)?.trim_end(), &|v| v["coeffs"][0][0] = "1e999".into()) + "\n")
}
fn bad_exp_401(l: &str) -> Result<String, String> {
    Ok(mutate_packet(fx_q11(l)?.trim_end(), &|v| v["coeffs"][2][1] = "-4.5e401".into()) + "\n")
}
fn bad_bare_number(l: &str) -> Result<String, String> {
    Ok(mutate_packet(fx_q11(l)?.trim_end(), &|v| v["coeffs"][0][0] = serde_json::json!(1.5)) + "\n")
}
fn bad_ids(l: &str) -> Result<String, String> {
    Ok(mutate_packet(fx_q11(l)?.trim_end(), &|v| {
        v["ids"].as_object_mut().unwrap().remove("D042");
    }) + "\n")
}
fn bad_id_hash(l: &str) -> Result<String, String> {
    Ok(mutate_packet(fx_q11(l)?.trim_end(), &|v| v["ids"]["D042"] = "0".repeat(32).into()) + "\n")
}
fn bad_extra_key(l: &str) -> Result<String, String> {
    Ok(mutate_packet(fx_q11(l)?.trim_end(), &|v| v["validated_by"] = "self".into()) + "\n")
}
fn bad_dup_key(l: &str) -> Result<String, String> {
    Ok(fx_q11(l)?.replacen('{', "{\"role\":\"q11\",", 1))
}
fn bad_synthetic(l: &str) -> Result<String, String> {
    Ok(fixture_packet(l, "q11", Status::Validated, &[], false, "SYNTHETIC-TEST-ONLY generated decimals") + "\n")
}
fn bad_nonascii(l: &str) -> Result<String, String> {
    Ok(fx_q11(l)?.replacen("test fixture", "test fixtur\u{e9}", 1))
}
fn bad_oversize(_: &str) -> Result<String, String> {
    Ok("x".repeat(MAX_GROUP_OUTPUT + 1))
}
fn must_not_run(_: &str) -> Result<String, String> {
    panic!("callbacks must not run for an invalid event")
}

#[test]
fn groups_refusals() {
    let q11_cases: Vec<(GroupFn, &str)> = vec![
        (bad_empty, "missing output"),
        (bad_err, "callback failed"),
        (bad_extra_line, "expected exactly 1"),
        (bad_blank_tail, "expected exactly 1"),
        (bad_no_lf, "end with LF"),
        (bad_crlf, "CR"),
        (bad_trailing_space, "whitespace"),
        (bad_trailing_data, "trailing data"),
        (bad_spoof_role, "role/order mismatch"),
        (bad_wrong_event, "wrong event"),
        (bad_huge_exp, "out of bounds"),
        (bad_exp_401, "out of bounds"),
        (bad_bare_number, "decimal string"),
        (bad_ids, "ID set mismatch"),
        (bad_id_hash, "stable hash mismatch"),
        (bad_extra_key, "key set mismatch"),
        (bad_dup_key, "duplicate key"),
        (bad_synthetic, "SYNTHETIC"),
        (bad_nonascii, "non-ASCII"),
        (bad_oversize, "larger than"),
    ];
    for (f, want) in q11_cases {
        let e = groups::evaluate_groups(A, &GroupCallbacks { q11: f, ..fixture_callbacks() }).err().expect("refusal expected");
        assert!(e.contains(want) && e.contains("q11"), "{want}: {e}");
    }
    let e = groups::evaluate_groups(A, &GroupCallbacks { topline8_topside6: bad_order, ..fixture_callbacks() }).err().unwrap();
    assert!(e.contains("role/order mismatch"), "{e}");
    for f in [bad_dup_role as GroupFn, bad_one_of_two] {
        assert!(groups::evaluate_groups(A, &GroupCallbacks { q36_mixed8: f, ..fixture_callbacks() }).is_err());
    }
    // the same function in two slots is refused before any call
    let e = groups::evaluate_groups(A, &GroupCallbacks { q11: fx_penta4, ..fixture_callbacks() }).err().unwrap();
    assert!(e.contains("same function"), "{e}");
    // invalid or unphysical event: refused before any callback runs
    let all_panic = GroupCallbacks {
        q36_mixed8: must_not_run,
        topline8_topside6: fx_topline8_topside6,
        q11: fx_q11,
        triangle6: fx_triangle6,
        penta4: fx_penta4,
        crossline8: fx_crossline8,
    };
    for bad in ["NL1v1 5/1 -13/3 -44/13 -44/9 -67/11 1\n", "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1", ""] {
        assert!(groups::evaluate_groups(bad, &all_panic).is_err());
    }
}
