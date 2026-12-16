//! Integration tests. Test selection is frozen in tests/SELECTION.txt (values-independent).
//! Events: contract A and B, plus fresh C (sqrt(s)=1000 GeV), D, E from `fresh::FRESH`.
//! Packets used for summation are SYNTHETIC ONLY (tests/synthetic/, method marked SYNTHETIC-TEST-ONLY):
//! deterministic made-up decimals, not physics, never to be compared with any amplitude.
use qqlive_core::packet::{Status, parse_packet, render_packet};
use qqlive_core::util::*;
use qqlive_core::*;

const A: &str = include_str!("events/A.nl1");
const B: &str = include_str!("events/B.nl1");

fn fresh_lines() -> Vec<String> {
    fresh::FRESH.iter().map(|s| fresh::fresh_line(s).expect("fresh event physical")).collect()
}

#[test]
fn contract_bundle_and_constants() {
    let c = contract::contract();
    assert_eq!(c.roster.len(), 8);
    assert_eq!(c.roster.values().map(|m| m.len()).sum::<usize>(), 87);
    assert_eq!(c.a_line, A);
    assert_eq!(c.b_line, B);
    assert_eq!(rstr(&event::h()), "1562500/3003289");
    assert_eq!(rstr(&event::mt()), "1733/10");
}

#[test]
fn event_intake_strict() {
    let ev = event::parse_line(A).unwrap();
    assert_eq!(ev.sha256, sha_hex(A.as_bytes()));
    let bad = [
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1",          // no LF
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\r\n",      // CR
        "NL1v1  171/11 -13/3 -44/13 -44/9 -67/11 1\n",       // double space
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1 \n",       // trailing space
        "NL1v1 342/22 -13/3 -44/13 -44/9 -67/11 1\n",        // not reduced
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 0\n",        // orientation
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 +1\n",       // orientation
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67 1\n",           // missing /1
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/-11 1\n",       // signed den
        "NL1v1 171/11 -13/3 -44/13 -44/9 -067/11 1\n",       // leading zero
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/0 1\n",         // zero den
        "NL1v1 171/11 -13/3 -44/13 -44/9 1\n",               // 6 tokens
        "NL1v2 171/11 -13/3 -44/13 -44/9 -67/11 1\n",        // tag
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\nNL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n", // two lines
        "NL1v1 171/11 -13/3 -44/13 -44/9 nan 1\n",
        "NL1v1 171/11 -13/3 -44/13 -44/9 6.5/1 1\n",
        "NL1v1 -0/1 -13/3 -44/13 -44/9 -67/11 1\n",
    ];
    for b in bad {
        assert!(event::parse_line(b).is_err(), "accepted {b:?}");
    }
}

#[test]
fn unphysical_refused() {
    // below threshold, and a planar/non-real point (t's inconsistent)
    for b in ["NL1v1 5/1 -13/3 -44/13 -44/9 -67/11 1\n", "NL1v1 171/11 0/1 0/1 0/1 0/1 1\n", "NL1v1 171/11 100/1 -44/13 -44/9 -67/11 1\n"] {
        assert!(event::parse_line(b).is_err(), "accepted unphysical {b:?}");
        assert!(evaluate(b).is_err());
    }
}

#[test]
fn realize_a_b_and_fresh_exact_and_certified() {
    let mut lines = vec![A.to_string(), B.to_string()];
    lines.extend(fresh_lines());
    let mut shas = std::collections::BTreeSet::new();
    for l in &lines {
        let ev = event::parse_line(l).unwrap();
        let r = realize::realize(&ev).unwrap();
        assert_eq!(r.det_sign_rounded, ev.orientation);
        assert_eq!(r.proofs_strict + r.proofs_tie + r.proofs_zero, 20 + 2 + 6 + 7);
        // rounded momenta: component relative error <= 2^-53, invariant shifts tiny but checked exactly
        assert!(r.max_component_rel_err <= rq(1, 1 << 52));
        let j = r.to_json();
        assert_eq!(j["exact_identities"]["shells_exact"], true);
        assert_eq!(j["binary64"]["rounded_momenta_exact_checks"]["orientation_certified"], true);
        assert!(shas.insert(ev.sha256.clone()));
        // determinism
        assert_eq!(evaluate(l).unwrap(), evaluate(l).unwrap());
    }
    // fresh C has sqrt(s) = 1000 GeV exactly: s * mt^2 == 10^6
    let c = event::parse_line(&fresh_lines()[0]).unwrap();
    assert_eq!(&c.vars[0] * &event::mt2(), ri(1_000_000));
    // fresh points genuinely differ from A and B in every variable
    let a = event::parse_line(A).unwrap();
    let b = event::parse_line(B).unwrap();
    for f in fresh_lines() {
        let e = event::parse_line(&f).unwrap();
        for i in 0..5 {
            assert!(e.vars[i] != a.vars[i] && e.vars[i] != b.vars[i]);
        }
    }
}

#[test]
fn orientation_flip_changes_only_y() {
    let flipped = A.replace(" 1\n", " -1\n");
    let ra = realize::realize(&event::parse_line(A).unwrap()).unwrap();
    let rf = realize::realize(&event::parse_line(&flipped).unwrap()).unwrap();
    assert_ne!(ra.event.sha256, rf.event.sha256);
    for i in 0..5 {
        for mu in 0..4 {
            let (x, y) = (ra.p64[i][mu], rf.p64[i][mu]);
            if mu == 2 { assert_eq!(x, -y) } else { assert_eq!(x.to_bits(), y.to_bits()) }
        }
    }
    assert_eq!(rf.det_sign_rounded, -1);
}

// ---------------- SYNTHETIC packets (segregated; not physics) ----------------

fn synth_coeffs(seed: i64, null_err: bool) -> [[Option<String>; 4]; 5] {
    let mut c: [[Option<String>; 4]; 5] = Default::default();
    for k in 0..5 {
        let a = seed * 7 + k as i64;
        c[k][0] = Some(format!("{}.{:03}e{}", (a % 9) + 1, (a * 37) % 1000, (k as i64) - 2));
        c[k][1] = Some(format!("-{}.{:02}e-1", (a % 5) + 1, (a * 13) % 100));
        c[k][2] = if null_err && k == 4 { None } else { Some(format!("{}e-9", (a % 7) + 1)) };
        c[k][3] = Some(format!("{}e-10", (a % 3) + 1));
    }
    c
}

fn synth_set(line: &str, null_role: Option<&str>) -> Vec<String> {
    let sha = sha_hex(line.as_bytes());
    contract::contract()
        .roster
        .keys()
        .enumerate()
        .map(|(i, role)| {
            let nul = Some(role.as_str()) == null_role;
            let st = if nul { Status::Diagnostic } else { Status::Validated };
            render_packet(&sha, role, "SYNTHETIC-TEST-ONLY generated decimals, not physics", st, &[], &synth_coeffs(i as i64 + 1, nul)).unwrap()
        })
        .collect()
}

#[test]
fn synthetic_sum_complete_exact() {
    for line in [A.to_string(), B.to_string(), fresh_lines()[0].clone()] {
        let set = synth_set(&line, None);
        let refs: Vec<&str> = set.iter().map(|s| s.as_str()).collect();
        let r = sum::sum_packets(&line, &refs).unwrap();
        let j = &r.json;
        // synthetic marker always holds the result as diagnostic
        assert_eq!(j["status"], "complete_diagnostic");
        assert_eq!(j["n_ids"], 87);
        assert!(j["provenance"].as_str().unwrap().starts_with("UNTRUSTED"));
        // exact check of eps^-4 real part against an independent exact sum of the strings
        let mut acc = rz();
        for p in &set {
            let pk = parse_packet(p).unwrap();
            acc = &acc + &pk.coeffs[0][0].as_ref().unwrap().value;
        }
        assert_eq!(j["exact_eps_m4_to_0"][0][0]["value"], rstr(&acc));
        // order independence
        let mut rev = refs.clone();
        rev.reverse();
        assert_eq!(sum::sum_packets(&line, &rev).unwrap().json, r.json);
    }
}

#[test]
fn synthetic_cancellation_is_exact() {
    // values that cancel catastrophically in f64 sum exactly to the small remainder
    let sha = sha_hex(A.as_bytes());
    let roles: Vec<String> = contract::contract().roster.keys().cloned().collect();
    let big = ["1e300", "-1e300", "3.000000000000000000000000000001", "1e-30", "-3", "2.5e10", "-2.5e10", "0"];
    let set: Vec<String> = roles
        .iter()
        .zip(big.iter())
        .map(|(r, v)| {
            let mut c: [[Option<String>; 4]; 5] = Default::default();
            for k in 0..5 {
                c[k] = [Some(v.to_string()), Some("0".into()), Some("0".into()), Some("0".into())];
            }
            render_packet(&sha, r, "SYNTHETIC-TEST-ONLY cancellation", Status::Validated, &[], &c).unwrap()
        })
        .collect();
    let refs: Vec<&str> = set.iter().map(|s| s.as_str()).collect();
    let r = sum::sum_packets(A, &refs).unwrap();
    // 3.000000000000000000000000000001 + 1e-30 - 3 = 2e-30 exactly
    assert_eq!(r.json["exact_eps_m4_to_0"][0][0]["value"], "1/500000000000000000000000000000");
    assert_eq!(r.json["coeffs_eps_m4_to_0"][0][0], "2.000000000000000000000000000000000e-30");
    assert_eq!(r.json["coeffs_eps_m4_to_0"][0][2], "0");
}

#[test]
fn synthetic_refusals() {
    let set = synth_set(A, None);
    let refs: Vec<&str> = set.iter().map(|s| s.as_str()).collect();
    // missing role
    assert!(sum::sum_packets(A, &refs[1..]).unwrap_err().contains("missing roles"));
    // overlap (same role twice, different bytes)
    let mut dup = refs.clone();
    let alt = set[0].replace("SYNTHETIC-TEST-ONLY generated", "SYNTHETIC-TEST-ONLY regenerated");
    dup.push(&alt);
    assert!(sum::sum_packets(A, &dup).unwrap_err().contains("overlap"));
    // identical bytes twice
    let mut dup2 = refs.clone();
    dup2.push(refs[0]);
    assert!(sum::sum_packets(A, &dup2).is_err());
    // wrong event
    assert!(sum::sum_packets(B, &refs).unwrap_err().contains("wrong event"));
    // unphysical event line
    assert!(sum::sum_packets("NL1v1 5/1 -13/3 -44/13 -44/9 -67/11 1\n", &refs).is_err());
}

#[test]
fn synthetic_null_uncertainty_is_diagnostic_not_zero() {
    let set = synth_set(A, Some("q36"));
    let refs: Vec<&str> = set.iter().map(|s| s.as_str()).collect();
    let r = sum::sum_packets(A, &refs).unwrap();
    assert_eq!(r.json["status"], "complete_diagnostic");
    assert!(r.json["coeffs_eps_m4_to_0"][4][2].is_null());
    assert!(!r.json["coeffs_eps_m4_to_0"][4][3].is_null());
    assert!(r.json["held"].as_array().unwrap().iter().any(|h| h.as_str().unwrap().starts_with("q36:uncertainty_unavailable:eps0:err_re")));
}

#[test]
fn validated_classification_needs_all_claims() {
    // non-synthetic method text, all validated, full errors -> validated BY PAYLOAD CLAIMS only (test-local)
    let sha = sha_hex(A.as_bytes());
    let set: Vec<String> = contract::contract()
        .roster
        .keys()
        .enumerate()
        .map(|(i, r)| render_packet(&sha, r, "unit-test fixture decimals", Status::Validated, &[], &synth_coeffs(i as i64, false)).unwrap())
        .collect();
    let refs: Vec<&str> = set.iter().map(|s| s.as_str()).collect();
    let r = sum::sum_packets(A, &refs).unwrap();
    assert!(r.validated_claims);
    assert_eq!(r.json["status"], "complete_validated_by_payload_claims");
    assert!(r.json["provenance"].as_str().unwrap().starts_with("UNTRUSTED"));
}

#[test]
fn packet_parser_strict() {
    let sha = sha_hex(A.as_bytes());
    let good = render_packet(&sha, "penta4", "SYNTHETIC-TEST-ONLY", Status::Validated, &[], &synth_coeffs(3, false)).unwrap();
    assert!(parse_packet(&good).is_ok());
    let v: serde_json::Value = serde_json::from_str(&good).unwrap();
    let mutate = |f: &dyn Fn(&mut serde_json::Value)| {
        let mut w = v.clone();
        f(&mut w);
        serde_json::to_string(&w).unwrap()
    };
    let bads: Vec<String> = vec![
        mutate(&|w| { w["extra"] = "x".into(); }),
        mutate(&|w| { w.as_object_mut().unwrap().remove("issues"); }),
        mutate(&|w| { w["schema"] = "pp-tth-nl1-v0".into(); }),
        mutate(&|w| { w["role"] = "penta5".into(); }),
        mutate(&|w| { w["role"] = "q11".into(); }),                          // ids mismatch role
        mutate(&|w| { w["ids"].as_object_mut().unwrap().remove("D107"); }),
        mutate(&|w| { w["ids"]["D999"] = "00".into(); }),
        mutate(&|w| { w["ids"]["D107"] = "00000000000000000000000000000000".into(); }),
        mutate(&|w| { w["status"] = "trusted".into(); }),
        mutate(&|w| { w["method"] = "   ".into(); }),
        mutate(&|w| { w["method"] = 3.into(); }),
        mutate(&|w| { w["issues"] = serde_json::json!(["a", "a"]); }),
        mutate(&|w| { w["coeffs"][0][2] = serde_json::Value::Null; }),    // null err with validated
        mutate(&|w| { w["coeffs"][0][0] = serde_json::Value::Null; }),    // null value
        mutate(&|w| { w["coeffs"][0][0] = "NaN".into(); }),
        mutate(&|w| { w["coeffs"][0][0] = "inf".into(); }),
        mutate(&|w| { w["coeffs"][0][0] = "1e999".into(); }),
        mutate(&|w| { w["coeffs"][0][0] = "+1".into(); }),
        mutate(&|w| { w["coeffs"][0][0] = " 1".into(); }),
        mutate(&|w| { w["coeffs"][0][0] = "01".into(); }),
        mutate(&|w| { w["coeffs"][0][0] = "1.".into(); }),
        mutate(&|w| { w["coeffs"][0][0] = "0x10".into(); }),
        mutate(&|w| { w["coeffs"][0][0] = serde_json::json!(1.5); }),   // bare number
        mutate(&|w| { w["coeffs"][0][2] = "-1e-9".into(); }),
        mutate(&|w| { w["coeffs"][0][2] = "-0".into(); }),
        mutate(&|w| { w["coeffs"].as_array_mut().unwrap().pop(); }),
        mutate(&|w| { w["coeffs"][1].as_array_mut().unwrap().pop(); }),
        mutate(&|w| { w["event_sha256"] = sha.to_uppercase().into(); }),
    ];
    for (i, b) in bads.iter().enumerate() {
        assert!(parse_packet(b).is_err(), "bad #{i} accepted");
    }
    // duplicate keys (top level, role key, nested ID key), non-ASCII, trailing data
    let dup_top = good.replacen("{", "{\"role\":\"penta4\",", 1);
    let dup_id = good.replacen("\"D107\":", "\"D107\":\"x\",\"D107\":", 1);
    for b in [dup_top, dup_id, good.replacen("SYNTHETIC", "SYNTH\u{e9}TIC", 1), format!("{good} {{}}")] {
        assert!(parse_packet(&b).is_err());
    }
    // diagnostic with null errors is allowed and held
    let d = render_packet(&sha, "penta4", "SYNTHETIC-TEST-ONLY", Status::Diagnostic, &["branch control pending".into()], &synth_coeffs(3, true)).unwrap();
    let p = parse_packet(&d).unwrap();
    assert!(p.held.iter().any(|h| h == "status_diagnostic"));
    assert!(p.held.iter().any(|h| h.starts_with("uncertainty_unavailable")));
    assert!(p.held.iter().any(|h| h.starts_with("issues_reported")));
}

#[test]
fn decimal_render_and_parse() {
    let (q, hu) = parse_decimal_strict("-1.250e-3").unwrap();
    assert_eq!(rstr(&q), "-1/800");
    assert_eq!(rstr(&hu), "1/2000000");
    assert_eq!(render_decimal(&rq(1, 3), 4, 0).0, "3.333e-1");
    assert_eq!(render_decimal(&rq(1, 3), 4, 1).0, "3.334e-1");
    assert_eq!(render_decimal(&rq(-1, 3), 4, 1).0, "-3.333e-1");
    assert_eq!(render_decimal(&rq(9999, 1000), 3, 0).0, "1.000e1");
    let (s, v) = render_decimal(&rq(2, 3), 34, 0);
    assert_eq!(parse_decimal_strict(&s).unwrap().0, v);
}
