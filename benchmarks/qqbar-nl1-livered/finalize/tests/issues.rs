//! Regressions for the 0.4.0 review findings, on LABELLED SYNTHETIC fixtures only: missing record members must be
//! refused (never a panic) on every entry and on the command line; the lower frame is one compact JSON line and a
//! packet text one JSON line; packet methods and issues, the qqlive-core role records and its trust warnings are
//! carried verbatim and no payload claim is upgraded. 0.5.0 review findings (a07-a10): the original UTF-8 lower text
//! is validated before its ASCII conversion (raw-byte negatives and decoded positive controls on every lower entry
//! and both offline commands), blank provenance counts as absent (library and command line), and a ROLE-null
//! uncertainty propagates as unavailable while any LOWER null is refused. 0.5.1 review finding (a11-a13): provenance
//! is a claim only with positive evidence of an identifier (an ASCII letter or digit); bidi, format, filler, blank and
//! other text without one is reported as absent with an explicit input label (library, mixed8 helper, command line,
//! non-UTF-8 arguments refused); an object in place of an integer (serde_json private number token) is refused.
mod common;
use common::*;
use qqlive_core::groups::GroupCallbacks;
use qqlive_core::packet::{Status, render_packet};
use qqlive_finalize::lower::TOP_KEYS;
use qqlive_finalize::qqlower::*;
use qqlive_finalize::{CORE_TRUST, STATUS_COMPLETE};
use serde_json::{Value, json};
use std::process::Command;

fn fx_lines(l: &str, roles: &[&str], validated: bool) -> Result<String, String> {
    let sha = esha(l);
    let st = || if validated { Status::Validated } else { Status::Diagnostic };
    Ok(roles.iter().map(|r| render_packet(&sha, r, FIXTURE_METHOD, st(), &[], &hash_coeffs(&sha, r)).unwrap() + "\n").collect())
}
fn d(l: &str, r: &[&str]) -> Result<String, String> {
    fx_lines(l, r, false)
}
fn v(l: &str, r: &[&str]) -> Result<String, String> {
    fx_lines(l, r, true)
}
fn cbs_diag() -> GroupCallbacks {
    GroupCallbacks {
        q36_mixed8: |l| d(l, &["q36", "mixed8"]),
        topline8_topside6: |l| d(l, &["topline8", "topside6"]),
        q11: |l| d(l, &["q11"]),
        triangle6: |l| d(l, &["triangle6"]),
        penta4: |l| d(l, &["penta4"]),
        crossline8: |l| d(l, &["crossline8"]),
    }
}
fn cbs_validated_claims() -> GroupCallbacks {
    GroupCallbacks {
        q36_mixed8: |l| v(l, &["q36", "mixed8"]),
        topline8_topside6: |l| v(l, &["topline8", "topside6"]),
        q11: |l| v(l, &["q11"]),
        triangle6: |l| v(l, &["triangle6"]),
        penta4: |l| v(l, &["penta4"]),
        crossline8: |l| v(l, &["crossline8"]),
    }
}

/// refused (Err, no panic) by the intake report and by the three finalize entries
fn refused_all_entries(l: &str, t: &str, name: &str) -> Vec<String> {
    let pk = hash_packets(l);
    let tt = t.to_string();
    let errs = vec![
        check_untrusted_offline(l, t).expect_err(&format!("check accepted: {name}")),
        finalize_untrusted_offline(l, &refs(&pk), t).expect_err(&format!("offline accepted: {name}")),
        finalize_fresh(l, &refs(&pk), &|_| Ok(tt.clone())).expect_err(&format!("fresh accepted: {name}")),
        finalize_groups_fresh(l, &cbs_diag(), &|_| Ok(tt.clone())).expect_err(&format!("groups fresh accepted: {name}")),
    ];
    errs
}

fn without(l: &str, path: &[&str]) -> String {
    let mut x = synthetic_lower(l);
    let mut c = &mut x;
    for p in &path[..path.len() - 1] {
        c = &mut c[*p];
    }
    assert!(c.as_object_mut().unwrap().remove(path[path.len() - 1]).is_some(), "{path:?} present in the fixture");
    to_text(&x)
}

fn nested_paths() -> Vec<Vec<&'static str>> {
    let mut out: Vec<Vec<&str>> = vec![];
    for k in ["max_realization_chart_offset_rel", "model", "transport_verified_digits"] {
        out.push(vec!["uncertainties", k]);
    }
    for k in ["data_sha256", "elementary", "heavy_route", "package", "projection_master_order_sha256", "transport_verified_digits"] {
        out.push(vec!["provenance", k]);
    }
    out
}

#[test]
fn a01_missing_members_refused_without_panic_all_entries() {
    for e in EVENTS {
        let l = line(e);
        assert_eq!(TOP_KEYS.len(), 16);
        for k in TOP_KEYS {
            for err in refused_all_entries(&l, &without(&l, &[k]), k) {
                assert!(err.contains("key set mismatch") || err.contains("missing"), "{k}: {err}");
            }
        }
        for p in nested_paths() {
            refused_all_entries(&l, &without(&l, &p), &p.join("."));
        }
        // wrong member types where an object is expected
        for k in ["uncertainties", "provenance"] {
            let mut x = synthetic_lower(&l);
            x[k] = json!([]);
            refused_all_entries(&l, &to_text(&x), k);
        }
        // an empty object and a record of only the schema
        refused_all_entries(&l, "{}", "empty object");
        refused_all_entries(&l, "{\"schema\":\"qqlive-lower/1\"}", "schema only");
    }
}

fn bin() -> Command {
    Command::new(env!("CARGO_BIN_EXE_qqlive-finalize"))
}

#[test]
fn a02_cli_missing_members_exit_2_no_panic() {
    let dir = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("a02");
    std::fs::create_dir_all(&dir).unwrap();
    let w = |n: &str, s: &str| {
        let p = dir.join(n);
        std::fs::write(&p, s).unwrap();
        p.to_str().unwrap().to_string()
    };
    let l = line("C");
    let ev = w("ev.nl1", &l);
    let ps: Vec<String> = hash_packets(&l).iter().enumerate().map(|(i, p)| w(&format!("p{i}.json"), p)).collect();
    let mut cases: Vec<(String, String)> = TOP_KEYS.iter().map(|k| (k.to_string(), without(&l, &[k]))).collect();
    cases.extend(nested_paths().iter().map(|p| (p.join("."), without(&l, p))));
    let mut pretty = serde_json::to_string_pretty(&synthetic_lower(&l)).unwrap();
    pretty.push('\n');
    cases.push(("pretty".into(), pretty));
    for (name, text) in cases {
        let lo = w("lower.json", &text);
        let mut fin = vec!["finalize-untrusted-offline".to_string(), ev.clone(), lo.clone()];
        fin.extend(ps.iter().cloned());
        for args in [vec!["check-untrusted-offline".to_string(), ev.clone(), lo.clone()], fin] {
            let o = bin().args(&args).output().unwrap();
            let err = String::from_utf8_lossy(&o.stderr);
            assert_eq!(o.status.code(), Some(2), "{name} {}: {err}", args[0]);
            assert!(o.stdout.is_empty(), "{name}");
            assert!(!err.contains("panicked"), "{name}: {err}");
        }
    }
    // the unmodified fixture is accepted by both commands
    let lo = w("lower.json", &synthetic_text(&l));
    assert_eq!(bin().args(["check-untrusted-offline", &ev, &lo]).output().unwrap().status.code(), Some(0));
}

#[test]
fn a03_lower_frame_one_compact_line() {
    let l = line("B");
    let x = synthetic_lower(&l);
    let t = to_text(&x);
    assert!(check_untrusted_offline(&l, &t).is_ok());
    assert!(check_untrusted_offline(&l, &format!("{t}\n")).is_ok());
    let pretty = serde_json::to_string_pretty(&x).unwrap();
    let cases: Vec<(&str, String, &str)> = vec![
        ("pretty", pretty.clone(), "LF inside"),
        ("pretty + LF", format!("{pretty}\n"), "LF inside"),
        ("one interior LF", t.replacen("\",\"", "\",\n\"", 1), "LF inside"),
        ("interior LF + LF", format!("{}\n", t.replacen("\",\"", "\",\n\"", 1)), "LF inside"),
        ("space after colon", t.replacen("\":", "\": ", 1), "whitespace outside JSON strings"),
        ("tab after comma", t.replacen("\",\"", "\",\t\"", 1), "whitespace outside JSON strings"),
        ("CR LF", format!("{t}\r\n"), "CR not allowed"),
        ("interior CR", t.replacen("\",\"", "\",\r\"", 1), "CR not allowed"),
        ("two LF", format!("{t}\n\n"), "LF inside"),
        ("leading LF", format!("\n{t}"), "LF inside"),
        ("leading space", format!(" {t}"), "leading or trailing whitespace"),
        ("trailing data", format!("{t}{{}}"), "trailing"),
        ("second record", format!("{t}\n{t}\n"), "LF inside"),
    ];
    for (name, s, want) in cases {
        for err in refused_all_entries(&l, &s, name) {
            assert!(err.contains(want) || (want == "trailing" && err.contains("strict_json")), "{name}: {err}");
        }
    }
    // escaped newline (and quotes, backslash, non-ASCII) inside strings: accepted and carried verbatim
    let issue = "producer note line 1\nline 2 with \"quotes\", a back\\slash and \u{3bc}";
    let mut y = x.clone();
    y["issues"] = json!([SYNTHETIC_ISSUE, issue]);
    let ty = to_text(&y);
    assert!(ty.contains("\\n") && !ty.contains('\n'));
    let r: Value = serde_json::from_str(&check_untrusted_offline(&l, &ty).expect("escaped newline accepted")).unwrap();
    assert_eq!(r["lower_issues"], json!([SYNTHETIC_ISSUE, issue]));
    let f = finalize_untrusted_offline(&l, &refs(&hash_packets(&l)), &ty).unwrap();
    assert_eq!(f.json["inputs"]["lower_issues"], json!([SYNTHETIC_ISSUE, issue]));
    // the same issue as a raw (unescaped) newline is not JSON and not one line
    refused_all_entries(&l, &ty.replace("\\n", "\n"), "raw newline in a string");
}

#[test]
fn a04_packet_frame_one_line() {
    let l = line("A");
    let lo = synthetic_text(&l);
    let pk = hash_packets(&l);
    let with_lf: Vec<String> = pk.iter().map(|p| format!("{p}\n")).collect();
    assert!(finalize_untrusted_offline(&l, &refs(&with_lf), &lo).is_ok(), "one terminating LF per packet");
    let p0: Value = serde_json::from_str(&pk[0]).unwrap();
    for (name, bad, want) in [
        ("pretty packet", serde_json::to_string_pretty(&p0).unwrap(), "LF inside"),
        ("interior LF", pk[0].replacen("\",\"", "\",\n\"", 1), "LF inside"),
        ("CR LF", format!("{}\r\n", pk[0]), "CR not allowed"),
        ("two LF", format!("{}\n\n", pk[0]), "LF inside"),
        ("leading space", format!(" {}", pk[0]), "leading or trailing whitespace"),
        ("trailing tab", format!("{}\t", pk[0]), "leading or trailing whitespace"),
    ] {
        let mut set = pk.clone();
        set[0] = bad;
        let e1 = finalize_untrusted_offline(&l, &refs(&set), &lo).expect_err(name);
        let e2 = finalize_fresh(&l, &refs(&set), &|x| Ok(synthetic_text(x))).expect_err(name);
        for e in [e1, e2] {
            assert!(e.contains("packet input #0") && e.contains(want), "{name}: {e}");
        }
    }
    // escapes inside packet strings are fine (core requires printable ASCII texts)
    let sha = esha(&l);
    let mut set = pk.clone();
    let issue = "issue with \"quotes\" and a back\\slash";
    set[0] = render_packet(&sha, ROLES[0], FIXTURE_METHOD, Status::Diagnostic, &[issue.to_string()], &hash_coeffs(&sha, ROLES[0])).unwrap();
    let f = finalize_untrusted_offline(&l, &refs(&set), &lo).unwrap();
    assert_eq!(f.json["inputs"]["packets"][0]["issues"], json!([issue]));
}

#[test]
fn a05_packet_method_issues_and_core_records_preserved() {
    let l = line("C");
    let sha = esha(&l);
    let lo = synthetic_text(&l);
    // q36 claims validated WITH an issue, mixed8 diagnostic with two issues, the rest diagnostic without issues
    let issues = |r: &str| -> Vec<String> {
        match r {
            "q36" => vec!["TEST FIXTURE issue: validated claim with an open issue".into()],
            "mixed8" => vec!["TEST FIXTURE issue one".into(), "TEST FIXTURE issue two".into()],
            _ => vec![],
        }
    };
    let pk: Vec<String> = ROLES
        .iter()
        .map(|r| render_packet(&sha, r, FIXTURE_METHOD, if *r == "q36" { Status::Validated } else { Status::Diagnostic }, &issues(r), &hash_coeffs(&sha, r)).unwrap())
        .collect();
    let off = finalize_untrusted_offline(&l, &refs(&pk), &lo).unwrap();
    let fr = finalize_fresh(&l, &refs(&pk), &|x| Ok(synthetic_text(x))).unwrap();
    assert_eq!(fr.status, STATUS_COMPLETE);
    assert_eq!(off.status, STATUS_OFFLINE);
    for f in [&off, &fr] {
        let j = &f.json;
        assert!(j["validation"].as_str().unwrap().starts_with("none"));
        let ps = j["inputs"]["packets"].as_array().unwrap();
        assert_eq!(ps.len(), 8);
        for p in ps {
            let r = p["role"].as_str().unwrap();
            assert_eq!(p["method"], FIXTURE_METHOD, "{r}");
            assert_eq!(p["issues"], json!(issues(r)), "{r}");
            assert_eq!(p["status_claim"], if r == "q36" { "validated" } else { "diagnostic" });
            assert!(p["held"].is_array() && p["notes"].is_array());
            // qqlive-core role record carried verbatim
            let core = &j["inputs"]["core"]["roles"][r];
            assert_eq!(core["method"], FIXTURE_METHOD);
            assert_eq!(core["issues"], json!(issues(r)));
            assert_eq!(core["packet_sha256"], p["packet_sha256"]);
        }
        let w: Vec<&str> = j["withhold_validation"].as_array().unwrap().iter().map(|x| x.as_str().unwrap()).collect();
        assert!(w.iter().any(|x| x.starts_with("packet q36 issues (verbatim, not interpreted)") && x.contains("validated claim with an open issue")));
        assert!(w.iter().any(|x| x.starts_with("packet q36 held") && x.contains("issues_reported:1")));
        assert!(w.iter().any(|x| x.starts_with("packet mixed8 issues") && x.contains("issue two")));
        assert!(w.iter().any(|x| x.starts_with("lower issues reported: 1")));
        assert!(w.iter().any(|x| x.starts_with("qqlive-core sum status complete_diagnostic")));
        assert_eq!(j["inputs"]["lower_issues"], json!([SYNTHETIC_ISSUE]));
        let c = &j["inputs"]["core"];
        assert!(c["provenance"].as_str().unwrap().starts_with("UNTRUSTED"));
        assert_eq!(c["core_trust"], CORE_TRUST);
        assert!(c["validation"].as_str().unwrap().starts_with("none"));
        assert!(c["held"].as_array().unwrap().iter().any(|h| h == "q36:issues_reported:1"));
        assert_eq!(c["n_ids"], 87, "fixture-only 87-ID combination");
    }
    // an all-validated, issue-free fixture set: core reports complete_validated_by_payload_claims; never adopted
    let pv: Vec<String> = ROLES.iter().map(|r| render_packet(&sha, r, FIXTURE_METHOD, Status::Validated, &[], &hash_coeffs(&sha, r)).unwrap()).collect();
    let f = finalize_fresh(&l, &refs(&pv), &|x| Ok(synthetic_text(x))).unwrap();
    assert_eq!(f.json["inputs"]["core"]["status"], "complete_validated_by_payload_claims");
    assert_eq!(f.status, STATUS_COMPLETE);
    assert_eq!(f.json["status"], STATUS_COMPLETE);
    assert!(f.withhold.iter().any(|x| x.contains("complete_validated_by_payload_claims: payload claims, not authenticated")));
}

#[test]
fn a06_group_path_core_report_and_unauthenticated_warning() {
    for e in EVENTS {
        let l = line(e);
        let f = finalize_groups_fresh(&l, &cbs_validated_claims(), &|x| Ok(synthetic_text(x))).unwrap();
        let c = &f.json["inputs"]["core"];
        assert_eq!(c["status"], "complete_unauthenticated");
        assert!(c.get("provenance").is_none(), "no invented or null provenance key");
        assert_eq!(c["core_trust"], CORE_TRUST);
        assert!(c["validation"].as_str().unwrap().starts_with("none"));
        assert_eq!(c["status_claims"].as_object().unwrap().len(), 8);
        assert!(c["status_claims"].as_object().unwrap().values().all(|x| x == "validated"));
        assert_eq!(c["groups"].as_object().unwrap().len(), 6);
        assert_eq!(c["roles"].as_object().unwrap().len(), 8);
        assert_eq!(c["n_ids"], 87, "fixture-only 87-ID combination");
        assert_eq!(f.status, STATUS_COMPLETE, "claims never upgrade the finalizer status");
        assert!(f.withhold.iter().any(|x| x == "qqlive-core groups status complete_unauthenticated: payload claims, not authenticated (not a validation)"));
        assert!(f.json["inputs"]["packets"].as_array().unwrap().iter().all(|p| p["method"] == FIXTURE_METHOD && p["status_claim_note"] == "payload claim, not adopted"));
        // diagnostic group set: core status complete_diagnostic, same numbers
        let g = finalize_groups_fresh(&l, &cbs_diag(), &|x| Ok(synthetic_text(x))).unwrap();
        assert_eq!(g.json["inputs"]["core"]["status"], "complete_diagnostic");
        assert!(g.json["inputs"]["core"].get("provenance").is_none());
        assert_eq!(g.json["poles"], f.json["poles"]);
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Regressions for the 0.5.0 review findings (strict UTF-8 JSON before ASCII conversion; blank provenance), plus the
// ROLE-null uncertainty propagation versus refused LOWER nulls. LABELLED SYNTHETIC fixtures only.

/// run a library call; a panic is a test failure with a clear label (never an accepted refusal)
fn guarded<T>(name: &str, f: impl FnOnce() -> T) -> T {
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)) {
        Ok(x) => x,
        Err(_) => panic!("{name}: library call panicked"),
    }
}

/// every lower entry refuses (Err, no panic); each library call is guarded on its own
fn refused_guarded(l: &str, t: &str, name: &str) -> Vec<String> {
    let pk = hash_packets(l);
    let tt = t.to_string();
    let r = [
        ("check", guarded(name, || check_untrusted_offline(l, t).map(|_| ()))),
        ("offline", guarded(name, || finalize_untrusted_offline(l, &refs(&pk), t).map(|_| ()))),
        ("fresh", guarded(name, || finalize_fresh(l, &refs(&pk), &|_| Ok(tt.clone())).map(|_| ()))),
        ("groups fresh", guarded(name, || finalize_groups_fresh(l, &cbs_diag(), &|_| Ok(tt.clone())).map(|_| ()))),
    ];
    r.into_iter().map(|(w, x)| x.err().unwrap_or_else(|| panic!("{w} accepted: {name}"))).collect()
}

/// every lower entry accepts; returns the issue lists seen by the intake report and the three finalize entries
fn accepted_issues(l: &str, t: &str, name: &str) -> Vec<Value> {
    let pk = hash_packets(l);
    let tt = t.to_string();
    let r = guarded(name, || check_untrusted_offline(l, t)).unwrap_or_else(|e| panic!("check refused {name}: {e}"));
    let r: Value = serde_json::from_str(&r).unwrap();
    let off = guarded(name, || finalize_untrusted_offline(l, &refs(&pk), t)).unwrap_or_else(|e| panic!("offline refused {name}: {e}"));
    let fr = guarded(name, || finalize_fresh(l, &refs(&pk), &|_| Ok(tt.clone()))).unwrap_or_else(|e| panic!("fresh refused {name}: {e}"));
    let gr = guarded(name, || finalize_groups_fresh(l, &cbs_diag(), &|_| Ok(tt.clone()))).unwrap_or_else(|e| panic!("groups fresh refused {name}: {e}"));
    vec![r["lower_issues"].clone(), off.json["inputs"]["lower_issues"].clone(), fr.json["inputs"]["lower_issues"].clone(), gr.json["inputs"]["lower_issues"].clone()]
}

/// synthetic record text with a second issue whose JSON SOURCE (between the quotes) is `src`, byte for byte
fn with_issue_src(l: &str, src: &str) -> String {
    let t = synthetic_text(l);
    let from = format!("\"issues\":[\"{SYNTHETIC_ISSUE}\"]");
    assert!(t.contains(&from));
    t.replacen(&from, &format!("\"issues\":[\"{SYNTHETIC_ISSUE}\",\"{src}\"]"), 1)
}

/// issue JSON sources that are NOT valid JSON strings (or not one valid record): (name, source)
fn bad_issue_sources() -> Vec<(&'static str, &'static str)> {
    vec![
        ("reviewed bytes 22 5c c3 a9 22: escape introducer + 2-byte scalar", r#"\é"#),
        ("escape introducer + 3-byte scalar", r#"\€"#),
        ("escape introducer + 4-byte scalar", r#"\😀"#),
        ("text then escape introducer + scalar", r#"x\é"#),
        ("paired backslash then unpaired introducer + scalar", r#"\\\é"#),
        ("unknown escape letter", r#"\x"#),
        ("short \\u", r#"\u12"#),
        ("non-hex \\u", r#"\u00g0"#),
        ("non-ASCII inside \\u", r#"\u00é9"#),
        ("lone high surrogate at end", r#"\ud83d"#),
        ("lone high surrogate + text", r#"\ud83dx"#),
        ("lone low surrogate", r#"\ude00"#),
        ("reversed surrogate pair", r#"\ude00\ud83d"#),
        ("high + high surrogate", r#"\ud83d\ud83d"#),
        ("high surrogate + non-surrogate escape", r#"\ud83dA"#),
        ("raw NUL in string", "a\u{0}b"),
        ("raw TAB in string", "a\tb"),
        ("raw 0x1f in string", "a\u{1f}b"),
        ("unterminated by trailing introducer", r#"ab\"#),
    ]
}

/// valid issue JSON sources and their exact decoded text
fn good_issue_sources() -> Vec<(&'static str, &'static str)> {
    vec![
        (r#"\\é"#, "\\é"),
        (r#"\\é"#, "\\é"),
        (r#"é\\"#, "é\\"),
        (r#"\\\\é"#, "\\\\é"),
        (r#"é"#, "é"),
        ("é", "é"),
        ("😀", "😀"),
        (r#"😀"#, "😀"),
        (r#"\\😀"#, "\\😀"),
        (r#"line 1\nline 2"#, "line 1\nline 2"),
        (r#"\\n is not a newline"#, "\\n is not a newline"),
        (r#"\"q\" \/ \\"#, "\"q\" / \\"),
        ("\u{2028}line separator", "\u{2028}line separator"),
        ("del\u{7f} nel\u{85}", "del\u{7f} nel\u{85}"),
        (r#"escaped controls \u0001 \t \b"#, "escaped controls \u{1} \t \u{8}"),
    ]
}

/// whole-record texts that are invalid outside strings or by duplicate keys: (name, text, expected error fragment)
fn bad_records(l: &str) -> Vec<(&'static str, String, &'static str)> {
    let t = synthetic_text(l);
    vec![
        ("non-ASCII scalar outside a string", t.replacen("\"role\":", "é\"role\":", 1), ""),
        ("NBSP outside a string", t.replacen("\"role\":", "\"role\":\u{a0}", 1), ""),
        ("BOM before the record", format!("\u{feff}{t}"), ""),
        ("escape-equivalent duplicate key", t.replacen("\"issues\":", "\"issu\\u0065s\":[\"x\"],\"issues\":", 1), "duplicate"),
        ("raw and escaped Unicode duplicate key", t.replacen("{", "{\"sch\\u00e9ma\":1,\"schéma\":1,", 1), "duplicate"),
    ]
}

#[test]
fn a07_strict_utf8_json_before_ascii_conversion_all_entries() {
    for e in EVENTS {
        let l = line(e);
        for (name, src) in bad_issue_sources() {
            let t = with_issue_src(&l, src);
            for err in refused_guarded(&l, &t, name) {
                assert!(!err.is_empty(), "{name}");
                if name.starts_with("reviewed bytes") {
                    assert!(err.contains("escape"), "{name}: {err}");
                }
            }
        }
        for (name, t, want) in bad_records(&l) {
            for err in refused_guarded(&l, &t, name) {
                assert!(err.contains(want), "{name}: {err}");
            }
        }
        for (src, decoded) in good_issue_sources() {
            let t = with_issue_src(&l, src);
            for got in accepted_issues(&l, &t, src) {
                assert_eq!(got, json!([SYNTHETIC_ISSUE, decoded]), "{src}: issue changed");
            }
        }
    }
    // the pre-conversion validator on its own (no frame check in front of it)
    {
        use qqlive_finalize::lower::strict_utf8_json;
        let l = line("A");
        for (name, src) in bad_issue_sources() {
            let e = guarded(name, || strict_utf8_json(&with_issue_src(&l, src), "t")).expect_err(name);
            assert!(e.starts_with("t: "), "{name}: {e}");
        }
        for (name, t, _) in bad_records(&l) {
            guarded(name, || strict_utf8_json(&t, "t")).expect_err(name);
        }
        for (src, decoded) in good_issue_sources() {
            let v = guarded(src, || strict_utf8_json(&with_issue_src(&l, src), "t")).unwrap_or_else(|e| panic!("{src}: {e}"));
            assert_eq!(v["issues"], json!([SYNTHETIC_ISSUE, decoded]), "{src}");
        }
        // pretty JSON is valid JSON (the one-line rule is the frame's job); depth, trailing data still refused
        assert!(strict_utf8_json(&serde_json::to_string_pretty(&synthetic_lower(&l)).unwrap(), "t").is_ok());
        assert!(strict_utf8_json(&format!("{}{}", "[".repeat(70), "]".repeat(70)), "t").is_err());
        assert!(strict_utf8_json("{}{}", "t").is_err());
    }
    // packet frames: an unpaired escape introducer before a scalar is refused at the finalizer entry
    let l = line("A");
    let lo = synthetic_text(&l);
    let mut pk = hash_packets(&l);
    pk[0] = pk[0].replacen(FIXTURE_METHOD, &format!("{FIXTURE_METHOD}\\é"), 1);
    let e1 = guarded("packet", || finalize_untrusted_offline(&l, &refs(&pk), &lo).map(|_| ())).expect_err("packet with \\é");
    let e2 = guarded("packet fresh", || finalize_fresh(&l, &refs(&pk), &|x| Ok(synthetic_text(x))).map(|_| ())).expect_err("packet with \\é fresh");
    for e in [e1, e2] {
        assert!(e.contains("packet input #0"), "{e}");
    }
}

#[test]
fn a08_cli_strict_utf8_both_commands() {
    let dir = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("a08");
    std::fs::create_dir_all(&dir).unwrap();
    let w = |n: &str, s: &[u8]| {
        let p = dir.join(n);
        std::fs::write(&p, s).unwrap();
        p.to_str().unwrap().to_string()
    };
    let l = line("C");
    let ev = w("ev.nl1", l.as_bytes());
    let ps: Vec<String> = hash_packets(&l).iter().enumerate().map(|(i, p)| w(&format!("p{i}.json"), p.as_bytes())).collect();
    let both = |lo: &str| -> Vec<std::process::Output> {
        let mut fin = vec!["finalize-untrusted-offline".to_string(), ev.clone(), lo.to_string()];
        fin.extend(ps.iter().cloned());
        [vec!["check-untrusted-offline".to_string(), ev.clone(), lo.to_string()], fin].iter().map(|a| bin().args(a).output().unwrap()).collect()
    };
    let mut bad: Vec<(String, Vec<u8>)> = bad_issue_sources().iter().map(|(n, s)| (n.to_string(), with_issue_src(&l, s).into_bytes())).collect();
    bad.extend(bad_records(&l).into_iter().map(|(n, t, _)| (n.to_string(), t.into_bytes())));
    // malformed raw bytes (not UTF-8): the library takes &str, the command line must refuse the file
    let good = with_issue_src(&l, "é").into_bytes();
    let pos = good.windows(2).position(|x| x == "é".as_bytes()).unwrap();
    for (name, rep) in [("invalid byte ff", &[0xffu8][..]), ("lone continuation", &[0x80]), ("overlong slash", &[0xc0, 0xaf]), ("truncated 3-byte", &[0xe2, 0x82]), ("UTF-8 encoded surrogate", &[0xed, 0xa0, 0x80])] {
        let mut b = good.clone();
        b.splice(pos..pos + 2, rep.iter().cloned());
        bad.push((name.to_string(), b));
    }
    for (name, bytes) in bad {
        let lo = w("lower.json", &bytes);
        for o in both(&lo) {
            let err = String::from_utf8_lossy(&o.stderr);
            assert_eq!(o.status.code(), Some(2), "{name}: {err}");
            assert!(o.stdout.is_empty(), "{name}");
            assert!(!err.contains("panicked"), "{name}: {err}");
        }
    }
    for (src, decoded) in good_issue_sources() {
        let lo = w("lower.json", with_issue_src(&l, src).as_bytes());
        let o = both(&lo);
        for x in &o {
            assert_eq!(x.status.code(), Some(0), "{src}: {}", String::from_utf8_lossy(&x.stderr));
        }
        let r: Value = serde_json::from_slice(&o[0].stdout).unwrap();
        let f: Value = serde_json::from_slice(&o[1].stdout).unwrap();
        assert_eq!(r["lower_issues"], json!([SYNTHETIC_ISSUE, decoded]), "{src}");
        assert_eq!(f["inputs"]["lower_issues"], json!([SYNTHETIC_ISSUE, decoded]), "{src}");
        assert_eq!(f["status"], "untrusted_offline_diagnostic");
    }
}

#[test]
fn a09_blank_provenance_is_absent_library_and_cli() {
    use qqlive_finalize::refcheck::{Verdict, mixed8_structural, structural_zero};
    let (v, u, z) = (q("1e-3"), q("2e-3"), q("0"));
    let blanks: [Option<&str>; 9] = [None, Some(""), Some(" "), Some("   "), Some("\t\n"), Some("\u{a0}"), Some("\u{200b}"), Some("\u{feff} \u{3000}"), Some("\u{0}")];
    // blank evidence never upgrades a nonzero value inside a positive uncertainty (0.5.0 review finding)
    for p in blanks {
        let s = guarded("structural_zero", || structural_zero("c", Some(&v), Some(&u), p));
        assert_eq!(s.verdict, Verdict::WithinUndocumentedUncertainty, "{p:?}");
        assert!(s.provenance.is_none() && s.withhold(), "{p:?}");
    }
    for p in blanks {
        let s = structural_zero("c", Some(&v), Some(&u), p);
        let j = s.to_json();
        assert!(j["uncertainty_provenance"].is_null() && j["withhold_validation"] == true, "{p:?}");
        assert_eq!(j["uncertainty_provenance_status"], "absent", "{p:?}");
        // zero uncertainty with a nonzero value stays inconsistent; an exact zero stays exact
        assert_eq!(structural_zero("c", Some(&v), Some(&z), p).verdict, Verdict::InconsistentNonzeroWithZeroUncertainty);
        assert_eq!(structural_zero("c", Some(&z), Some(&u), p).verdict, Verdict::ExactZero);
    }
    for p in ["error model of the producer, section 3", "  documented with surrounding spaces  "] {
        let s = structural_zero("c", Some(&v), Some(&u), Some(p));
        assert_eq!(s.verdict, Verdict::WithinDocumentedUncertainty);
        assert_eq!(s.provenance.as_deref(), Some(p), "meaningful text kept verbatim");
        assert!(!s.withhold());
        assert_eq!(s.to_json()["uncertainty_provenance_status"], "caller_claim_unverified");
        assert_eq!(structural_zero("c", Some(&v), Some(&z), Some(p)).verdict, Verdict::InconsistentNonzeroWithZeroUncertainty);
    }
    // the mixed8 helper goes through the same shared check
    let lo = synthetic_lower(&line("A"));
    let t: qqlive_finalize::q::Ser = std::array::from_fn(|k| {
        let x = tup(&lo["bare_pole_prediction"]["T_l_n_h"][k]);
        qqlive_finalize::q::Cx { re: qqlive_finalize::q::R::known(q("1e-30"), Some(q("1e-29")), "re"), im: qqlive_finalize::q::R::known(x[1].clone().unwrap(), Some(q("1e-29")), "im") }
    });
    for p in [Some(""), Some("  ")] {
        assert!(mixed8_structural("m", &t, p).iter().all(|s| s.provenance.is_none() && s.verdict != Verdict::WithinDocumentedUncertainty));
    }
    // command line: omitted, empty, whitespace-only and invisible provenance are absent; meaningful text documented
    let run = |extra: Option<&str>| -> Value {
        let mut a = vec!["structural-zero", "cell", "1e-3", "2e-3"];
        if let Some(x) = extra {
            a.push(x);
        }
        let o = bin().args(&a).output().unwrap();
        assert_eq!(o.status.code(), Some(0), "{extra:?}: {}", String::from_utf8_lossy(&o.stderr));
        serde_json::from_slice(&o.stdout).unwrap()
    };
    for p in [None, Some(""), Some(" "), Some("\t"), Some("\u{a0}"), Some("\u{200b}")] {
        let j = run(p);
        assert_eq!(j["verdict"], "within_uncertainty_without_provenance", "{p:?}");
        assert_eq!(j["withhold_validation"], true, "{p:?}");
        assert!(j["uncertainty_provenance"].is_null(), "{p:?}");
    }
    let j = run(Some("error model of the producer, section 3"));
    assert_eq!(j["verdict"], "within_documented_uncertainty");
    assert_eq!(j["withhold_validation"], false);
    assert_eq!(j["uncertainty_provenance_status"], "caller_claim_unverified");
    for p in ["", " ", "documented"] {
        let o = bin().args(["structural-zero", "cell", "4e-25", "0", p]).output().unwrap();
        assert_eq!(o.status.code(), Some(0));
        let j: Value = serde_json::from_slice(&o.stdout).unwrap();
        assert_eq!(j["verdict"], "inconsistent_nonzero_with_zero_uncertainty", "{p:?}");
    }
}

thread_local! {
    static NULL_AT: std::cell::Cell<(usize, usize)> = const { std::cell::Cell::new((0, 0)) };
}
const ORDERS: [&str; 5] = ["eps^-4", "eps^-3", "eps^-2", "eps^-1", "eps^0"];

fn penta4_null_err(l: &str) -> Result<String, String> {
    let sha = esha(l);
    let (k, p) = NULL_AT.with(|x| x.get());
    let mut c = hash_coeffs(&sha, "penta4");
    c[k][2 + p] = None;
    Ok(packet(l, "penta4", &c, Status::Diagnostic) + "\n")
}
fn cbs_penta4_null() -> GroupCallbacks {
    GroupCallbacks { penta4: penta4_null_err, ..cbs_diag() }
}

#[test]
fn a10_role_null_uncertainty_propagates_lower_null_refused() {
    let l = line("B");
    let sha = esha(&l);
    let lo = synthetic_text(&l);
    let pk = hash_packets(&l);
    let base = finalize_untrusted_offline(&l, &refs(&pk), &lo).unwrap();
    for k in 0..5 {
        for p in 0..2 {
            NULL_AT.with(|x| x.set((k, p)));
            let mut c = hash_coeffs(&sha, "penta4");
            c[k][2 + p] = None;
            let mut set = pk.clone();
            set[2] = packet(&l, "penta4", &c, Status::Diagnostic);
            let label = format!("packet:penta4:{}:err_{}", ORDERS[k], ["re", "im"][p]);
            let runs = [
                guarded("offline", || finalize_untrusted_offline(&l, &refs(&set), &lo)).unwrap(),
                guarded("fresh", || finalize_fresh(&l, &refs(&set), &|x| Ok(synthetic_text(x)))).unwrap(),
                guarded("groups fresh", || finalize_groups_fresh(&l, &cbs_penta4_null(), &|x| Ok(synthetic_text(x)))).unwrap(),
            ];
            for f in &runs {
                let (g, b) = if p == 0 { (&f.bare[k].re, &base.bare[k].re) } else { (&f.bare[k].im, &base.bare[k].im) };
                assert_eq!(g.v, b.v, "{label}: central value exact and kept");
                assert!(g.e.is_none(), "{label}: error unavailable, never zero");
                assert!(g.emiss.contains(&label), "{label}: {:?}", g.emiss);
                let (go, bo) = if p == 0 { (&f.bare[k].im, &base.bare[k].im) } else { (&f.bare[k].re, &base.bare[k].re) };
                assert_eq!(go.e, bo.e, "{label}: other component unaffected");
                assert_eq!((&f.renormalized[k].re.v, &f.renormalized[k].im.v), (&base.renormalized[k].re.v, &base.renormalized[k].im.v));
                assert!(to_text(&f.json).contains(&label));
                assert_eq!(f.json["poles"], runs[0].json["poles"], "{label}: same numbers on every path");
            }
            // a payload claiming validation with an unavailable error is refused (core rule): not even renderable,
            // and a text edited to claim it is refused at intake
            assert!(render_packet(&sha, "penta4", FIXTURE_METHOD, Status::Validated, &[], &c).is_err(), "{label} validated render");
            let mut vset = pk.clone();
            assert!(set[2].contains("\"status\":\"diagnostic\""));
            vset[2] = set[2].replacen("\"status\":\"diagnostic\"", "\"status\":\"validated\"", 1);
            assert!(guarded("validated null", || finalize_untrusted_offline(&l, &refs(&vset), &lo).map(|_| ())).is_err(), "{label} validated");
        }
    }
    // any LOWER null (error or value) is refused on every entry: the lower record never carries null
    let x = synthetic_lower(&l);
    let mut paths: Vec<Vec<String>> = vec![];
    for k in 0..5 {
        let ks = k.to_string();
        for (a, b) in [("bn_ir", "values"), ("uv_addition", "n_l"), ("uv_addition", "n_l_n_h"), ("bare_pole_prediction", "T_total"), ("bare_pole_prediction", "T_l")] {
            for i in ["2", "3"] {
                paths.push(vec![a.into(), b.into(), ks.clone(), i.into()]);
            }
        }
        for b in ["bare", "uv_renormalized"] {
            paths.push(vec!["one_loop_square_n_l1".into(), b.into(), ks.clone(), "1".into()]);
        }
    }
    paths.push(vec!["hard_cross_finite".into(), "value".into(), "1".into()]);
    paths.push(vec!["born".into(), "2<B|B>".into(), "3".into()]);
    paths.push(vec!["one_loop_projections_bare_2<B|X>".into(), "gauge_G".into(), "0".into(), "2".into()]);
    for path in &paths {
        let mut y = x.clone();
        let pr: Vec<&str> = path.iter().map(String::as_str).collect();
        set(&mut y, &pr, Value::Null);
        for err in refused_guarded(&l, &to_text(&y), &path.join(".")) {
            assert!(err.contains("null"), "{path:?}: {err}");
        }
    }
    // a fully unavailable value (value and error null, relation-consistent) is refused as well
    let mut y = x.clone();
    for i in 0..4 {
        set(&mut y, &["bn_ir", "values", "4", &i.to_string()], Value::Null);
    }
    rederive_t(&mut y);
    for err in refused_guarded(&l, &to_text(&y), "unavailable BN eps^0") {
        assert!(err.contains("null"), "{err}");
    }
}

// Regressions for the 0.5.1 review finding (format-only provenance) and the integer wire-type probe. Provenance is a
// caller claim accepted only on POSITIVE evidence of an identifier: at least one ASCII alphanumeric character.
// LABELLED SYNTHETIC fixtures only.

/// provenance inputs WITHOUT an ASCII alphanumeric character (never a claim): (name, text); no NUL (argv-safe)
fn unsupported_provenance() -> Vec<(String, String)> {
    let mut cps: Vec<u32> = vec![
        // bidi marks, embeddings, overrides, isolates, Arabic letter mark
        0x200e, 0x200f, 0x202a, 0x202b, 0x202c, 0x202d, 0x202e, 0x2066, 0x2067, 0x2068, 0x2069, 0x061c,
        // supplementary-plane format, tags, variation selector, musical/Egyptian/shorthand format controls
        0xe0001, 0xe0020, 0xe007f, 0xe0100, 0x1d173, 0x1d17a, 0x13430, 0x1bca0,
        // invisible blanks and fillers (U+3164 and U+115F/U+1160/U+FFA0 are letters by Unicode properties)
        0x3164, 0x115f, 0x1160, 0xffa0, 0x2800, 0x034f, 0x00ad, 0x17b4, 0x180b, 0xfe0f, 0x2061, 0x2062, 0x2063, 0x2064,
        0x206a, 0x200b, 0x200c, 0x200d, 0x2060, 0xfeff,
        // whitespace variants and controls
        0x0085, 0x00a0, 0x1680, 0x2028, 0x2029, 0x202f, 0x205f, 0x3000, 0x0001, 0x0009, 0x000a, 0x007f, 0x0080, 0x009f,
    ];
    cps.extend(0x2000..=0x200a);
    let mut v: Vec<(String, String)> = vec![];
    for c in cps {
        let ch = char::from_u32(c).unwrap();
        v.push((format!("U+{c:04X}"), ch.to_string()));
        v.push((format!("U+{c:04X} mixed with blanks"), format!(" {ch}\t{ch}\u{a0}{ch} ")));
    }
    for (n, t) in [
        ("LRM+RLM", "\u{200e}\u{200f}"),
        ("isolate pair around a blank", "\u{2066} \u{2069}"),
        ("filler between bidi marks", "\u{200e}\u{3164}\u{200f}"),
        ("CJK text", "误差模型"),
        ("Greek beta", "β"),
        ("section sign", "§"),
        ("em dash", "—"),
        ("fullwidth digits", "１２３"),
        ("Arabic-Indic digit three", "٣"),
        ("circled digit one", "①"),
        ("roman numeral one", "Ⅰ"),
        ("superscript two", "²"),
        ("mathematical bold capital A", "𝐀"),
        ("ASCII punctuation only", "...?!-_/"),
    ] {
        v.push((n.into(), t.into()));
    }
    v
}

/// provenance texts WITH an ASCII alphanumeric character: accepted verbatim as unverified claims
fn identified_provenance() -> Vec<&'static str> {
    vec![
        "\u{200e}error model 3\u{200f}",
        "\u{2066}مصدر 3\u{2069}",
        "\u{3164}ref1",
        "Fehlermodell § 3 – Gauß",
        "producer error model\u{e0001}\u{e0020}",
        "\u{feff}x",
        "a",
        "0",
        "  documented with surrounding spaces  ",
        "line 1\tcol\nline 2",
        "\\u200e",
        "误差模型 v2",
        "１２３ section 4",
    ]
}

/// the provenance labels of one structural-zero JSON row never contradict each other or the verdict
fn provenance_labels_consistent(j: &Value, what: &str) {
    let claim = !j["uncertainty_provenance"].is_null();
    assert_eq!(j["uncertainty_provenance_status"] == "caller_claim_unverified", claim, "{what}: {j}");
    assert_eq!(j["uncertainty_provenance_status"] == "absent", !claim, "{what}: {j}");
    assert_eq!(j["uncertainty_provenance_input"] == "ascii_alphanumeric_present", claim, "{what}: {j}");
    if !claim {
        assert!(["omitted", "empty", "unsupported_no_ascii_alphanumeric"].contains(&j["uncertainty_provenance_input"].as_str().unwrap_or("?")), "{what}: {j}");
    }
    if j["verdict"] == "within_documented_uncertainty" {
        assert!(claim, "{what}: {j}");
    }
    if j["verdict"] == "within_uncertainty_without_provenance" {
        assert!(!claim, "{what}: {j}");
    }
    let consistent = j["verdict"] == "exact_zero" || j["verdict"] == "within_documented_uncertainty";
    assert_eq!(j["withhold_validation"], json!(!consistent), "{what}: {j}");
}

fn input_label(p: Option<&str>) -> &'static str {
    match p {
        None => "omitted",
        Some("") => "empty",
        Some(t) if t.bytes().any(|b| b.is_ascii_alphanumeric()) => "ascii_alphanumeric_present",
        Some(_) => "unsupported_no_ascii_alphanumeric",
    }
}

#[test]
fn a11_provenance_needs_ascii_identifier_library_and_mixed8() {
    use qqlive_finalize::refcheck::{ProvenanceInput, Verdict, mixed8_structural, provenance_claim, provenance_input, structural_zero};
    let (v, u, z, big) = (q("1e-3"), q("2e-3"), q("0"), q("5e-3"));
    let mut none: Vec<(String, Option<String>)> = vec![("omitted".into(), None), ("empty".into(), Some(String::new())), ("NUL".into(), Some("\u{0}".into()))];
    none.extend(unsupported_provenance().into_iter().map(|(n, t)| (n, Some(t))));
    // the reviewed case first: U+200E alone
    assert_eq!(none[3].0, "U+200E");
    for (n, p) in &none {
        let p = p.as_deref();
        assert_eq!(guarded(n, || provenance_claim(p)), None, "{n}");
        let s = guarded(n, || structural_zero("c", Some(&v), Some(&u), p));
        assert_eq!(s.verdict, Verdict::WithinUndocumentedUncertainty, "{n}");
        assert!(s.provenance.is_none() && s.withhold(), "{n}");
        let j = s.to_json();
        assert!(j["uncertainty_provenance"].is_null(), "{n}");
        assert_eq!(j["uncertainty_provenance_status"], "absent", "{n}");
        assert_eq!(j["uncertainty_provenance_input"], input_label(p), "{n}");
        assert_eq!(s.provenance_input.as_str(), input_label(p), "{n}");
        assert_eq!(provenance_input(p), s.provenance_input, "{n}");
        provenance_labels_consistent(&j, n);
        for (val, unc, want) in [
            (Some(&v), Some(&z), Verdict::InconsistentNonzeroWithZeroUncertainty),
            (Some(&z), Some(&u), Verdict::ExactZero),
            (Some(&z), Some(&z), Verdict::ExactZero),
            (Some(&big), Some(&u), Verdict::OutsideUncertainty),
            (Some(&v), None, Verdict::UncertaintyUnavailable),
            (None, Some(&u), Verdict::ValueUnavailable),
        ] {
            let s = guarded(n, || structural_zero("c", val, unc, p));
            assert_eq!(s.verdict, want, "{n}");
            assert!(s.provenance.is_none(), "{n}");
            provenance_labels_consistent(&s.to_json(), n);
        }
    }
    for p in identified_provenance() {
        assert_eq!(provenance_claim(Some(p)), Some(p), "{p:?}");
        let s = guarded(p, || structural_zero("c", Some(&v), Some(&u), Some(p)));
        assert_eq!(s.verdict, Verdict::WithinDocumentedUncertainty, "{p:?}");
        assert_eq!(s.provenance.as_deref().map(str::as_bytes), Some(p.as_bytes()), "claim kept byte for byte");
        assert!(!s.withhold(), "{p:?}");
        let j = s.to_json();
        assert_eq!(j["uncertainty_provenance"], json!(p), "{p:?}");
        assert_eq!(j["uncertainty_provenance_status"], "caller_claim_unverified", "{p:?}");
        assert_eq!(j["uncertainty_provenance_input"], "ascii_alphanumeric_present", "{p:?}");
        assert_eq!(s.provenance_input, ProvenanceInput::AsciiAlphanumericPresent, "{p:?}");
        provenance_labels_consistent(&j, p);
        for (val, unc, want) in [
            (Some(&v), Some(&z), Verdict::InconsistentNonzeroWithZeroUncertainty),
            (Some(&z), Some(&u), Verdict::ExactZero),
            (Some(&big), Some(&u), Verdict::OutsideUncertainty),
            (Some(&v), None, Verdict::UncertaintyUnavailable),
        ] {
            let s = structural_zero("c", val, unc, Some(p));
            assert_eq!(s.verdict, want, "{p:?}");
            provenance_labels_consistent(&s.to_json(), p);
        }
    }
    // the mixed8 helper goes through the same shared check
    let lo = synthetic_lower(&line("A"));
    let t: qqlive_finalize::q::Ser = std::array::from_fn(|k| {
        let x = tup(&lo["bare_pole_prediction"]["T_l_n_h"][k]);
        qqlive_finalize::q::Cx { re: qqlive_finalize::q::R::known(q("1e-30"), Some(q("1e-29")), "re"), im: qqlive_finalize::q::R::known(x[1].clone().unwrap(), Some(q("1e-29")), "im") }
    });
    for p in ["\u{200e}", "\u{200f}", "\u{2066}", "\u{3164}", "\u{e0001}\u{2066}", " \u{200e}\t", "误差"] {
        let cells = guarded(p, || mixed8_structural("m", &t, Some(p)));
        assert_eq!(cells.len(), 5);
        for s in &cells {
            assert!(s.provenance.is_none() && s.verdict != Verdict::WithinDocumentedUncertainty, "{p:?}");
            let j = s.to_json();
            assert_eq!(j["uncertainty_provenance_input"], "unsupported_no_ascii_alphanumeric", "{p:?}");
            provenance_labels_consistent(&j, p);
        }
    }
    let p = "\u{200e}error model 3\u{200f}";
    let cells = mixed8_structural("m", &t, Some(p));
    assert!(cells.iter().any(|s| s.verdict == Verdict::WithinDocumentedUncertainty));
    for s in &cells {
        assert_eq!(s.provenance.as_deref(), Some(p));
        provenance_labels_consistent(&s.to_json(), p);
    }
}

#[test]
fn a12_cli_provenance_needs_ascii_identifier() {
    use std::ffi::OsStr;
    use std::os::unix::ffi::OsStrExt;
    let sz = |v: &str, u: &str, p: Option<&str>| -> Value {
        let mut a = vec!["structural-zero", "cell", v, u];
        if let Some(x) = p {
            a.push(x);
        }
        let o = bin().args(&a).output().unwrap();
        assert_eq!(o.status.code(), Some(0), "{p:?}: {}", String::from_utf8_lossy(&o.stderr));
        let j: Value = serde_json::from_slice(&o.stdout).unwrap();
        provenance_labels_consistent(&j, p.unwrap_or("omitted"));
        assert_eq!(j["uncertainty_provenance_input"], input_label(p), "{p:?}");
        j
    };
    // the reviewed case first: value 1e-3, uncertainty 2e-3, fifth argument U+200E only
    let j = sz("1e-3", "2e-3", Some("\u{200e}"));
    assert_eq!(j["verdict"], "within_uncertainty_without_provenance");
    assert_eq!(j["withhold_validation"], true);
    assert!(j["uncertainty_provenance"].is_null());
    let mut none: Vec<(String, Option<String>)> = vec![("omitted".into(), None), ("empty".into(), Some(String::new()))];
    none.extend(unsupported_provenance().into_iter().map(|(n, t)| (n, Some(t))));
    for (n, p) in &none {
        let p = p.as_deref();
        let j = sz("1e-3", "2e-3", p);
        assert_eq!(j["verdict"], "within_uncertainty_without_provenance", "{n}");
        assert!(j["uncertainty_provenance"].is_null(), "{n}");
        assert_eq!(sz("1e-3", "0", p)["verdict"], "inconsistent_nonzero_with_zero_uncertainty", "{n}");
        assert_eq!(sz("0", "2e-3", p)["verdict"], "exact_zero", "{n}");
        assert_eq!(sz("5e-3", "2e-3", p)["verdict"], "outside_uncertainty", "{n}");
        assert_eq!(sz("1e-3", "null", p)["verdict"], "uncertainty_unavailable", "{n}");
    }
    for p in identified_provenance() {
        let j = sz("1e-3", "2e-3", Some(p));
        assert_eq!(j["verdict"], "within_documented_uncertainty", "{p:?}");
        assert_eq!(j["uncertainty_provenance"], json!(p), "claim kept byte for byte");
        assert_eq!(j["withhold_validation"], false);
        assert_eq!(sz("1e-3", "0", Some(p))["verdict"], "inconsistent_nonzero_with_zero_uncertainty", "{p:?}");
        assert_eq!(sz("0", "2e-3", Some(p))["verdict"], "exact_zero", "{p:?}");
    }
    // arguments that are not UTF-8 are refused: exit 2, empty stdout, no panic
    for bytes in [&[0xffu8][..], &[0xe2, 0x80], &[0xed, 0xa0, 0x80], &[0xc0, 0xaf], b"ok\xff", &[0xe2, 0x80, 0x8e, 0xff]] {
        let bad = OsStr::from_bytes(bytes);
        let s = |x: &'static str| OsStr::new(x);
        for args in [
            vec![s("structural-zero"), s("cell"), s("1e-3"), s("2e-3"), bad],
            vec![s("structural-zero"), bad, s("1e-3"), s("2e-3")],
            vec![s("structural-zero"), s("cell"), bad, s("2e-3")],
            vec![bad],
            vec![s("check-untrusted-offline"), bad, bad],
        ] {
            let o = bin().args(&args).output().unwrap();
            let err = String::from_utf8_lossy(&o.stderr);
            assert_eq!(o.status.code(), Some(2), "{bytes:x?}: {err}");
            assert!(o.stdout.is_empty(), "{bytes:x?}");
            assert!(!err.contains("panicked"), "{bytes:x?}: {err}");
        }
    }
}

#[test]
fn a13_integer_wire_type_object_refused_before_value_coercion() {
    let dir = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("a13");
    std::fs::create_dir_all(&dir).unwrap();
    let w = |n: &str, s: &[u8]| {
        let p = dir.join(n);
        std::fs::write(&p, s).unwrap();
        p.to_str().unwrap().to_string()
    };
    let from = "\"transport_verified_digits\":10}";
    for e in EVENTS {
        let l = line(e);
        let t = synthetic_text(&l);
        // sorted keys: the first occurrence closes provenance, the second closes uncertainties
        let parts: Vec<&str> = t.split(from).collect();
        assert_eq!(parts.len(), 3, "fixture layout");
        let ev = w("ev.nl1", l.as_bytes());
        let ps: Vec<String> = hash_packets(&l).iter().enumerate().map(|(i, p)| w(&format!("p{i}.json"), p.as_bytes())).collect();
        for key in ["$serde_json::private::Number", "\\u0024serde_json::private::Number"] {
            for which in 0..2 {
                let rep = format!("\"transport_verified_digits\":{{\"{key}\":\"10\"}}}}");
                let (a, b) = if which == 0 { (rep.as_str(), from) } else { (from, rep.as_str()) };
                let txt = format!("{}{a}{}{b}{}", parts[0], parts[1], parts[2]);
                let name = format!("{e} {key} {}", ["provenance", "uncertainties"][which]);
                for err in refused_guarded(&l, &txt, &name) {
                    assert!(!err.is_empty(), "{name}");
                }
                let lo = w("lower.json", txt.as_bytes());
                let mut fin = vec!["finalize-untrusted-offline".to_string(), ev.clone(), lo.clone()];
                fin.extend(ps.iter().cloned());
                for a in [vec!["check-untrusted-offline".to_string(), ev.clone(), lo.clone()], fin] {
                    let o = bin().args(&a).output().unwrap();
                    let err = String::from_utf8_lossy(&o.stderr);
                    assert_eq!(o.status.code(), Some(2), "{name}: {err}");
                    assert!(o.stdout.is_empty() && !err.contains("panicked"), "{name}: {err}");
                }
            }
        }
        // the unmodified fixture with a plain integer is accepted on every entry
        accepted_issues(&l, &t, "plain integer");
    }
}
