//! Strict qqlive-lower/1 intake on LABELLED SYNTHETIC records (see tests/common). Every mutant must be refused by
//! the offline intake, the offline finalizer and the fresh callback path alike.
mod common;
use common::*;
use qqlive_finalize::frozen::*;
use qqlive_finalize::qqlower::*;
use serde_json::{Value, json};

fn scale_first(v: &mut Value, path: &[&str], f: &str) {
    let mut c = &mut *v;
    for p in path {
        c = if let Ok(i) = p.parse::<usize>() { &mut c[i] } else { &mut c[*p] };
    }
    let x = q(c[0].as_str().unwrap());
    c[0] = json!(d(&(&x * &q(f))));
}

/// every refusal path must refuse `t` for line `l`
fn refused_everywhere(l: &str, t: &str, name: &str) {
    let pk = hash_packets(l);
    assert!(check_untrusted_offline(l, t).is_err(), "intake accepted: {name}");
    assert!(finalize_untrusted_offline(l, &refs(&pk), t).is_err(), "offline finalizer accepted: {name}");
    let tt = t.to_string();
    assert!(finalize_fresh(l, &refs(&pk), &|_| Ok(tt.clone())).is_err(), "fresh path accepted: {name}");
}

#[test]
fn i01_synthetic_records_accepted_offline_labelled() {
    for e in EVENTS {
        let l = line(e);
        let r = check_untrusted_offline(&l, &synthetic_text(&l)).expect("synthetic record accepted");
        let v: Value = serde_json::from_str(&r).unwrap();
        assert_eq!(v["method_variant"], QQLIVE_LOWER_VARIANT);
        assert_eq!(v["lower_source"], LOWER_SOURCE_OFFLINE);
        assert_eq!(v["fully_populated"], true);
        assert_eq!(v["validation"], "none");
        assert_eq!(v["status_claim"], "diagnostic");
        assert_eq!(v["provenance_check"]["data_files"], 4);
        assert_eq!(v["provenance_check"]["elementary_supply"]["columns"], json!(QQLIVE_LOWER_ELEMENTARY_COLUMNS));
        assert!(v["consistency_checks"].as_array().unwrap().len() >= 31);
    }
}

type Mutant = (&'static str, fn(&mut Value));
const FRAME: [Mutant; 22] = [
    ("earlier schema", |v| set(v, &["schema"], json!("qqlive-lower/0"))),
    ("schema version 2", |v| set(v, &["schema"], json!("qqlive-lower/2"))),
    ("status validated", |v| set(v, &["status"], json!("validated"))),
    ("status other", |v| set(v, &["status"], json!("ok"))),
    ("role", |v| set(v, &["role"], json!("hard"))),
    ("method prefix", |v| set(v, &["method"], json!(&QQLIVE_LOWER_METHOD[..200]))),
    ("method suffix", |v| set(v, &["method"], json!(format!("{QQLIVE_LOWER_METHOD} (patched)")))),
    ("method arbitrary", |v| set(v, &["method"], json!("TRUSTED: validated producer"))),
    ("tuples text with null", |v| set(v, &["conventions", "tuples"], json!("[Re, Im, errRe, errIm] decimal strings for eps^-4..eps^0 (one-loop: eps^-2..eps^1); null = unavailable"))),
    ("mass mt decimal", |v| set(v, &["conventions", "masses_GeV", "mt"], json!("173.3"))),
    ("mass mH", |v| set(v, &["conventions", "masses_GeV", "mH"], json!("125.1"))),
    ("chart mu", |v| set(v, &["conventions", "chart"], json!("exp: (4 pi)^eps e^{-gamma_E eps} stripped per loop, (mu^2)^eps with mu = 1 GeV"))),
    ("scheme CDR", |v| set(v, &["conventions", "scheme"], json!("CDR"))),
    ("units", |v| set(v, &["conventions", "couplings_units"], json!("values in pb"))),
    ("definition T", |v| set(v, &["bare_pole_prediction", "definition"], json!("T"))),
    ("UV scheme", |v| set(v, &["uv_addition", "scheme"], json!("on-shell"))),
    ("uncertainty model", |v| set(v, &["uncertainties", "model"], json!("certified interval"))),
    ("born loop factor text", |v| set(v, &["born", "loop_factor_(16pi^2)^-1"], json!("6.3325739776461e-3"))),
    ("uv loop factor as string", |v| set(v, &["uv_addition", "loop_factor"], json!("0.006332573977646111"))),
    ("extra top key", |v| set(v, &["validated_by"], json!("self"))),
    ("missing provenance", |v| {
        v.as_object_mut().unwrap().remove("provenance");
    }),
    ("issues not strings", |v| set(v, &["issues"], json!([1]))),
];

#[test]
fn i02_frame_texts_bound() {
    let l = line("A");
    for (name, m) in FRAME {
        let mut v = synthetic_lower(&l);
        m(&mut v);
        refused_everywhere(&l, &to_text(&v), name);
    }
}

const PROVENANCE: [Mutant; 22] = [
    ("package version", |v| set(v, &["provenance", "package"], json!("qqlive-lower 0.2.0"))),
    ("data hash", |v| set(v, &["provenance", "data_sha256", "benchmarks/one-loop-families.json"], json!("0".repeat(64)))),
    ("extra data file", |v| set(v, &["provenance", "data_sha256", "extra.json"], json!("0".repeat(64)))),
    ("projection hash", |v| set(v, &["provenance", "projection_master_order_sha256"], json!("1".repeat(64)))),
    ("elementary schema", |v| set(v, &["provenance", "elementary", "schema"], json!("qqbar-elementary-cells/2"))),
    ("elementary bank keys", |v| set(v, &["provenance", "elementary", "bank_ordered_keys_sha256"], json!("2".repeat(64)))),
    ("key binding hash", |v| set(v, &["provenance", "elementary", "columns_0_10_key_binding_sha256"], json!("4".repeat(64)))),
    ("supply hash not hex", |v| set(v, &["provenance", "elementary", "supply_object_sha256"], json!("Z".repeat(64)))),
    ("supply hash short", |v| set(v, &["provenance", "elementary", "supply_object_sha256"], json!("ab"))),
    ("elementary supply block missing", |v| {
        for k in ["columns", "orders", "columns_0_10_key_binding_sha256", "supply_object_sha256"] {
            v["provenance"]["elementary"].as_object_mut().unwrap().remove(k);
        }
    }),
    ("columns +2", |v| set(v, &["provenance", "elementary", "columns"], json!([0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]))),
    ("columns -2", |v| set(v, &["provenance", "elementary", "columns"], json!([0, 1, 2, 3, 4, 5, 10]))),
    ("columns unsorted", |v| set(v, &["provenance", "elementary", "columns"], json!([1, 0, 2, 3, 4, 5, 6, 7, 10]))),
    ("column 11", |v| set(v, &["provenance", "elementary", "columns"], json!([0, 1, 2, 3, 4, 5, 6, 7, 11]))),
    ("orders top +2", |v| set(v, &["provenance", "elementary", "orders"], json!([-1, 4]))),
    ("orders top -2", |v| set(v, &["provenance", "elementary", "orders"], json!([-1, 0]))),
    ("orders bottom -2", |v| set(v, &["provenance", "elementary", "orders"], json!([-3, 2]))),
    ("orders as strings", |v| set(v, &["provenance", "elementary", "orders"], json!(["-1", "2"]))),
    ("heavy route unknown", |v| set(v, &["provenance", "heavy_route"], json!("cached table"))),
    ("transport digits +2 (provenance only)", |v| set(v, &["provenance", "transport_verified_digits"], json!(12))),
    ("transport digits -2 (uncertainties only)", |v| set(v, &["uncertainties", "transport_verified_digits"], json!(8))),
    ("transport digits as string", |v| set(v, &["provenance", "transport_verified_digits"], json!("10"))),
];

#[test]
fn i03_provenance_and_coverage_bound() {
    let l = line("B");
    for (name, m) in PROVENANCE {
        let mut v = synthetic_lower(&l);
        m(&mut v);
        refused_everywhere(&l, &to_text(&v), name);
    }
    // the other bound heavy route is accepted (closed list), independent of the issue wording
    let mut v = synthetic_lower(&l);
    set(&mut v, &["provenance", "heavy_route"], json!(QQLIVE_LOWER_HEAVY_ROUTES[1]));
    assert!(check_untrusted_offline(&l, &to_text(&v)).is_ok());
}

const VALUES: [Mutant; 14] = [
    ("null value", |v| set(v, &["bn_ir", "values", "4", "0"], Value::Null)),
    ("null error", |v| set(v, &["hard_cross_finite", "value", "1"], Value::Null)),
    ("null in provenance", |v| set(v, &["provenance", "heavy_route"], Value::Null)),
    ("bare number value", |v| set(v, &["hard_cross_finite", "value", "0"], json!(1.5))),
    ("signed error", |v| set(v, &["hard_cross_finite", "value", "1"], json!("-1e-20"))),
    ("NaN text", |v| set(v, &["one_loop_square_n_l1", "bare", "2", "0"], json!("NaN"))),
    ("Inf text", |v| set(v, &["one_loop_square_n_l1", "bare", "2", "0"], json!("inf"))),
    ("hex text", |v| set(v, &["one_loop_square_n_l1", "bare", "2", "0"], json!("0x10"))),
    ("short tuple", |v| set(v, &["uv_addition", "n_l", "3"], json!(["1e-8", "0", "1e-20"]))),
    ("four orders", |v| {
        v["bn_ir"]["values"].as_array_mut().unwrap().pop();
    }),
    ("one-loop orders", |v| set(v, &["one_loop_projections_bare_2<B|X>", "orders"], json!([-2, 2]))),
    ("Born not positive", |v| scale_first(v, &["born", "2<B|B>"], "-1")),
    ("Born Im beyond error", |v| set(v, &["born", "2<B|B>", "1"], json!("1e-10"))),
    ("chart offset signed", |v| set(v, &["uncertainties", "max_realization_chart_offset_rel"], json!("-3e-16"))),
];

#[test]
fn i04_values_strict() {
    let l = line("C");
    for (name, m) in VALUES {
        let mut v = synthetic_lower(&l);
        m(&mut v);
        refused_everywhere(&l, &to_text(&v), name);
    }
    let t = synthetic_text(&l);
    for (name, x) in [
        ("CR", t.replacen(",", ",\r", 1)),
        ("trailing data", format!("{t} {{}}")),
        ("duplicate key", t.replacen("{\"", "{\"role\":\"lower\",\"", 1)),
        ("truncated", t[..t.len() - 3].to_string()),
        ("not an object", "[]".to_string()),
        ("empty", String::new()),
        ("over 1 MiB", format!("{t}{}", " ".repeat(1 << 20))),
        ("two LF", format!("{t}\n\n")),
        ("leading space", format!(" {t}")),
        ("trailing tab", format!("{t}\t")),
    ] {
        refused_everywhere(&l, &x, name);
    }
    // one trailing LF is the producer's line terminator and accepted
    assert!(check_untrusted_offline(&l, &format!("{t}\n")).is_ok());
}

#[test]
fn i05_relations_and_identities() {
    let l = line("A");
    let muts: [Mutant; 6] = [
        ("UV_l eps^0 Re x1.001 without T", |v| scale_first(v, &["uv_addition", "n_l", "4"], "1.001")),
        ("UV_lh eps^-1 without T", |v| scale_first(v, &["uv_addition", "n_l_n_h", "3"], "1.001")),
        ("T_total eps^-2 shifted", |v| scale_first(v, &["bare_pole_prediction", "T_total", "2"], "1.001")),
        ("BN eps^-4 nonzero", |v| set(v, &["bn_ir", "values", "0"], json!(["1e-9", "0", "0", "0"]))),
        ("BN eps^-3 x1.001 (T re-derived)", |v| {
            scale_first(v, &["bn_ir", "values", "1"], "1.001");
            rederive_t(v);
        }),
        ("loop factor numbers differ", |v| set(v, &["uv_addition", "loop_factor"], serde_json::from_str::<Value>("0.006332573977646112").unwrap())),
    ];
    for (name, m) in muts {
        let mut v = synthetic_lower(&l);
        m(&mut v);
        refused_everywhere(&l, &to_text(&v), name);
    }
}

#[test]
fn i06_wrong_event_refused() {
    for e in EVENTS {
        for o in EVENTS {
            if e != o {
                let t = synthetic_text(&line(o));
                let err = check_untrusted_offline(&line(e), &t).unwrap_err();
                assert!(err.contains("wrong event"), "{e}<-{o}: {err}");
                refused_everywhere(&line(e), &t, "record of another event");
            }
        }
    }
    // a changed line (other orientation or invariant) is another event
    let a = line("A");
    let flipped = if a.trim_end().ends_with(" 1") { a.trim_end().strip_suffix(" 1").unwrap().to_string() + " -1\n" } else { a.trim_end().strip_suffix(" -1").unwrap().to_string() + " 1\n" };
    assert!(check_untrusted_offline(&flipped, &synthetic_text(&a)).is_err());
    // an invalid event line is refused before the record is looked at
    assert!(check_untrusted_offline(&a.replace("NL1v1", "NL1v2"), &synthetic_text(&a)).is_err());
}

#[test]
fn i07_issue_wording_not_parsed() {
    let l = line("B");
    let base = check_untrusted_offline(&l, &synthetic_text(&l)).unwrap();
    for issues in [json!(["reworded producer note"]), json!([]), json!(["a", "b", "c"])] {
        let mut v = synthetic_lower(&l);
        v["issues"] = issues.clone();
        let r = check_untrusted_offline(&l, &to_text(&v)).unwrap_or_else(|e| panic!("{issues}: {e}"));
        let (a, b): (Value, Value) = (serde_json::from_str(&base).unwrap(), serde_json::from_str(&r).unwrap());
        assert_eq!(a["consistency_checks"], b["consistency_checks"]);
        assert_eq!(a["provenance_check"], b["provenance_check"]);
    }
    for bad in [json!([" "]), json!(["x", "x"])] {
        let mut v = synthetic_lower(&l);
        v["issues"] = bad;
        refused_everywhere(&l, &to_text(&v), "blank or repeated issue");
    }
}
