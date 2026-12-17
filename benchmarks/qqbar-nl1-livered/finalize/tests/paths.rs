//! Entry paths on LABELLED SYNTHETIC fixtures: fresh bound callback (production API), explicitly untrusted offline
//! record, in-process group producers, and refusal of incomplete packet sets (never filled). The full 87-ID
//! combinations here are fixture-only controls: fixture packets and a synthetic lower, no physics.
mod common;
use common::*;
use qqlive_core::groups::GroupCallbacks;
use qqlive_core::packet::Status;
use qqlive_finalize::qqlower::*;
use qqlive_finalize::{Finalized, STATUS_COMPLETE};
use serde_json::Value;
use std::cell::Cell;

fn strip_inputs(f: &Finalized) -> Value {
    let mut j = f.json.clone();
    j.as_object_mut().unwrap().remove("inputs");
    j.as_object_mut().unwrap().remove("status");
    j
}

#[test]
fn p01_fresh_callback_called_once_with_exact_line_and_bound() {
    for e in EVENTS {
        let l = line(e);
        let pk = hash_packets(&l);
        let calls = Cell::new(0u32);
        let cb = |x: &str| -> Result<String, String> {
            calls.set(calls.get() + 1);
            assert_eq!(x, l, "callback receives exactly the event line");
            Ok(synthetic_text(x))
        };
        let f = finalize_fresh(&l, &refs(&pk), &cb).expect("fresh");
        assert_eq!(calls.get(), 1);
        assert_eq!(f.status, STATUS_COMPLETE);
        assert_eq!(f.json["schema"], "qqlive-finalize-v2");
        assert_eq!(f.json["inputs"]["lower_source"], LOWER_SOURCE_FRESH);
        assert_eq!(f.json["inputs"]["lower_callback_calls"], 1);
        assert_eq!(f.json["inputs"]["core"]["n_ids"], 87, "fixture-only full 87-ID combination");
        assert_eq!(f.json["validation"].as_str().unwrap().split(':').next(), Some("none"));
    }
}

#[test]
fn p02_fresh_callback_refusals() {
    let (a, b) = (line("A"), line("B"));
    let pk = hash_packets(&a);
    let err = finalize_fresh(&a, &refs(&pk), &|_| Ok(synthetic_text(&b))).unwrap_err();
    assert!(err.contains("wrong event"), "{err}");
    assert!(finalize_fresh(&a, &refs(&pk), &|_| Err("boom".into())).unwrap_err().contains("fresh callback"));
    assert!(finalize_fresh(&a, &refs(&pk), &|_| Ok(" \n".into())).is_err());
    // invalid or unphysical event: the callback is never called
    let calls = Cell::new(0);
    for bad in [b.replace("NL1v1", "NL1v2"), "NL1v1 1/1 -1/1 -1/1 -1/1 -1/1 1\n".to_string()] {
        assert!(finalize_fresh(&bad, &refs(&pk), &|x| {
            calls.set(calls.get() + 1);
            Ok(synthetic_text(x))
        })
        .is_err());
    }
    assert_eq!(calls.get(), 0);
    // packets of another event with the right lower
    let pb = hash_packets(&b);
    assert!(finalize_fresh(&a, &refs(&pb), &|x| Ok(synthetic_text(x))).is_err());
}

#[test]
fn p03_offline_record_labelled_untrusted_same_numbers() {
    for e in EVENTS {
        let l = line(e);
        let pk = hash_packets(&l);
        let f = finalize_untrusted_offline(&l, &refs(&pk), &synthetic_text(&l)).expect("offline");
        assert_eq!(f.status, STATUS_OFFLINE);
        assert_eq!(f.json["status"], STATUS_OFFLINE);
        assert_eq!(f.json["inputs"]["lower_source"], LOWER_SOURCE_OFFLINE);
        assert!(f.json["inputs"]["lower_callback_calls"].is_null(), "an offline record is never reported as a callback");
        assert!(f.json["inputs"]["lower_trust"].as_str().unwrap().contains("UNTRUSTED"));
        let g = finalize_fresh(&l, &refs(&pk), &|x| Ok(synthetic_text(x))).unwrap();
        assert_ne!(f.json["inputs"]["lower_source"], g.json["inputs"]["lower_source"]);
        assert_eq!(strip_inputs(&f), strip_inputs(&g), "{e}: same exact numbers on both paths");
    }
}

fn lines(l: &str, roles: &[&str]) -> Result<String, String> {
    let sha = esha(l);
    Ok(roles.iter().map(|r| packet(l, r, &hash_coeffs(&sha, r), Status::Diagnostic) + "\n").collect())
}
fn cbs() -> GroupCallbacks {
    GroupCallbacks {
        q36_mixed8: |l| lines(l, &["q36", "mixed8"]),
        topline8_topside6: |l| lines(l, &["topline8", "topside6"]),
        q11: |l| lines(l, &["q11"]),
        triangle6: |l| lines(l, &["triangle6"]),
        penta4: |l| lines(l, &["penta4"]),
        crossline8: |l| lines(l, &["crossline8"]),
    }
}
fn cbs_missing_three() -> GroupCallbacks {
    GroupCallbacks { q11: |_| Err("TEST FIXTURE: role not available".into()), triangle6: |_| Err("TEST FIXTURE: role not available".into()), penta4: |_| Ok(String::new()), ..cbs() }
}

#[test]
fn p04_group_producers_fresh_path() {
    for e in EVENTS {
        let l = line(e);
        let f = finalize_groups_fresh(&l, &cbs(), &|x| if x == l { Ok(synthetic_text(x)) } else { Err("TEST FIXTURE: other event".into()) }).expect("groups fresh");
        assert_eq!(f.json["inputs"]["lower_source"], LOWER_SOURCE_FRESH);
        let g = finalize_fresh(&l, &refs(&hash_packets(&l)), &|x| Ok(synthetic_text(x))).unwrap();
        for k in 0..5 {
            assert_eq!(f.bare[k].re.v, g.bare[k].re.v);
            assert_eq!(f.bare[k].im.e, g.bare[k].im.e);
            assert_eq!(f.h[k].re.v, g.h[k].re.v);
        }
        assert_eq!(f.json["poles"], g.json["poles"]);
    }
    let a = line("A");
    assert!(finalize_groups_fresh(&a, &cbs(), &|_| Ok(synthetic_text(&line("C")))).is_err());
    // three groups unavailable (21 IDs): refused, never filled
    let err = finalize_groups_fresh(&a, &cbs_missing_three(), &|x| Ok(synthetic_text(x))).unwrap_err();
    assert!(!err.is_empty());
}

#[test]
fn p05_incomplete_or_inconsistent_packet_sets_refused() {
    let l = line("C");
    let pk = hash_packets(&l);
    let lo = synthetic_text(&l);
    // the five roles q36, mixed8, topline8, topside6, crossline8 (66 IDs) without q11, penta4, triangle6
    let five: Vec<String> = pk.iter().filter(|p| !["\"q11\"", "\"penta4\"", "\"triangle6\""].iter().any(|r| p.contains(&format!("\"role\":{r}")))).cloned().collect();
    assert_eq!(five.len(), 5);
    let err = finalize_untrusted_offline(&l, &refs(&five), &lo).unwrap_err();
    assert!(err.contains("missing roles"), "{err}");
    assert!(finalize_fresh(&l, &refs(&five), &|x| Ok(synthetic_text(x))).is_err());
    // seven roles, a duplicated role, nine packets, an empty set
    let mut dup = pk.clone();
    dup[3] = pk[4].clone();
    let mut nine = pk.clone();
    nine.push(pk[0].clone());
    for (name, set) in [("seven", pk[..7].to_vec()), ("duplicate role", dup), ("nine", nine), ("empty", vec![])] {
        assert!(finalize_untrusted_offline(&l, &refs(&set), &lo).is_err(), "{name}");
        assert!(finalize_fresh(&l, &refs(&set), &|x| Ok(synthetic_text(x))).is_err(), "{name}");
    }
}
