//! End-to-end tests with the real two-loop evaluation (about 20-30 s per event in release mode). They check the
//! strict packet shape, the shared-evaluation interfaces, determinism and the gate status. They do NOT check any
//! physics value against a stored number.
use nl1q44::live::{self, Engine, EngineCfg, PERMANENT_LIMITATION};
use nl1q44::strict::split_bundle;

const A: &str = "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n";
const C: &str = "NL1v1 100000000/3003289 -19441/3125 -16274883/1000000 -3938149/250000 -2369151/1000000 -1\n";

fn coeffs(line: &str) -> Vec<Vec<serde_json::Value>> {
    let v: serde_json::Value = serde_json::from_str(line).unwrap();
    v["coeffs"].as_array().unwrap().iter().map(|r| r.as_array().unwrap().clone()).collect()
}

#[test]
fn e2e_production_bundle_interfaces_and_gates() {
    let (b, ev) = nl1q44::evaluate_detailed(A).unwrap();
    let out = b.joined();
    let [q, m] = split_bundle(&out, Some(&b.event_sha256)).unwrap();
    // gates: production settings are expected to pass every internal gate on this event
    let failed: Vec<String> = ev.failed_gates().iter().map(|g| format!("{} ({} vs {})", g.name, g.residual, g.bound)).collect();
    assert!(failed.is_empty(), "unexpected failed gates: {failed:?}");
    for line in [&q, &m] {
        let v: serde_json::Value = serde_json::from_str(line).unwrap();
        assert_eq!(v["status"], "diagnostic");
        assert_eq!(v["issues"][0], PERMANENT_LIMITATION);
    }
    // structural zeros: q36 order -4 and -3 Im, mixed8 orders -4 and -3; errors present everywhere
    let (cq, cm) = (coeffs(&q), coeffs(&m));
    for j in 0..4 {
        assert_eq!(cq[0][j], "0");
        assert_eq!(cm[0][j], "0");
        assert_eq!(cm[1][j], "0");
    }
    assert_eq!(cq[1][1], "0");
    assert_eq!(cq[1][3], "0");
    for c in cq.iter().chain(cm.iter()) {
        assert!(c[2].is_string() && c[3].is_string(), "uncertainty missing");
    }
    // nonzero parts carry a positive uncertainty
    assert_ne!(cq[4][2], "0");
    assert_ne!(cm[4][3], "0");
    // shared evaluation: role interfaces, adapter and repeat give identical bytes
    assert_eq!(nl1q44::evaluate_q36(A).unwrap(), q);
    assert_eq!(nl1q44::group_q36_mixed8(A).unwrap(), out);
}

#[test]
#[ignore = "about 25 s; changed event in the same process"]
fn e2e_changed_event_c_negative_orientation() {
    let a = nl1q44::evaluate(A).unwrap();
    let c = nl1q44::evaluate(C).unwrap();
    assert_ne!(a, c);
    split_bundle(&c, Some("380f017660f74213ef43a5bf4ac9e185f6ccc3708ed9f059d6617c6ec7733103")).unwrap();
}

#[test]
#[ignore = "about 40 s; preserved failure of the 256-bit settings"]
fn e2e_256_bit_settings_keep_their_failures() {
    let en = Engine::new(&EngineCfg::CONTROL_256).unwrap();
    let (b, ev) = nl1q44::evaluate_detailed_with(&en, A).unwrap();
    let mut failed: Vec<&str> = ev.failed_gates().iter().map(|g| g.name.as_str()).collect();
    failed.sort();
    // the gates whose bounds (1e-90, 1e-100) lie below 256-bit resolution, and only those
    let mut want = vec![
        "Born witness q36 exact vs mixed8 numeric",
        "event realization: invariants, shells, conservation",
        "mixed8 kernel invariant s",
        "mixed8 kernel invariant u",
        "q36 own-order unit sum equals all36",
    ];
    want.sort();
    assert_eq!(failed, want);
    // still a complete, strict, diagnostic bundle with the failures listed as issues
    split_bundle(&b.joined(), Some(&b.event_sha256)).unwrap();
    assert!(b.q36.contains("gate failed: Born witness"));
    let _ = live::PERMANENT_LIMITATION;
}
