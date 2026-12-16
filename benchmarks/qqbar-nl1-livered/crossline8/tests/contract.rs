//! Fast tests (no full-precision evaluation): input contract, refusals, census pin, exact kinematics, JSON shape.
use crossline8::*;

const A: &str = "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n";
const B: &str = "NL1v1 3431/220 -841/192 -603/182 -119/24 -5327/880 1\n";

#[test]
fn census_pin_and_routes() {
    let s = setup().expect("setup");
    assert_eq!(s.routes.len(), 8);
    assert_eq!(exact::sha_hex(CENSUS), CENSUS_SHA256);
}

#[test]
fn parse_accepts_contract_events() {
    for l in [A, B] {
        let e = event::parse(l).expect("parse");
        assert_eq!(e.sha256, exact::sha_hex(l.as_bytes()));
        assert!(e.realisation_rel < 1e-14, "{}", e.realisation_rel);
        // exact shells
        let k = kin_of(&e);
        for (i, m) in [(0usize, exact::rz()), (1, exact::rz()), (2, e.m2.clone()), (3, e.m2.clone())] {
            let v = exact::xunit(i);
            assert!(k.dot(&v, &v) == m);
        }
        let h = exact::qq(1562500, 3003289) * &e.m2;
        assert!(k.dot(&exact::P5, &exact::P5) == h);
    }
}

#[test]
fn refusals() {
    let bad = [
        "",
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1",          // no LF
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n\n",      // two lines
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\r\n",      // CR
        "NL1v1  171/11 -13/3 -44/13 -44/9 -67/11 1\n",       // double space
        "NL1v2 171/11 -13/3 -44/13 -44/9 -67/11 1\n",        // tag
        "NL1v1 342/22 -13/3 -44/13 -44/9 -67/11 1\n",        // not reduced
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 0\n",        // orientation
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 +1\n",
        "NL1v1 +171/11 -13/3 -44/13 -44/9 -67/11 1\n",
        "NL1v1 171/-11 -13/3 -44/13 -44/9 -67/11 1\n",
        "NL1v1 171 -13/3 -44/13 -44/9 -67/11 1\n",           // missing /DEN
        "NL1v1 15.5 -13/3 -44/13 -44/9 -67/11 1\n",
        "NL1v1 0171/11 -13/3 -44/13 -44/9 -67/11 1\n",
        "NL1v1 -0/1 -13/3 -44/13 -44/9 -67/11 1\n",
        "NL1v1 9/1 -13/3 -44/13 -44/9 -67/11 1\n",           // below threshold
        "NL1v1 171/11 5/1 -44/13 -44/9 -67/11 1\n",          // p1.p3 < 0
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11\n",          // 6 tokens
    ];
    for b in bad {
        let r = evaluate_with(b, &Options::reduced(4, 4));
        assert!(r.is_err(), "accepted {b:?}");
        assert!(r.err().unwrap().starts_with("invalid input"), "{b:?}");
    }
}

#[test]
fn orientation_realises_sign() {
    let a = event::parse(A).unwrap();
    let m = event::parse(&A.replace(" 1\n", " -1\n")).unwrap();
    assert_eq!(a.orientation, 1);
    assert_eq!(m.orientation, -1);
    assert_eq!(a.p[3][2], -m.p[3][2]);
}

#[test]
fn json_shape_at_tiny_settings() {
    // structure only (n = 6 is far from converged; status must then be diagnostic)
    let r = evaluate_with(A, &Options::reduced(6, 4)).expect("eval");
    let s = to_json(&r);
    let v = json::parse(s.as_bytes()).expect("json");
    let keys: Vec<&str> = match &v {
        json::J::Obj(o) => o.iter().map(|x| x.0.as_str()).collect(),
        _ => panic!(),
    };
    assert_eq!(keys, ["schema", "event_sha256", "role", "ids", "method", "status", "issues", "coeffs"]);
    let c = v.get("coeffs").unwrap().arr().unwrap();
    assert_eq!(c.len(), 5);
    for t in c {
        let t = t.arr().unwrap();
        assert_eq!(t.len(), 4);
        for x in t {
            let s = x.s().expect("decimal string");
            let f: f64 = s.parse().unwrap();
            assert!(f.is_finite());
        }
    }
    assert!(s.is_ascii());
}

#[test]
fn settings_guards() {
    for o in [
        Options { settings: vec![], conj_i0: false },
        Options { settings: vec![C_SET, C_SET], conj_i0: false },
        Options { settings: vec![Setting { n: 1, ..C_SET }], conj_i0: false },
        Options { settings: vec![Setting { k: 8, ..C_SET }], conj_i0: false },
        Options { settings: vec![Setting { rho: 0.0, ..C_SET }], conj_i0: false },
        Options { settings: vec![Setting { rho: f64::NAN, ..C_SET }], conj_i0: false },
        Options { settings: vec![Setting { lam: f64::INFINITY, ..C_SET }], conj_i0: false },
        Options { settings: vec![C_SET, Q64_SET, Setting { tag: "X", ..C_SET }], conj_i0: false },
    ] {
        let r = evaluate_with(A, &o);
        assert!(r.is_err(), "accepted {:?}", o.settings);
        assert!(r.err().unwrap().starts_with("invalid settings"));
    }
}

#[test]
fn diagnostic_status_and_raw_zero_order() {
    let r = evaluate_with(B, &Options::reduced(6, 4)).expect("eval");
    assert_eq!(r.status, "diagnostic");
    assert!(r.issues.iter().any(|s| s.starts_with("diagnostic:")));
    assert!(r.issues.iter().any(|s| s.contains("non-production")));
    // eps^-4 printed raw (analytically zero), never zero filled; errors finite and non-negative
    for (v, e) in &r.coeffs {
        let (er, ei) = e.expect("err");
        assert!(v.re.is_finite() && v.im.is_finite() && er >= 0.0 && ei >= 0.0 && er.is_finite() && ei.is_finite());
    }
    assert!(r.checks.iter().any(|c| c.name.starts_with("Z group eps^-4")));
    // every failed check is an issue
    for c in r.checks.iter().filter(|c| !c.pass) {
        assert!(r.issues.iter().any(|s| s.contains(&c.name)));
    }
    // per-piece evidence: metric plus Ward pieces for all eight graphs at both settings
    for set in ["C", "Q64"] {
        for (g, _) in IDS {
            assert!(r.pieces[set].contains_key(&format!("{g}|metric")));
            assert!(r.pieces[set].keys().any(|k| k.starts_with(&format!("{g}|long|"))));
        }
    }
}

#[test]
fn single_setting_gives_null_errors() {
    for conj in [false, true] {
        let r = evaluate_with(A, &Options { settings: vec![Setting { n: 6, ..C_SET }], conj_i0: conj }).expect("eval");
        assert!(r.coeffs.iter().all(|c| c.1.is_none()));
        assert!(to_json(&r).contains("null,null"));
        assert_eq!(r.status, "diagnostic");
        // method and issues agree with null errors and skipped G5/Z
        assert!(r.issues.iter().any(|s| s == ISSUE_SINGLE_SETTING), "{:?}", r.issues);
        assert!(!r.checks.iter().any(|c| c.name.starts_with("G5") || c.name.starts_with("Z ")));
        assert!(r.method.contains("err = null (single setting"), "{}", r.method);
        assert!(r.method.contains("checks G1-G4 (G5,Z skipped: single setting)"), "{}", r.method);
        assert!(!r.method.contains("checks G1-G5,Z") && !r.method.contains("|C--|") && !r.method.contains("coverage checked"), "{}", r.method);
        assert_eq!(r.method.contains("WRONG-BRANCH"), conj);
        assert_eq!(r.issues.iter().any(|s| s == ISSUE_WRONG_BRANCH), conj);
    }
}

#[test]
fn two_setting_physical_method_text() {
    let r = evaluate_with(A, &Options::reduced(6, 4)).expect("eval");
    assert!(r.method.contains("contour deformation (-i0)") && !r.method.contains("WRONG-BRANCH"));
    assert!(r.method.contains("err = transported sum_g |col| |C-Q64|") && r.method.contains("checks G1-G5,Z"));
    assert!(!r.issues.iter().any(|s| s == ISSUE_SINGLE_SETTING || s == ISSUE_WRONG_BRANCH));
}

#[test]
fn digit_cap() {
    let big = format!("NL1v1 1{}/1 -13/3 -44/13 -44/9 -67/11 1\n", "0".repeat(120));
    let e = evaluate_with(&big, &Options::reduced(4, 4)).err().unwrap();
    assert!(e.starts_with("invalid input") && e.contains("120"), "{e}");
}
