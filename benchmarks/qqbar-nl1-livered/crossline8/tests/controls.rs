//! Low-cost physics controls (reduced quadrature): shell distinction of the maximal boxes, wrong-branch
//! detection, determinism and orientation independence of the parity-even group sum.
use crossline8::*;

const A: &str = "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n";

fn field<'a>(s: &'a str, key: &str) -> Vec<&'a str> {
    let pat = format!("\"{key}\":\"");
    s.match_indices(&pat).map(|(i, _)| {
        let r = &s[i + pat.len()..];
        &r[..r.find('"').unwrap()]
    }).collect()
}

#[test]
fn maximal_boxes_shell_and_branch() {
    let s = check::scalar_box_check(A, 48, (1, 1000)).expect("boxes");
    let own: Vec<f64> = field(&s, "kernel_over_own_lead").iter().map(|x| x.parse().unwrap()).collect();
    let other: Vec<f64> = field(&s, "kernel_over_other_case_lead").iter().map(|x| x.parse().unwrap()).collect();
    let rel1: Vec<f64> = field(&s, "rel_eps-1").iter().map(|x| x.parse().unwrap()).collect();
    assert_eq!(own.len(), 12, "4 families x 3 cases");
    for f in 0..4 {
        let (on, off, neg) = (3 * f, 3 * f + 1, 3 * f + 2);
        assert!((own[on] - 1.0).abs() < 1e-6, "on-shell lead {}", own[on]);
        assert!((other[on] - 1.5).abs() < 1e-6, "on-shell is box7 (3/2 of box8 lead)");
        assert!((own[off] - 1.0).abs() < 1e-6, "off-shell lead {}", own[off]);
        assert!((other[off] - 2.0 / 3.0).abs() < 1e-6, "off-shell is box8 (2/3), not snapped");
        assert!(rel1[on] < 1e-6, "on-shell eps^-1 {}", rel1[on]);
        // off-shell eps^-1 converges slowly near a small virtuality (quadrature); recorded, loosely bounded
        assert!(rel1[off] < 1e-2, "off-shell eps^-1 {}", rel1[off]);
        // these maximal scalar boxes have no absorptive part at this point: the +i0 branch is NOT detectable
        // at box level (vacuous negative control, recorded); branch sensitivity is tested on the group below
        assert!(rel1[neg] < 1e-6, "box-level branch sensitivity appeared {}", rel1[neg]);
    }
}

#[test]
fn branch_sensitivity_group() {
    let o = Options::reduced(10, 8);
    let mut oc = o.clone();
    oc.conj_i0 = true;
    let a = evaluate_with(A, &o).unwrap();
    let b = evaluate_with(A, &oc).unwrap();
    let mut worst = 0.0f64;
    for n in 1..5 {
        let (x, y) = (a.coeffs[n].0, b.coeffs[n].0);
        let sc = x.re.abs().max(x.im.abs());
        worst = worst.max((x.re - y.re).abs().max((x.im - y.im).abs()) / sc);
    }
    eprintln!("group +i0 vs -i0 worst relative change {worst:e}");
    assert!(worst > 1e-3, "wrong +i0 branch not detected on the group ({worst:e})");
    // metadata: the physical run names -i0 only; the control names +i0 as a wrong-branch control in method and issues
    assert!(a.method.contains("contour deformation (-i0)"), "{}", a.method);
    assert!(!a.method.contains("+i0") && !a.method.contains("WRONG-BRANCH"), "{}", a.method);
    assert!(!a.issues.iter().any(|s| s == ISSUE_WRONG_BRANCH || s.contains("+i0")));
    assert!(b.method.contains(&format!("contour deformation ({BRANCH_WRONG_CONTROL})")), "{}", b.method);
    assert!(!b.method.contains("contour deformation (-i0)"), "{}", b.method);
    assert!(b.issues.iter().any(|s| s == ISSUE_WRONG_BRANCH), "{:?}", b.issues);
    assert!(b.issues.iter().any(|s| s.contains("non-production")));
    assert_ne!(a.method, b.method);
    let d = |r: &Report| r.diagnostics.iter().find(|x| x.0 == "i0_branch").map(|x| x.1.clone());
    assert_eq!(d(&a).as_deref(), Some("-i0 physical"));
    assert_eq!(d(&b).as_deref(), Some("+i0 wrong-branch control"));
    // the same distinction survives serialisation of a detached contract packet
    assert!(to_json(&b).contains("WRONG-BRANCH CONTROL") && !to_json(&a).contains("WRONG-BRANCH"));
}

#[test]
fn deterministic_and_orientation_even() {
    let o = Options::reduced(10, 8);
    let a1 = evaluate_with(A, &o).unwrap();
    let a2 = evaluate_with(A, &o).unwrap();
    assert_eq!(to_json(&a1), to_json(&a2));
    let m = evaluate_with(&A.replace(" 1\n", " -1\n"), &o).unwrap();
    // eps^-4 is a numerical zero: scale it by the eps^-3 magnitude
    let s3 = a1.coeffs[1].0.re.abs().max(a1.coeffs[1].0.im.abs());
    for (x, y) in a1.coeffs.iter().zip(&m.coeffs) {
        let sc = x.0.re.abs().max(x.0.im.abs()).max(s3);
        assert!((x.0.re - y.0.re).abs() <= 1e-9 * sc && (x.0.im - y.0.im).abs() <= 1e-9 * sc, "{:?} {:?}", x.0, y.0);
    }
}

/// T3: the series route reproduces the circle route at the same quadrature (same points, contour and subtractions)
/// for every piece and order -4..2 within the circle extraction tail
#[test]
fn series_matches_circle_same_n() {
    let n = 10;
    let sr = evaluate_with(A, &Options { settings: vec![Setting { n, ..C_SET }], conj_i0: false }).unwrap();
    let cr_ = evaluate_with(A, &Options { settings: vec![Setting { n, engine: Engine::Circle, ..C_SET }], conj_i0: false }).unwrap();
    let rho = C_SET.rho;
    let mut worst = 0.0f64;
    for (lab, ls) in &sr.pieces["C"] {
        let lc = &cr_.pieces["C"][lab];
        let tail = cr_.tails["C"][lab];
        for ((m, a), (m2, b)) in ls.iter().zip(lc) {
            assert_eq!(m, m2);
            let d = cx::cabs(*a - *b);
            let allow = 3.0 * tail * rho.powi(-m) + 1e-10 * cx::cabs(*b);
            worst = worst.max(d / allow);
            assert!(d <= allow, "{lab} eps^{m}: series {a:?} circle {b:?} allow {allow:e}");
        }
    }
    eprintln!("series vs circle n{n}: worst |d|/allow {worst:e}");
}

#[test]
fn maximal_boxes_series_route() {
    let s = check::scalar_box_check_with(A, 48, (1, 1000), Engine::Series).expect("boxes");
    let own: Vec<f64> = field(&s, "kernel_over_own_lead").iter().map(|x| x.parse().unwrap()).collect();
    let other: Vec<f64> = field(&s, "kernel_over_other_case_lead").iter().map(|x| x.parse().unwrap()).collect();
    let rel1: Vec<f64> = field(&s, "rel_eps-1").iter().map(|x| x.parse().unwrap()).collect();
    assert_eq!(own.len(), 12);
    for f in 0..4 {
        let (on, off, neg) = (3 * f, 3 * f + 1, 3 * f + 2);
        assert!((own[on] - 1.0).abs() < 1e-6 && (other[on] - 1.5).abs() < 1e-6);
        assert!((own[off] - 1.0).abs() < 1e-6 && (other[off] - 2.0 / 3.0).abs() < 1e-6);
        assert!(rel1[on] < 1e-6, "on-shell eps^-1 {}", rel1[on]);
        assert!(rel1[off] < 1e-2, "off-shell eps^-1 {}", rel1[off]);
        assert!(rel1[neg] < 1e-6, "box-level branch sensitivity appeared {}", rel1[neg]);
    }
}
