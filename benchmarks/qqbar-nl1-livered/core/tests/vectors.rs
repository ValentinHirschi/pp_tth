//! Five-vector import: round trips (both orientations, boosts, rotations, parity, changed events, near
//! threshold), rationalization and rounding reports, and refusals (off-shell, wrong mass, negative/zero energy,
//! threshold/planar, malformed text, bad options). Momenta come from the crate's own certified realization of
//! NL1v1 lines and are transformed in binary64 inside the tests; nothing is stored.
use qqlive_core::event;
use qqlive_core::fresh::{FreshSpec, fresh_line};
use qqlive_core::round::q_of;
use qqlive_core::util::*;
use qqlive_core::vectors::*;

const A: &str = include_str!("events/A.nl1");
const B: &str = include_str!("events/B.nl1");
const C: &str = include_str!("events/C.nl1");
const D: &str = include_str!("events/D.nl1");
const E: &str = include_str!("events/E.nl1");

type P5 = [[f64; 4]; 5];

/// near-threshold fresh events (threshold sqrt(s) = 2 mt + mH = 471.6 GeV), frozen geometry
fn near_threshold() -> Vec<String> {
    let specs = [
        FreshSpec { label: "T_sqrts480", sqrt_s_gev: 480, f3: 0.36666, f4: 0.36666, alpha: 0.8, phi: 1.2, orientation: 1, den: 1_000_000 },
        FreshSpec { label: "T_sqrts472", sqrt_s_gev: 472, f3: 0.36737, f4: 0.36737, alpha: 2.0, phi: -0.9, orientation: -1, den: 1_000_000_000 },
    ];
    specs.iter().map(|s| fresh_line(s).expect("near-threshold event physical")).collect()
}

fn all_events() -> Vec<String> {
    let mut v: Vec<String> = [A, B, C, D, E].iter().map(|s| s.to_string()).collect();
    v.push(A.replace(" 1\n", " -1\n"));
    v.extend(near_threshold());
    v
}

fn parse_p5(text: &str) -> P5 {
    let mut p = [[0f64; 4]; 5];
    for (i, l) in text.lines().skip(1).enumerate() {
        let t: Vec<&str> = l.split(' ').collect();
        for mu in 0..4 {
            p[i][mu] = t[mu + 1].parse().unwrap();
        }
    }
    p
}

fn fmt_p5(p: &P5) -> String {
    let mut s = String::from("NL1P5v1 binary64\n");
    for (i, leg) in LEGS.iter().enumerate() {
        s += &format!("{leg} {:?} {:?} {:?} {:?}\n", p[i][0], p[i][1], p[i][2], p[i][3]);
    }
    s
}

fn fmt_exact(p: &P5) -> String {
    let mut s = String::from("NL1P5v1 exact\n");
    for (i, leg) in LEGS.iter().enumerate() {
        let t: Vec<String> = (0..4).map(|mu| if p[i][mu] == 0.0 { "0".into() } else { rstr(&q_of(p[i][mu])) }).collect();
        s += &format!("{leg} {}\n", t.join(" "));
    }
    s
}

fn boost(p: &P5, b: [f64; 3]) -> P5 {
    let b2 = b[0] * b[0] + b[1] * b[1] + b[2] * b[2];
    let g = 1.0 / (1.0 - b2).sqrt();
    let mut q = [[0f64; 4]; 5];
    for i in 0..5 {
        let bp = b[0] * p[i][1] + b[1] * p[i][2] + b[2] * p[i][3];
        q[i][0] = g * (p[i][0] - bp);
        let f = (g - 1.0) * bp / b2 - g * p[i][0];
        for k in 0..3 {
            q[i][k + 1] = p[i][k + 1] + f * b[k];
        }
    }
    q
}

fn rotate(p: &P5, a: f64, b: f64, c: f64) -> P5 {
    let (sa, ca, sb, cb, sc, cc) = (a.sin(), a.cos(), b.sin(), b.cos(), c.sin(), c.cos());
    let r = [
        [ca * cb, ca * sb * sc - sa * cc, ca * sb * cc + sa * sc],
        [sa * cb, sa * sb * sc + ca * cc, sa * sb * cc - ca * sc],
        [-sb, cb * sc, cb * cc],
    ];
    let mut q = *p;
    for i in 0..5 {
        for k in 0..3 {
            q[i][k + 1] = (0..3).map(|j| r[k][j] * p[i][j + 1]).sum();
        }
    }
    q
}

fn parity(p: &P5) -> P5 {
    let mut q = *p;
    for v in q.iter_mut() {
        for k in 1..4 {
            v[k] = -v[k];
        }
    }
    q
}

/// |a_k - b_k| <= rel * s_b for all five invariants
fn assert_close(a: &event::Nl1Event, b: &event::Nl1Event, rel: (i64, i64)) {
    let tol = &rq(rel.0, rel.1) * b.s();
    for k in 0..5 {
        assert!((&a.vars[k] - &b.vars[k]).abs() <= tol, "invariant {k} differs beyond tolerance");
    }
}

fn import(text: &str) -> Result<VectorEvent, String> {
    from_vectors(text, &VectorOptions::default())
}

#[test]
fn vector_roundtrip_identity_both_orientations() {
    let mut shas = std::collections::BTreeSet::new();
    for line in all_events() {
        let ev = event::parse_line(&line).unwrap();
        let text = to_vectors(&line).unwrap();
        let r = import(&text).unwrap();
        assert_eq!(r.orientation, ev.orientation);
        assert_close(&r.event, &ev, (1, 1_000_000_000_000));
        assert!(r.max_residual <= rq(1, 1_000_000_000_000));
        assert_ne!(r.line, line, "binary64 import must not snap onto the source line");
        assert_eq!(r.report["binary64_rationalization"]["applied"], true);
        assert_eq!(r.report["realization"]["orientation_certified"], true);
        assert!(shas.insert(r.event.sha256.clone()), "changed events must give distinct lines");
        // the exact rationals of the binary64 values, written as NUM/DEN in exact mode, give the same line
        let ex = import(&fmt_exact(&parse_p5(&text))).unwrap();
        assert_eq!(ex.line, r.line);
        assert_eq!(ex.report["source"], "exact");
        // library JSON entry agrees with the typed one
        let j: serde_json::Value = serde_json::from_str(&qqlive_core::from_vectors(&text).unwrap()).unwrap();
        assert_eq!(j["event_line"].as_str().unwrap(), r.line.trim_end_matches('\n'));
    }
}

#[test]
fn vector_roundtrip_boosts_rotations_parity() {
    let boosts = [[0.0, 0.0, 0.3], [0.5, -0.4, 0.2], [0.05, 0.6, -0.75], [0.0, 0.0, -0.995]];
    let rots = [(0.3, -1.1, 2.0), (2.9, 0.4, -0.7)];
    for line in all_events() {
        let ev = event::parse_line(&line).unwrap();
        let p = parse_p5(&to_vectors(&line).unwrap());
        for b in boosts {
            for (x, y, z) in rots {
                let q = boost(&rotate(&p, x, y, z), b);
                let r = import(&fmt_p5(&q)).unwrap();
                assert_eq!(r.orientation, ev.orientation);
                assert_close(&r.event, &ev, (1, 100_000_000_000));
                let rp = import(&fmt_p5(&parity(&q))).unwrap();
                assert_eq!(rp.orientation, -ev.orientation, "parity flips the orientation");
                assert_close(&rp.event, &ev, (1, 100_000_000_000));
                for k in 0..5 {
                    assert_eq!(rp.event.vars[k], r.event.vars[k], "parity leaves the invariants unchanged");
                }
            }
        }
    }
}

#[test]
fn vector_denominator_rounding_and_tolerance() {
    let text = to_vectors(C).unwrap();
    let opts = |den: &str, tol: &str| VectorOptions {
        tol: VectorOptions::parse_tol(tol).unwrap(),
        denominator: Some(VectorOptions::parse_denominator(den).unwrap()),
    };
    // a coarse grid moves the invariants by ~1e-8 of s: refused at the default tolerance, reported when allowed
    let e = from_vectors(&text, &VectorOptions { denominator: Some(VectorOptions::parse_denominator("1000000").unwrap()), ..Default::default() }).unwrap_err();
    assert!(e.contains("residual too large"), "{e}");
    let r = from_vectors(&text, &opts("1000000", "1e-6")).unwrap();
    for t in r.line.trim_end().split(' ').skip(1).take(5) {
        let d: u64 = t.split('/').nth(1).unwrap().parse().unwrap();
        assert_eq!(1_000_000 % d, 0);
    }
    assert_eq!(r.report["denominator_rounding"]["denominator"], "1000000");
    assert!(r.report["denominator_rounding"]["shifts"]["t13"]["shift_mt2"].is_string());
    // nearest rounding: every shift is at most half a grid unit (negative invariants included)
    let unrounded = from_vectors(&text, &VectorOptions::default()).unwrap();
    for k in 0..5 {
        assert!((&r.event.vars[k] - &unrounded.event.vars[k]).abs() <= rq(1, 2_000_000), "invariant {k}: shift > 1/(2N)");
    }
    // C's four t-invariants lie on this grid (its s = 10^8/3003289 does not); its binary64 momenta are ~1e-16
    // off, so explicit grid rounding returns C's t-invariants and orientation, while s moves to the grid
    let toks = |l: &str| l.trim_end().split(' ').map(String::from).collect::<Vec<_>>();
    assert_eq!(toks(&r.line)[2..], toks(C)[2..]);
    assert_ne!(toks(&r.line)[1], toks(C)[1]);
    for (y, f) in [(rq(-7, 2), -4), (rq(-3, 1), -3), (rq(7, 2), 3), (rq(-1, 3), -1), (rz(), 0)] {
        assert_eq!(floor_exact(&y).to_string(), f.to_string());
    }
    // a fine grid stays within the default tolerance
    let f = from_vectors(&text, &opts("1000000000000000", "1e-10")).unwrap();
    assert_eq!(f.orientation, -1);
}

#[test]
fn vector_binary64_rationalization_reported() {
    let p = parse_p5(&to_vectors(A).unwrap());
    let mut s = String::from("NL1P5v1 binary64\n");
    for (i, leg) in LEGS.iter().enumerate() {
        s += &format!("{leg} {:.6} {:.6} {:.6} {:.6}\n", p[i][0], p[i][1], p[i][2], p[i][3]);
    }
    // 1e-6 GeV truncation: residual ~1e-9 > default tolerance
    assert!(import(&s).unwrap_err().contains("residual too large"));
    let loose = VectorOptions { tol: VectorOptions::parse_tol("1e-6").unwrap(), denominator: None };
    let b = from_vectors(&s, &loose).unwrap();
    assert!(b.report["binary64_rationalization"]["tokens_not_exactly_representable"].as_u64().unwrap() > 0);
    assert_ne!(b.report["binary64_rationalization"]["max_rel_shift_upper"], "0");
    let x = from_vectors(&s.replace("binary64", "exact"), &loose).unwrap();
    assert_eq!(x.report["binary64_rationalization"]["tokens_not_exactly_representable"], 0);
    assert_ne!(x.line, b.line, "exact decimals and their binary64 values are different inputs");
    assert_eq!(x.orientation, b.orientation);
}

#[test]
fn vector_physics_refusals() {
    let p = parse_p5(&to_vectors(D).unwrap());
    let with = |f: &dyn Fn(&mut P5)| {
        let mut q = p;
        f(&mut q);
        fmt_p5(&q)
    };
    // small rounding-level perturbation is accepted and shows up in the mass shifts
    let ok = import(&with(&|q| q[2][0] *= 1.0 + 1e-14)).unwrap();
    assert!(ok.report["mass_shifts"]["t"]["p2_minus_m2_GeV2"].is_string());
    let cases: Vec<(String, &str)> = vec![
        (with(&|q| q[2][0] *= 1.0 + 1e-7), "residual too large"),                   // off-shell top
        (with(&|q| q[4][0] = (q[4][0] * q[4][0] + 0.25 * 125.0).sqrt()), "residual too large"), // mH^2 + 31.25
        (with(&|q| q[3][1] += 1e-6), "residual too large"),                         // non-conserving
        (with(&|q| q[0][0] = -q[0][0]), "non-positive energy"),                     // negative incoming energy
        (with(&|q| { for k in 0..4 { q[4][k] = -q[4][k]; } }), "non-positive energy"), // negative outgoing energy
        (with(&|q| q[1][0] = 0.0), "non-positive energy"),
        (with(&|q| { for v in q.iter_mut() { v[2] = 0.0; } }), ""),                  // flattened to a plane
    ];
    for (t, want) in cases {
        let e = import(&t).unwrap_err();
        assert!(e.contains(want), "{e}");
    }
    // exact threshold configuration: on-shell and conserving but planar -> orientation ambiguous
    let thr = "NL1P5v1 exact\nq 1179/5 0 0 1179/5\nqbar 1179/5 0 0 -1179/5\nt 1733/10 0 0 0\ntbar 1733/10 0 0 0\nH 125 0 0 0\n";
    let e = import(thr).unwrap_err();
    assert!(e.contains("orientation ambiguous"), "{e}");
    // below threshold: beams too soft for the fixed masses
    let below = thr.replace("1179/5", "235");
    assert!(import(&below).unwrap_err().contains("residual too large"));
}

#[test]
fn vector_text_and_option_refusals() {
    let good = to_vectors(B).unwrap();
    assert!(import(&good).is_ok());
    let lines: Vec<&str> = good.lines().collect();
    let join = |v: &[&str]| v.join("\n") + "\n";
    let q_line = lines[1].to_string();
    let swapped = join(&[lines[0], lines[2], lines[1], lines[3], lines[4], lines[5]]);
    let dup = join(&[lines[0], lines[1], lines[1], lines[3], lines[4], lines[5]]);
    let first_tok = q_line.split(' ').nth(1).unwrap().to_string();
    let sub = |tok: &str| good.replacen(&first_tok, tok, 1);
    let bad: Vec<String> = vec![
        good.trim_end().to_string(),                    // no final LF
        good.replace('\n', "\r\n"),                     // CR
        good.replacen(' ', "\t", 1),                    // TAB
        good.replacen(' ', "  ", 2),                    // double space
        format!("{good}\n"),                            // trailing blank line
        format!("{good}q 1 0 0 1\n"),                   // extra line
        join(&lines[..5]),                              // missing H
        good.replacen("NL1P5v1", "NL1P5v2", 1),
        good.replacen("binary64", "float", 1),
        swapped,
        dup,                                            // duplicate leg
        sub("1e400"),
        sub("1e-400"),
        sub("1e-310"),                                  // subnormal
        sub("1e331"),                                   // exponent bound
        sub("inf"),
        sub("NaN"),
        sub("0x1p3"),
        sub("+1.0"),
        sub("1."),
        sub(".5"),
        sub("12345678901234567890123456789012345678901"), // 41 digits
        sub("1/3"),                                     // rational in binary64 mode
        sub("2/6").replacen("binary64", "exact", 1),    // unreduced rational
        good.replacen("q ", "Q ", 1),
        format!("{good}{}", "x".repeat(5000)),          // oversize
        good.replacen("q", "q\u{e9}", 1),               // non-ASCII
    ];
    for (i, b) in bad.iter().enumerate() {
        assert!(import(b).is_err(), "bad input #{i} accepted");
    }
    for t in ["0", "1e-31", "1e-5", "-1e-10", "1e-10 ", "abc"] {
        assert!(VectorOptions::parse_tol(t).is_err(), "tol {t:?} accepted");
    }
    for d in ["0", "01", "-5", "1e6", "1000000000000000000000000000001", ""] {
        assert!(VectorOptions::parse_denominator(d).is_err(), "denominator {d:?} accepted");
    }
}
