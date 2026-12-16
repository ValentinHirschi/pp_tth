//! Regressions added after review: the component rounding bound at asymmetric binary64 bins, realization of
//! physical events with tiny components (proof bounds beyond the 200-digit event grammar), graceful refusal
//! outside the normal binary64 range, vector orientation for such events, callback order and error reporting,
//! and equality of the bundled fresh events with their frozen construction. Callbacks are the test fixtures of
//! tests/common (hash-derived decimals, not physics). No stored values.
mod common;
use common::*;
use numerica::domains::integer::Integer;
use numerica::domains::rational::Rational;
use qqlive_core::event;
use qqlive_core::fresh::{FRESH, fresh_line};
use qqlive_core::groups::{self, GroupCallbacks, GroupStatus};
use qqlive_core::radical::{Rad, certified_bin, certified_f64};
use qqlive_core::realize;
use qqlive_core::round::{Mode, q_of};
use qqlive_core::util::*;
use qqlive_core::vectors::{VectorOptions, from_vectors, to_vectors};
use std::sync::Mutex;

const A: &str = include_str!("events/A.nl1");
const C: &str = include_str!("events/C.nl1");
const D: &str = include_str!("events/D.nl1");
const E: &str = include_str!("events/E.nl1");

fn pow2(k: i64) -> Rational {
    let p = Rational::from(Integer::new(2).pow(k.unsigned_abs()));
    if k >= 0 { p } else { &ri(1) / &p }
}

fn rel(f: f64, x: &Rational) -> Rational {
    (&q_of(f) - x).abs() / &x.abs()
}

/// the bound of the previous revision: half the bin width over the smaller edge magnitude
fn old_bound(lo: &Rational, hi: &Rational) -> Rational {
    let half = &(hi - lo) * &rq(1, 2);
    let mn = if lo.abs() < hi.abs() { lo.abs() } else { hi.abs() };
    &half / &mn
}

#[test]
fn rel_err_bound_asymmetric_bins_ties_both_signs() {
    let one = ri(1);
    for k in [-1021i64, -60, -1, 0, 1, 2, 60, 1023] {
        let p = pow2(k);
        for sg in [1i64, -1] {
            let s = ri(sg);
            // (x, expected f as a multiple of 2^k, expected kind)
            let cases: Vec<(Rational, Rational, &str)> = vec![
                // exactly a power of two
                (&s * &p, &s * &p, "strict_interior"),
                // upper tie of the power of two (wide side): goes to the even power of two
                (&(&s * &p) * &(&one + &pow2(-53)), &s * &p, "tie_to_even"),
                // lower tie of the power of two (narrow side, adjacent binade): also goes to the power of two
                (&(&s * &p) * &(&one - &pow2(-54)), &s * &p, "tie_to_even"),
                // interior points on both sides close to the ties
                (&(&s * &p) * &(&one + &(&pow2(-53) * &rq(999, 1000))), &s * &p, "strict_interior"),
                (&(&s * &p) * &(&one - &(&pow2(-54) * &rq(999, 1000))), &s * &p, "strict_interior"),
                // top of the adjacent lower binade: symmetric bin of 2^k (1 - 2^-53)
                (&(&s * &p) * &(&one - &pow2(-53)), &(&s * &p) * &(&one - &pow2(-53)), "strict_interior"),
                // tie inside a binade between odd 1+2^-52 and even 1+2^-51: goes up to the even one
                (&(&s * &p) * &(&(&one + &pow2(-52)) + &pow2(-53)), &(&s * &p) * &(&one + &pow2(-51)), "tie_to_even"),
            ];
            for (x, want_f, want_kind) in cases {
                let pr = certified_bin(&Rad::rat(x.clone()), Mode::NearestEven).unwrap();
                assert_eq!(q_of(pr.f), want_f, "k={k} sg={sg}");
                assert_eq!(pr.kind, want_kind, "k={k} sg={sg}");
                assert!(pr.lo < pr.hi);
                let b = pr.rel_err_bound().unwrap();
                // sound for x and for both closed bin edges
                assert!(rel(pr.f, &x) <= b, "k={k} sg={sg}: bound below actual error");
                assert!(rel(pr.f, &pr.lo) <= b && rel(pr.f, &pr.hi) <= b);
                // equals max side / min edge magnitude
                let fq = q_of(pr.f);
                let (dl, dh) = ((&fq - &pr.lo).abs(), (&pr.hi - &fq).abs());
                let num = if dl > dh { dl } else { dh };
                let den = if pr.lo.abs() < pr.hi.abs() { pr.lo.abs() } else { pr.hi.abs() };
                assert_eq!(b, &num / &den);
                assert!(b <= pow2(-52));
                // the JSON form keeps the same strings, from the same typed rationals
                let (f2, j) = certified_f64(&Rad::rat(x.clone()), Mode::NearestEven).unwrap();
                assert_eq!(f2.to_bits(), pr.f.to_bits());
                assert_eq!(j["lo"].as_str().unwrap(), rstr(&pr.lo));
                assert_eq!(j["hi"].as_str().unwrap(), rstr(&pr.hi));
                assert_eq!(j["kind"].as_str().unwrap(), pr.kind);
                // the wide-side tie at a power of two is where the previous half-width bound failed
                if want_kind == "tie_to_even" && want_f.abs() == p && x.abs() > p {
                    assert!(old_bound(&pr.lo, &pr.hi) < rel(pr.f, &x), "previous bound should fail here (k={k})");
                }
            }
        }
    }
    // exact zero: +0, no relative bound
    let z = certified_bin(&Rad::rat(rz()), Mode::NearestEven).unwrap();
    assert_eq!(z.f.to_bits(), 0);
    assert_eq!(z.kind, "exact_zero");
    assert!(z.rel_err_bound().is_none());
    // irrational component (c sqrt r): bound is sound against the exact square comparison
    for (c, r) in [(rq(3, 7), ri(2)), (rq(-5, 3), rq(11, 13)), (ri(1), ri(4))] {
        let x = Rad { c: c.clone(), r: r.clone() };
        let pr = certified_bin(&x, Mode::NearestEven).unwrap();
        assert!(x.cmp_rat(&pr.lo) != std::cmp::Ordering::Less && x.cmp_rat(&pr.hi) != std::cmp::Ordering::Greater);
        assert!(pr.rel_err_bound().unwrap() <= pow2(-52));
    }
}

fn p10(e: u64) -> Rational {
    Rational::from(Integer::new(10).pow(e))
}

fn line(v: [Rational; 5], o: i32) -> String {
    event::Nl1Event::line_of(&v, o)
}

/// A224 family: s = 16, every transfer -5 except t23 = -5 + 10^-190 (strictly physical), given orientation
fn a224_line(o: i32) -> String {
    let t23 = &ri(-5) + &(&ri(1) / &p10(190));
    line([ri(16), ri(-5), ri(-5), t23, ri(-5)], o)
}

/// tiny z4: the A224 base with t14 = -5 + 10^-190 (z4 is proportional to t14 - t24)
fn a224_z4_line(o: i32) -> String {
    let t14 = &ri(-5) + &(&ri(1) / &p10(190));
    line([ri(16), ri(-5), t14, ri(-5), ri(-5)], o)
}

/// FF review probe n01: A with t13 = t23 + 10^-190 (tiny z3; physical)
fn ff_tiny_lines() -> Vec<String> {
    let a = event::parse_line(A).unwrap().vars;
    let mut n01 = a.clone();
    n01[1] = &a[3] + &(&ri(1) / &p10(190));
    vec![line(n01, 1)]
}

/// FF review probe n02: A with t14 = t24 + 10^-190; not physical (positive Gram determinant)
fn ff_n02_line() -> String {
    let a = event::parse_line(A).unwrap().vars;
    let mut n02 = a.clone();
    n02[2] = &a[4] + &(&ri(1) / &p10(190));
    line(n02, 1)
}

/// out of the normal range: t13 - t23 = 1/(D (D+1)) with D = 10^199 (200-digit tokens), |z3| about 1e-398 GeV
fn underflow_line(o: i32) -> String {
    let d = p10(199);
    let t13 = &ri(-5) + &(&ri(1) / &d);
    let t23 = &ri(-5) + &(&ri(1) / &(&d + &ri(1)));
    line([ri(16), t13, ri(-5), t23, ri(-5)], o)
}

#[test]
fn tiny_component_events_realize_without_reparse() {
    let mut lines: Vec<String> = vec![a224_line(1), a224_line(-1), a224_z4_line(1), a224_z4_line(-1)];
    lines.extend(ff_tiny_lines());
    for (n, l) in lines.iter().enumerate() {
        let ev = event::parse_line(l).unwrap();
        let m = qqlive_core::radical::exact_momenta(&ev).unwrap();
        // the intended component is tiny and nonzero: z3 (and z5) for the t23/t13 cases, z4 (and z5) for t14
        let tiny_leg = if n == 2 || n == 3 { 3 } else { 2 };
        assert!(m.p[tiny_leg][3].sign() != 0);
        ev.check_physical().unwrap();
        let r = realize::realize(&ev).unwrap();
        assert_eq!(r.det_sign_rounded, ev.orientation);
        assert!(r.max_component_rel_err <= pow2(-52));
        // tiny but in range: some component below 1e-180 GeV and nonzero
        let tiny = r.p64.iter().flatten().any(|f| *f != 0.0 && f.abs() < 1e-180);
        assert!(tiny, "expected a tiny nonzero component");
        assert!(r.p64[tiny_leg][3] != 0.0 && r.p64[tiny_leg][3].abs() < 1e-180);
        // the proof bounds of that component do not fit the 200-digit event grammar
        let mut over = 0;
        for leg in &m.p {
            for x in leg {
                if x.sign() != 0 {
                    let pr = certified_bin(x, Mode::NearestEven).unwrap();
                    assert!(pr.rel_err_bound().unwrap() <= r.max_component_rel_err);
                    if parse_reduced_rat(&rstr(&pr.lo)).is_err() {
                        over += 1;
                    }
                }
            }
        }
        assert!(over > 0, "regression input must exceed the grammar bound");
        // library and JSON entries succeed (previously a panic)
        let j: serde_json::Value = serde_json::from_str(&qqlive_core::evaluate(l).unwrap()).unwrap();
        assert_eq!(j["binary64"]["rounded_momenta_exact_checks"]["orientation_certified"], true);
        assert_eq!(qqlive_core::evaluate(l).unwrap(), qqlive_core::evaluate(l).unwrap());
        // the group entry runs its callbacks on these events
        let g = groups::evaluate_groups(l, &fixture_callbacks()).unwrap();
        assert_eq!(g.status, GroupStatus::CompleteUnauthenticated);
        assert_eq!(g.packets.len(), 8);
    }
    // the orientation flip only changes y
    let (rp, rm) = (realize::realize(&event::parse_line(&lines[0]).unwrap()).unwrap(), realize::realize(&event::parse_line(&lines[1]).unwrap()).unwrap());
    for i in 0..5 {
        for mu in 0..4 {
            if mu == 2 { assert_eq!(rp.p64[i][mu], -rm.p64[i][mu]) } else { assert_eq!(rp.p64[i][mu].to_bits(), rm.p64[i][mu].to_bits()) }
        }
    }
}

fn must_not_run(_: &str) -> Result<String, String> {
    panic!("callbacks must not run outside the realization range")
}

#[test]
fn outside_normal_range_is_an_error_not_a_panic() {
    // the n02 probe is refused as unphysical at intake (no panic)
    let l = ff_n02_line();
    assert!(event::parse_line(&l).err().unwrap().contains("unphysical"));
    assert!(qqlive_core::evaluate(&l).err().unwrap().contains("unphysical"));
    for o in [1, -1] {
        let l = underflow_line(o);
        let ev = event::parse_line(&l).unwrap();
        ev.check_physical().unwrap();
        let e = realize::realize(&ev).err().expect("must be refused");
        assert!(e.contains("normal binary64 range"), "{e}");
        assert!(qqlive_core::evaluate(&l).is_err());
        assert!(to_vectors(&l).is_err());
        let cb = GroupCallbacks { q36_mixed8: must_not_run, ..fixture_callbacks() };
        let e = groups::evaluate_groups(&l, &cb).err().unwrap();
        assert!(e.contains("normal binary64 range"), "{e}");
    }
}

fn negate(tok: &str) -> String {
    if let Some(t) = tok.strip_prefix('-') {
        t.to_string()
    } else if tok.parse::<f64>().unwrap() == 0.0 {
        tok.to_string()
    } else {
        format!("-{tok}")
    }
}

/// spatial parity on the five-vector text: negate x, y, z
fn parity_text(t: &str) -> String {
    let mut out = String::new();
    for (i, l) in t.lines().enumerate() {
        if i == 0 {
            out += l;
        } else {
            let w: Vec<&str> = l.split(' ').collect();
            out += &format!("{} {} {} {} {}", w[0], w[1], negate(w[2]), negate(w[3]), negate(w[4]));
        }
        out.push('\n');
    }
    out
}

#[test]
fn vector_orientation_including_tiny_events() {
    let grid = VectorOptions { denominator: Some(Integer::new(10).pow(30)), ..VectorOptions::default() };
    let mut lines: Vec<String> = [A, C, D, E].iter().map(|s| s.to_string()).collect();
    lines.push(A.replace(" 1\n", " -1\n"));
    lines.extend([a224_line(1), a224_line(-1), a224_z4_line(1), a224_z4_line(-1)]);
    lines.extend(ff_tiny_lines());
    for l in &lines {
        let ev = event::parse_line(l).unwrap();
        let text = to_vectors(l).unwrap();
        // default options: either a valid import with the same orientation, or a clean error (never a panic)
        if let Ok(r) = from_vectors(&text, &VectorOptions::default()) {
            assert_eq!(r.orientation, ev.orientation);
            let rp = from_vectors(&parity_text(&text), &VectorOptions::default()).unwrap();
            assert_eq!(rp.orientation, -ev.orientation);
        }
        // reported grid rounding always yields a line; orientation kept, parity flips it
        let r = from_vectors(&text, &grid).unwrap();
        assert_eq!(r.orientation, ev.orientation);
        assert_eq!(r.report["realization"]["orientation_certified"], true);
        let rp = from_vectors(&parity_text(&text), &grid).unwrap();
        assert_eq!(rp.orientation, -ev.orientation);
        for k in 0..5 {
            assert_eq!(rp.event.vars[k], r.event.vars[k]);
        }
    }
}

static ORDER: Mutex<Vec<&'static str>> = Mutex::new(Vec::new());

fn log(n: &'static str) {
    ORDER.lock().unwrap().push(n);
}
fn r_q36(l: &str) -> Result<String, String> {
    log("q36_mixed8");
    fx_q36_mixed8(l)
}
fn r_top(l: &str) -> Result<String, String> {
    log("topline8_topside6");
    fx_topline8_topside6(l)
}
fn r_q11(l: &str) -> Result<String, String> {
    log("q11");
    fx_q11(l)
}
fn r_tri(l: &str) -> Result<String, String> {
    log("triangle6");
    fx_triangle6(l)
}
fn r_penta(l: &str) -> Result<String, String> {
    log("penta4");
    fx_penta4(l)
}
fn r_cross(l: &str) -> Result<String, String> {
    log("crossline8");
    fx_crossline8(l)
}
fn r_q11_fail(_: &str) -> Result<String, String> {
    log("q11");
    Err("producer refused".into())
}
fn r_tri_bad_role(l: &str) -> Result<String, String> {
    log("triangle6");
    fx_penta4(l)
}

fn recording() -> GroupCallbacks {
    GroupCallbacks { q36_mixed8: r_q36, topline8_topside6: r_top, q11: r_q11, triangle6: r_tri, penta4: r_penta, crossline8: r_cross }
}

fn take() -> Vec<&'static str> {
    std::mem::take(&mut *ORDER.lock().unwrap())
}

#[test]
fn callback_order_and_errors() {
    let slots = ["q36_mixed8", "topline8_topside6", "q11", "triangle6", "penta4", "crossline8"];
    take();
    let r = groups::evaluate_groups(A, &recording()).unwrap();
    assert_eq!(take(), slots, "each callback once, in slot order");
    let roles: Vec<&str> = r.packets.iter().map(|p| p.role.as_str()).collect();
    assert_eq!(roles, ["q36", "mixed8", "topline8", "topside6", "q11", "triangle6", "penta4", "crossline8"]);
    // a failing callback stops the run; later callbacks are not called; the error names the slot and keeps the text
    let e = groups::evaluate_groups(A, &GroupCallbacks { q11: r_q11_fail, ..recording() }).err().unwrap();
    assert_eq!(take(), slots[..3]);
    assert!(e.starts_with("group q11: callback failed: ") && e.ends_with("producer refused"), "{e}");
    // a wrong role is attributed to the slot and line
    let e = groups::evaluate_groups(A, &GroupCallbacks { triangle6: r_tri_bad_role, ..recording() }).err().unwrap();
    assert_eq!(take(), slots[..4]);
    assert!(e.starts_with("group triangle6 line 1: role/order mismatch"), "{e}");
    // same function pointer in two slots: refused before any call, reworded as a best-effort check
    let e = groups::evaluate_groups(A, &GroupCallbacks { penta4: r_q11, ..recording() }).err().unwrap();
    assert!(take().is_empty());
    assert!(e.contains("same function") && e.contains("best-effort") && e.contains("q11") && e.contains("penta4"), "{e}");
    // invalid event: refused before any call
    assert!(groups::evaluate_groups("NL1v1 1/1 -5/1 -5/1 -5/1 -5/1 1\n", &recording()).is_err());
    assert!(take().is_empty());
}

#[test]
fn bundled_fresh_events_equal_frozen_construction() {
    for (sp, file) in FRESH.iter().zip([C, D, E]) {
        assert_eq!(fresh_line(sp).unwrap(), file, "{}", sp.label);
    }
}

#[test]
fn sum_status_is_labelled_as_claims() {
    let set: Vec<String> = ["q36", "mixed8", "topline8", "topside6", "q11", "triangle6", "penta4", "crossline8"]
        .iter()
        .map(|r| fixture_packet(A, r, qqlive_core::packet::Status::Validated, &[], false, FIXTURE_METHOD))
        .collect();
    let refs: Vec<&str> = set.iter().map(|s| s.as_str()).collect();
    let j: serde_json::Value = serde_json::from_str(&qqlive_core::sum(A, &refs).unwrap()).unwrap();
    assert_eq!(j["status"], "complete_validated_by_payload_claims");
    assert!(j["validation"].as_str().unwrap().starts_with("none"));
    assert!(j["provenance"].as_str().unwrap().starts_with("UNTRUSTED"));
}
