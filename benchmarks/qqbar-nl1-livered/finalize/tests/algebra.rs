//! Full algebra on LABELLED SYNTHETIC fixtures (synthetic qqlive-lower/1 records with exactly derived T entries,
//! hash-derived or constructed packets covering all 87 contract IDs). The lower is supplied by a fixture callback
//! that builds the record for exactly the line it receives. No physical result is claimed.
mod common;
use common::*;
use qqlive_core::packet::Status;
use qqlive_finalize::assemble::Closure;
use qqlive_finalize::{Finalized, finalize_fresh};
use serde_json::{Value, json};

fn zero() -> Q {
    Q::new(0, 1)
}
fn v(r: &qqlive_finalize::q::R) -> Q {
    r.v.clone().unwrap()
}
fn run(e: &str, lo: &Value, ps: &[String]) -> Finalized {
    let l = line(e);
    let t = to_text(lo);
    finalize_fresh(&l, &refs(ps), &|x| if x == l { Ok(t.clone()) } else { Err("TEST FIXTURE: other event".into()) }).unwrap()
}
fn lq(lo: &Value, path: &[&str], k: usize, i: usize) -> Q {
    let mut x = lo;
    for p in path {
        x = &x[*p];
    }
    q(x[k][i].as_str().unwrap())
}

#[test]
fn g01_pole_closure_identity_exact() {
    for e in EVENTS {
        let lo = synthetic_lower(&line(e));
        let ps = packets_with_total(&line(e), &t_total_target(&lo), None);
        let f = run(e, &lo, &ps);
        assert_eq!(f.status, "complete_diagnostic", "{e}");
        for k in 0..4 {
            for c in [&f.residual[k].re, &f.residual[k].im, &f.h[k].re, &f.h[k].im, &f.route_difference[k].re, &f.route_difference[k].im] {
                assert_eq!(v(c), zero(), "{e} order {k}: exact pole closure");
            }
            assert!(f.closure.iter().filter(|(kk, _, _)| *kk == k).all(|(_, _, c)| *c == Closure::Within));
        }
        // arbitrary packets: H poles minus bare residuals is exactly zero (both routes agree identically)
        let ps = hash_packets(&line(e));
        let g = run(e, &lo, &ps);
        for k in 0..4 {
            assert_eq!(v(&g.route_difference[k].re), zero());
            assert_eq!(v(&g.route_difference[k].im), zero());
            assert_eq!(v(&g.h[k].re), v(&g.residual[k].re));
        }
    }
}

#[test]
fn g02_hard_includes_cross_exactly_once() {
    let e = "A";
    let lo = synthetic_lower(&line(e));
    let ps = hash_packets(&line(e));
    let f = run(e, &lo, &ps);
    let cr = q(lo["hard_cross_finite"]["value"][0].as_str().unwrap());
    let want = &(&(&(&v(&f.bare[4].re) + &lq(&lo, &["uv_addition", "n_l"], 4, 0)) + &lq(&lo, &["uv_addition", "n_l_n_h"], 4, 0))
        - &lq(&lo, &["bn_ir", "values"], 4, 0))
        + &cr;
    assert_eq!(v(&f.hard), want);
    assert_eq!(&v(&f.hard) - &v(&f.h[4].re), cr);
    // doubling the cross in the record moves the hard result by exactly one cross
    let mut l2 = lo.clone();
    l2["hard_cross_finite"]["value"][0] = json!(d(&(&cr + &cr)));
    let g = run(e, &l2, &ps);
    assert_eq!(&v(&g.hard) - &v(&f.hard), cr);
    // H finite does not contain the cross
    assert_eq!(v(&g.h[4].re), v(&f.h[4].re));
    // error: Re H err + cross err
    let ce = q(lo["hard_cross_finite"]["value"][1].as_str().unwrap());
    assert_eq!(f.hard.e.clone().unwrap(), &f.h[4].re.e.clone().unwrap() + &ce);
}

#[test]
fn g03_laurent_dv_identities() {
    let e = "C";
    let lo = synthetic_lower(&line(e));
    let f = run(e, &lo, &hash_packets(&line(e)));
    for k in 0..5 {
        let sb = lq(&lo, &["one_loop_square_n_l1", "bare"], k, 0);
        let sr = lq(&lo, &["one_loop_square_n_l1", "uv_renormalized"], k, 0);
        assert_eq!(v(&f.dv_bare[k]), &v(&f.bare[k].re) + &sb);
        assert_eq!(v(&f.dv_ren[k]), &v(&f.renormalized[k].re) + &sr);
        let uv = &lq(&lo, &["uv_addition", "n_l"], k, 0) + &lq(&lo, &["uv_addition", "n_l_n_h"], k, 0);
        assert_eq!(&v(&f.dv_ren[k]) - &v(&f.dv_bare[k]), &(&uv + &sr) - &sb);
    }
}

#[test]
fn g04_n_h_terms_exactly_once() {
    let e = "B";
    let l = line(e);
    let lo = synthetic_lower(&line(e));
    let ps = hash_packets(&l);
    let f = run(e, &lo, &ps);
    let m8 = hash_coeffs(&esha(&l), "mixed8");
    for k in 0..5 {
        assert_eq!(v(&f.bare_h[k].re), q(m8[k][0].as_ref().unwrap()));
        assert_eq!(&v(&f.bare_l[k].re) + &v(&f.bare_h[k].re), v(&f.bare[k].re));
        let uv = &lq(&lo, &["uv_addition", "n_l"], k, 1) + &lq(&lo, &["uv_addition", "n_l_n_h"], k, 1);
        assert_eq!(&v(&f.renormalized[k].im) - &v(&f.bare[k].im), uv, "each UV piece exactly once");
    }
    // per-monomial residuals: mixed8 against T_l_n_h, the rest against T_l, and they add up
    for k in 0..4 {
        assert_eq!(&v(&f.residual_l[k].re) + &v(&f.residual_h[k].re), v(&f.residual[k].re));
        assert_eq!(v(&f.residual_h[k].re), &v(&f.bare_h[k].re) - &lq(&lo, &["bare_pole_prediction", "T_l_n_h"], k, 0));
    }
    // moving mixed8 content into another role keeps the total but changes the monomial split
    let mut c = hash_coeffs(&esha(&l), "q11");
    for k in 0..5 {
        for p in 0..2 {
            let s = &q(c[k][p].as_ref().unwrap()) + &q(m8[k][p].as_ref().unwrap());
            c[k][p] = Some(d(&s));
        }
    }
    let zero_m8: Coeffs = std::array::from_fn(|_| [Some("0".into()), Some("0".into()), Some("1e-30".into()), Some("1e-30".into())]);
    let mut ps2 = ps.clone();
    ps2[1] = packet(&l, "mixed8", &zero_m8, Status::Diagnostic);
    ps2[3] = packet(&l, "q11", &c, Status::Diagnostic);
    let g = run(e, &lo, &ps2);
    for k in 0..4 {
        assert_eq!(v(&g.residual[k].re), v(&f.residual[k].re));
        assert_ne!(v(&g.residual_h[k].re), v(&f.residual_h[k].re));
    }
}

#[test]
fn g05_error_propagation_linear_and_null() {
    let e = "C";
    let l = line(e);
    let lo = synthetic_lower(&line(e));
    let ps = hash_packets(&l);
    let f = run(e, &lo, &ps);
    let sha = esha(&l);
    for k in 0..5 {
        for p in 0..2 {
            let mut s = zero();
            for r in ROLES {
                s = &s + &q(hash_coeffs(&sha, r)[k][p + 2].as_ref().unwrap());
            }
            let eb = if p == 0 { &f.bare[k].re } else { &f.bare[k].im };
            assert_eq!(eb.e.clone().unwrap(), s, "bare err {k} {p}");
            let er = if p == 0 { &f.renormalized[k].re } else { &f.renormalized[k].im };
            let want = &(&s + &lq(&lo, &["uv_addition", "n_l"], k, p + 2)) + &lq(&lo, &["uv_addition", "n_l_n_h"], k, p + 2);
            assert_eq!(er.e.clone().unwrap(), want, "ren err {k} {p} (Re and Im separate)");
        }
    }
    // one unavailable packet uncertainty: values stay, that error becomes unavailable (never zero), others stay
    let mut c = hash_coeffs(&sha, "penta4");
    c[2][3] = None;
    let mut ps2 = ps.clone();
    ps2[2] = packet(&l, "penta4", &c, Status::Diagnostic);
    let g = run(e, &lo, &ps2);
    assert!(g.bare[2].im.v.is_some() && g.bare[2].im.e.is_none());
    assert!(g.bare[2].im.emiss.iter().any(|s| s.contains("packet:penta4:eps^-2:err_im")));
    assert_eq!(g.bare[2].re.e, f.bare[2].re.e, "Re error unaffected by an Im error");
    assert!(g.h[2].im.e.is_none() && g.h[2].re.e.is_some());
    assert_eq!(g.closure.iter().find(|(k, p, _)| *k == 2 && *p == 1).unwrap().2, Closure::UncertaintyUnavailable);
    assert!(g.json["H2_ren_minus_BN"][2]["im"]["err"].is_null());
    assert!(g.json["H2_ren_minus_BN"][2]["im"]["err_unavailable_inputs"].as_array().unwrap().len() == 1);
}

#[test]
fn g06_adverse_re_im_swap_and_sign() {
    let e = "A";
    let l = line(e);
    let lo = synthetic_lower(&line(e));
    let ps = packets_with_total(&l, &t_total_target(&lo), None);
    let f = run(e, &lo, &ps);
    // swap Re and Im of every crossline8 coefficient: closure breaks with signed residuals
    let p0: Value = serde_json::from_str(&ps[0]).unwrap();
    let mut c: Coeffs = Default::default();
    for k in 0..5 {
        let r = &p0["coeffs"][k];
        c[k] = [r[1].as_str().map(String::from), r[0].as_str().map(String::from), r[3].as_str().map(String::from), r[2].as_str().map(String::from)];
    }
    let mut ps2 = ps.clone();
    ps2[0] = packet(&l, "crossline8", &c, Status::Diagnostic);
    let g = run(e, &lo, &ps2);
    let mut outside = 0;
    for k in 0..4 {
        let want = &q(c[k][0].as_ref().unwrap()) - &q(p0["coeffs"][k][0].as_str().unwrap());
        assert_eq!(v(&g.residual[k].re), want, "signed residual = swapped - original");
        outside += g.closure.iter().filter(|(kk, _, cl)| *kk == k && *cl == Closure::Outside).count();
    }
    assert!(outside > 0);
    assert!(g.withhold.iter().any(|w| w.contains("outside_stated_uncertainty")));
    assert_eq!(f.closure.iter().filter(|(_, _, c)| *c == Closure::Within).count(), 8);
    // a sign flip of the whole n_l n_h UV piece is visible exactly in R
    let mut l2 = lo.clone();
    for k in 0..5 {
        for i in 0..2 {
            let x = lq(&lo, &["uv_addition", "n_l_n_h"], k, i);
            l2["uv_addition"]["n_l_n_h"][k][i] = json!(d(&-x));
        }
    }
    rederive_t(&mut l2);
    let h = run(e, &l2, &ps);
    for k in 0..5 {
        let x = lq(&lo, &["uv_addition", "n_l_n_h"], k, 0);
        assert_eq!(&v(&f.renormalized[k].re) - &v(&h.renormalized[k].re), &x + &x);
    }
}

#[test]
fn g07_exact_arithmetic_no_binary_rounding() {
    let e = "B";
    let l = line(e);
    let lo = synthetic_lower(&line(e));
    let sha = esha(&l);
    let mut cs: Vec<Coeffs> = ROLES.iter().map(|r| hash_coeffs(&sha, r)).collect();
    cs[4][4][0] = Some("1".into());
    cs[5][4][0] = Some("1e-300".into());
    cs[6][4][0] = Some("-1".into());
    cs[7][4][0] = Some("1.00000000000000000000000000000000000000000000000001e-30".into());
    let ps: Vec<String> = ROLES.iter().zip(cs.iter()).map(|(r, c)| packet(&l, r, c, Status::Diagnostic)).collect();
    let f = run(e, &lo, &ps);
    let mut want = zero();
    for c in &cs {
        want = &want + &q(c[4][0].as_ref().unwrap());
    }
    assert_eq!(v(&f.bare[4].re), want);
    let ex = f.json["two_loop_bare_2<B|M2>"]["total"][4]["re"]["exact"].as_str().unwrap().to_string();
    assert!(ex.len() > 300, "1e-300 retained exactly in the exact rational");
}

#[test]
fn g08_born_normalisation_and_scale() {
    for e in EVENTS {
        let lo = synthetic_lower(&line(e));
        let f = run(e, &lo, &hash_packets(&line(e)));
        let bb = q(lo["born"]["2<B|B>"][0].as_str().unwrap());
        assert_eq!(v(&f.born_unaveraged), &bb * &Q::new(1, 2));
        let avg = &bb * &Q::new(1, 72);
        assert_eq!(f.json["born"]["|M0|^2_averaged_1/36_informative"]["exact"].as_str().unwrap(), qqlive_core::util::rstr(&avg));
        let a = 1.0 / (16.0 * std::f64::consts::PI * std::f64::consts::PI);
        let scale = f.born_scale.to_f64();
        let want = bb.to_f64() / 2.0 * a * a;
        assert!(((scale - want) / want).abs() < 1e-14, "{e}: B a^2 with B = 2<B|B>/2");
        assert!(f.json["normalisation_and_scale"].as_str().unwrap().contains("mu = mt = 1733/10 GeV"));
    }
}
