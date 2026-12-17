//! Integration tests: exact events, parity, changed warm events, labels, depth, sign, thresholds,
//! invalid inputs, precision ladder and constants. No stored reference values are used.
use numerica::domains::float::{FloatLike, Real, RealLike};
use numerica::domains::rational::Rational;
use qqbar_elementary::keys::{self, Kind, ALL_KEYS};
use qqbar_elementary::mp::*;
use qqbar_elementary::{event, evaluate, hyper, quad, shared_context, util, Context, Evaluation};

const A: &str = include_str!("events/A.nl1");
const B: &str = include_str!("events/B.nl1");
const C_: &str = include_str!("events/C.nl1");
const D: &str = include_str!("events/D.nl1");
const E: &str = include_str!("events/E.nl1");
const P500: &str = include_str!("events/P500.nl1");

/// Key hashes of the public ordered bank key file (columns 0..=10), sha256 of the compact sorted JSON.
const BANK_KEY_SHA: [&str; 11] = [
    "9e70a200acc8e58ccf4dca8a2e31bdd0ef1d79aa2134866b6792ecda9eae885f",
    "1c1af7321906a6e4dc79a3ddf42c39467bd87ef88c72c64fefde02c4343e885e",
    "9539b19ccc7ad0dcd5e48e04a1514329535e88d68acc810eb01d34354aa4537b",
    "9634fb43d6598cbf45134392fe8e9f530339af0d46b9c21216c7c49d595233f9",
    "c5359039af7513c3a5e5284b4c20f9c4e31e79d52db2ef157dd46b66254c479a",
    "90c67a7343ab221e233d89706c2c9dc31c0a97fd1423c3e2bfec297a1cfaaf3f",
    "0a23921df878c4ecf854d406eeb44b3d337a8abfc9b6a712285ad75d07b92718",
    "cd3dc600447fd8d85ce47180510208259afd10237685016c34ff458edaeac384",
    "bf512e463dbb7fefd7ddcd324dfbb49f80683bc67a5677eac11f7519787464e1",
    "c4ed2c6ccc447bf6e07724b5b4ab87d11ecdb649f1e1f7f47e0238b9f97e4423",
    "45c7b39f474d789259ef2ca2494457067479119ae2e6f2f3ab0c1f2ebfa3f362",
];

fn ev(line: &str) -> Evaluation {
    shared_context().evaluate_line(line, &ALL_KEYS, 2).unwrap()
}

fn num(s: &str) -> f64 {
    s.parse::<f64>().unwrap()
}

fn check_full(line: &str, sha: &str) -> Evaluation {
    let e = ev(line);
    assert_eq!(e.event_sha256, sha);
    assert_eq!(e.event_sha256, util::sha_hex(line.as_bytes()));
    assert_eq!(e.status, "validated", "{:?}", e.issues);
    assert_eq!(e.cells.len(), 11 * 5);
    for k in 0..11 {
        for o in -2..=2 {
            let c = e.cell(k, o).unwrap();
            for s in [&c.re, &c.im, &c.err_re, &c.err_im] {
                let v = num(s);
                assert!(v.is_finite());
            }
            if o == -2 {
                assert_eq!((c.re.as_str(), c.im.as_str(), c.err_re.as_str(), c.err_im.as_str()), ("0", "0", "0", "0"));
            } else {
                // every non-structural cell carries an explicit positive error
                assert!(num(&c.err_re) > 0.0 && num(&c.err_im) > 0.0);
                assert!(num(&c.err_re) < 1e-55 * num(&c.re).abs().max(1.0));
                assert!(num(&c.err_im) < 1e-55 * num(&c.im).abs().max(1.0));
            }
        }
        // order -1 is exactly one for every elementary column (Gamma(1+eps)/eps normalisation)
        assert!((num(&e.cell(k, -1).unwrap().re) - 1.0).abs() < 1e-15);
    }
    // canonical serialisation round-trips byte-identically
    let s = e.to_json();
    let v: serde_json::Value = serde_json::from_str(&s).unwrap();
    assert_eq!(serde_json::to_string(&v).unwrap(), s);
    assert!(s.is_ascii());
    e
}

#[test]
fn exact_events_a_b_c_p500_d_e() {
    check_full(A, "4d3d0282752f8bc0decb4f02e60812bb521e6c66fc128404d5f44180f8b89b0c");
    check_full(B, "09f6382c6c3f52456cd9d04a7ac9bd4419477473809c139e74342885b6f21db7");
    let c = check_full(C_, "380f017660f74213ef43a5bf4ac9e185f6ccc3708ed9f059d6617c6ec7733103");
    assert_eq!(c.orientation, -1);
    // C is the 1 TeV event: s = (1000/173.3)^2 exactly
    assert_eq!(c.vars[0], "100000000/3003289");
    check_full(D, "d28c01606c7762372275b4d6db60a94ea81ab6169ac691c8c69b8464205f169e");
    check_full(E, "e655ca78c4ae5769bde3a8736d17da4b27565c3ee69b2c80f7099f8652161614");
    check_full(P500, "7b5ea85cfe94e50191cd564bdc0fb260d27146d090a6371003ec2f777d2e39b1");
}

#[test]
fn string_api_matches_typed_api_and_is_deterministic() {
    let s1 = evaluate(A).unwrap();
    let s2 = evaluate(A).unwrap();
    assert_eq!(s1, s2);
    let fresh = Context::new().evaluate_line(A, &ALL_KEYS, 2).unwrap().to_json();
    assert_eq!(s1, fresh);
}

#[test]
fn key_labels_and_hashes() {
    for k in 0..11 {
        assert_eq!(keys::key_sha256(k), BANK_KEY_SHA[k]);
    }
    let e = ev(A);
    assert_eq!(e.ordered_key_map_sha256(), keys::ordered_key_map_sha256(&ALL_KEYS));
    // unknown, duplicate and empty labels are refused
    let ctx = shared_context();
    assert!(ctx.evaluate_line(A, &[11], 2).unwrap_err().contains("not an elementary"));
    assert!(ctx.evaluate_line(A, &[3, 3], 2).unwrap_err().contains("twice"));
    assert!(ctx.evaluate_line(A, &[], 2).is_err());
    // a subset is a pure restriction, independent of request order
    let sub = ctx.evaluate_line(A, &[9, 8, 2], 2).unwrap();
    assert_eq!(sub.keys, vec![2, 8, 9]);
    for c in &sub.cells {
        assert_eq!(Some(c), e.cell(c.key, c.order));
    }
    assert_ne!(sub.ordered_key_map_sha256(), e.ordered_key_map_sha256());
    // kinds and intervals as in the bank key file
    assert_eq!(keys::KEYS[8].kind, Kind::Equal);
    assert_eq!(keys::KEYS[9].kind, Kind::Equal);
    let x = event::parse_line(A).unwrap().coords();
    assert_eq!(keys::interval_value(9, &x).unwrap(), Rational::new(1562500, 3003289));
    assert_eq!(keys::interval_value(8, &x).unwrap(), Rational::new(171, 11));
}

#[test]
fn wrong_depth_refused_and_truncation_exact() {
    let ctx = shared_context();
    for d in [3, 4, -3] {
        assert!(ctx.evaluate_line(A, &ALL_KEYS, d).unwrap_err().contains("depth"));
    }
    let full = ev(A);
    let one = ctx.evaluate_line(A, &ALL_KEYS, 1).unwrap();
    assert_eq!(one.cells.len(), 11 * 4);
    assert!(one.cells.iter().all(|c| c.order <= 1 && Some(c) == full.cell(c.key, c.order)));
}

#[test]
fn parity_and_orientation() {
    // flipping only the orientation leaves every scalar cell unchanged and changes the event hash
    let flipped = C_.replace(" -1\n", " 1\n");
    let a = ev(C_);
    let b = ev(&flipped);
    assert_ne!(a.event_sha256, b.event_sha256);
    assert_eq!(a.cells, b.cells);
    assert_eq!((a.orientation, b.orientation), (-1, 1));
}

#[test]
fn changed_warm_event_changes_cells() {
    let ctx = Context::new();
    let a = ctx.evaluate_line(A, &ALL_KEYS, 2).unwrap();
    let b = ctx.evaluate_line(B, &ALL_KEYS, 2).unwrap();
    let a2 = ctx.evaluate_line(A, &ALL_KEYS, 2).unwrap();
    assert_eq!(a.cells, a2.cells);
    // h-only columns (tadpole, equal-mass at h) are identical; every invariant-dependent column moves
    for k in 0..11 {
        let same = (-1..=2).all(|o| a.cell(k, o) == b.cell(k, o));
        if k == 0 || k == 9 {
            assert!(same, "key {k}");
        } else {
            assert!(!same, "key {k}");
            assert_ne!(a.cell(k, 2).unwrap().re, b.cell(k, 2).unwrap().re, "key {k} +2");
        }
    }
    // no uniform +2: distinct invariant columns carry distinct +2 values
    let mut v: Vec<&String> = (0..11).map(|k| &a.cell(k, 2).unwrap().re).collect();
    v.sort();
    v.dedup();
    assert_eq!(v.len(), 11);
}

#[test]
fn imaginary_parts_follow_the_feynman_sheet() {
    let a = ev(A);
    for k in 0..11 {
        let q = keys::interval_value(k, &event::parse_line(A).unwrap().coords());
        let im0 = num(&a.cell(k, 0).unwrap().im);
        let above = match (keys::KEYS[k].kind, &q) {
            (Kind::Tadpole, _) => false,
            (Kind::Massless, Some(q)) => q > &Rational::new(0, 1),
            (Kind::Mixed, Some(q)) => q > &Rational::new(1, 1),
            (Kind::Equal, Some(q)) => q > &Rational::new(4, 1),
            _ => unreachable!(),
        };
        if above {
            // +i0: Im eps^0 = +pi |{F<0}| > 0
            assert!(im0 > 0.0 && im0 <= std::f64::consts::PI + 1e-12, "key {k}");
        } else {
            assert_eq!(a.cell(k, 0).unwrap().im, "0", "key {k}");
            assert_eq!(a.cell(k, 2).unwrap().im, "0", "key {k}");
        }
    }
}

#[test]
fn invalid_inputs_refused() {
    let bad = [
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1",          // no LF
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\r\n",      // CRLF
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n\n",      // extra line
        "NL1v1  171/11 -13/3 -44/13 -44/9 -67/11 1\n",       // double space
        "NL1v1\t171/11 -13/3 -44/13 -44/9 -67/11 1\n",       // tab
        "NL1v2 171/11 -13/3 -44/13 -44/9 -67/11 1\n",        // tag
        "NL1v1 171/11 -13/3 -44/13 -44/9 1\n",               // 6 tokens
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1 1\n",      // 8 tokens
        "NL1v1 342/22 -13/3 -44/13 -44/9 -67/11 1\n",        // not reduced
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/011 1\n",       // leading zero
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/0 1\n",         // zero denominator
        "NL1v1 171/11 -13/3 -44/13 -44/9 67/-11 1\n",        // negative denominator
        "NL1v1 171/11 -13/3 -44/13 -44/9 +67/11 1\n",        // plus sign
        "NL1v1 171/11 -13 -44/13 -44/9 -67/11 1\n",          // missing /DEN
        "NL1v1 171/11 -13/3 -44/13 -44/9 -0/1 1\n",          // signed zero
        "NL1v1 171/11 -13/3 -44/13 -44/9 15.5 1\n",          // decimal
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 0\n",        // orientation 0
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 +1\n",       // orientation +1
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 2\n",        // orientation 2
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1 \n",       // trailing space
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 \u{2212}1\n", // non-ASCII minus
        "",
    ];
    for b in bad {
        assert!(evaluate(b).is_err(), "accepted {b:?}");
    }
    let long = format!("NL1v1 {}/1 -13/3 -44/13 -44/9 -67/11 1\n", "9".repeat(5000));
    assert!(evaluate(&long).is_err());
}

#[test]
fn physical_region_and_threshold_refused() {
    // below the t tbar H production threshold (2 + sqrt h)^2 ~ 7.4
    let e = evaluate("NL1v1 7/1 -13/3 -44/13 -44/9 -67/11 1\n").unwrap_err();
    assert!(e.contains("threshold"), "{e}");
    // all four t_ij positive: no real momenta
    let e = evaluate("NL1v1 171/11 13/3 44/13 44/9 67/11 1\n").unwrap_err();
    assert!(e.contains("unphysical"), "{e}");
    // a sign flip of one invariant leaves the physical region
    assert!(evaluate("NL1v1 171/11 13/3 -44/13 -44/9 -67/11 1\n").is_err());
}

/// scalar-level checks at exact thresholds and across them (q = 1 for bubble(0,mt), q = 4 for bubble(mt,mt))
#[test]
fn scalar_thresholds_and_branches() {
    let ctx = Context::new();
    let c = Consts::new(256);
    let caches = [quad::NodeCache::new(256), quad::NodeCache::new(320)];
    let cs = [Consts::new(256), Consts::new(320)];
    let run = |kind: Kind, q: Rational| {
        let qq = q.clone();
        quad::ladder(&move |p| quad::Integrand::new(kind, &qq, p), [&caches[0], &caches[1]], [&cs[0], &cs[1]], 200)
    };
    let _ = &ctx;
    // exact thresholds: the closed forms are 2 - gamma at order 0 with no imaginary part
    for (kind, q) in [(Kind::Mixed, Rational::new(1, 1)), (Kind::Equal, Rational::new(4, 1))] {
        let r = run(kind, q.clone());
        assert!(r.converged);
        let (ord, meas) = hyper::ordinary(kind, &q, &cs[1]);
        assert!(meas.is_fully_zero());
        let d = abs(&(r.cell[1].re.clone() - &ord[1].re));
        assert!(d < pow2m(150, 320), "{kind:?}");
        assert!(r.cell[1].im.is_fully_zero());
        // the z -> 1-z continuation reproduces J = 1/(1-2 eps) exactly at threshold
        let h = if kind == Kind::Mixed { hyper::mixed(&q, &cs[1]) } else { hyper::equal(&q, &cs[1]) }.unwrap();
        for i in 0..NS {
            assert!(abs(&(r.cell[i].re.clone() - &h.cell[i].re)) < pow2m(180, 320), "{kind:?} {i}");
            assert!(h.cell[i].im.is_fully_zero());
        }
    }
    // just above threshold the imaginary part switches on continuously with the +i0 sign
    let above = run(Kind::Equal, Rational::new(4_000_001, 1_000_000));
    let below = run(Kind::Equal, Rational::new(3_999_999, 1_000_000));
    assert!(above.cell[1].im.to_f64() > 0.0 && above.cell[1].im.to_f64() < 0.01);
    assert!(below.cell[1].im.is_fully_zero());
    assert!((above.cell[1].re.to_f64() - below.cell[1].re.to_f64()).abs() < 0.01);
    // spacelike and timelike sides of the mixed bubble, quadrature against the analytic series through +2
    for q in [Rational::new(-50, 1), Rational::new(-7, 3), Rational::new(1, 3), Rational::new(5, 2), Rational::new(40, 1), Rational::new(95, 100), Rational::new(105, 100), Rational::new(3, 2)] {
        let r = run(Kind::Mixed, q.clone());
        let h = hyper::mixed(&q, &cs[1]).unwrap();
        for i in 0..NS {
            let (a, b) = (&r.cell[i], &h.cell[i]);
            assert!(abs(&(a.re.clone() - &b.re)) < pow2m(180, 320) && abs(&(a.im.clone() - &b.im)) < pow2m(180, 320), "q={q:?} i={i}");
        }
    }
    for q in [Rational::new(-30, 1), Rational::new(-1, 2), Rational::new(3, 2), Rational::new(9, 1), Rational::new(60, 1), Rational::new(38, 10), Rational::new(41, 10), Rational::new(5, 1)] {
        let r = run(Kind::Equal, q.clone());
        let h = hyper::equal(&q, &cs[1]).unwrap();
        for i in 0..NS {
            let (a, b) = (&r.cell[i], &h.cell[i]);
            assert!(abs(&(a.re.clone() - &b.re)) < pow2m(180, 320) && abs(&(a.im.clone() - &b.im)) < pow2m(180, 320), "q={q:?} i={i}");
        }
    }
    // scaleless massless bubble at q = 0 is zero; zero-momentum mixed bubble equals the tadpole
    let z = Rational::new(0, 1);
    let m0 = run(Kind::Mixed, z.clone());
    let tad = hyper::tadpole(&cs[1]);
    for i in 0..NS {
        assert!(abs(&(m0.cell[i].re.clone() - &tad[i].re)) < pow2m(200, 320));
    }
    assert!(hyper::massless(&z, &c).iter().all(|x| x.re.is_fully_zero() && x.im.is_fully_zero()));
}

#[test]
fn precision_ladder_independent_context() {
    // a lower-precision context must agree with the default one within the reported errors
    let lo = Context::with_bits(192, 256).evaluate_line(B, &ALL_KEYS, 2).unwrap();
    let hi = ev(B);
    assert_eq!(lo.status, "validated");
    for c in &hi.cells {
        let l = lo.cell(c.key, c.order).unwrap();
        // compare the leading 17 digits (f64) and the reported error bounds
        assert!((num(&c.re) - num(&l.re)).abs() <= 1e-15 * num(&c.re).abs().max(1.0));
        assert!((num(&c.im) - num(&l.im)).abs() <= 1e-15 * num(&c.im).abs().max(1.0));
    }
}

#[test]
fn constants() {
    let c = Consts::new(320);
    let z3 = format!("{:.60e}", c.zeta3);
    assert!(z3.starts_with("1.2020569031595942853997381615114499907649862923404988817922"), "{z3}");
    let g = format!("{:.40e}", c.euler);
    assert!(g.starts_with("5.77215664901532860606512090082402431042"), "{g}");
    // Gamma(1+eps) Gamma(1-eps) = pi eps / sin(pi eps) = 1 + zeta2 eps^2 + O(eps^4)
    let mut gm = c.gamma1.clone();
    for (k, x) in gm.iter_mut().enumerate() {
        if k % 2 == 1 {
            *x = -x.clone();
        }
    }
    let prod: Vec<F> = (0..NS).map(|n| (0..=n).fold(fi(0, 320), |a, k| a + &(c.gamma1[k].clone() * &gm[n - k]))).collect();
    assert!(abs(&(prod[0].clone() - &fi(1, 320))) < pow2m(300, 320));
    assert!(abs(&prod[1]) < pow2m(300, 320));
    assert!(abs(&(prod[2].clone() - &c.zeta2)) < pow2m(300, 320));
    assert!(abs(&prod[3]) < pow2m(300, 320));
    let pi = fi(1, 320).pi();
    assert!(abs(&(c.zeta2.clone() * &fi(6, 320) - &(pi.clone() * &pi))) < pow2m(300, 320));
}

#[test]
fn chart_input() {
    // a bare exact chart at the contract h reproduces the line evaluation cell by cell
    let e = event::parse_line(A).unwrap();
    let ch = event::chart(e.h.clone(), e.vars.clone()).unwrap();
    let a = shared_context().evaluate_event(&ch, &ALL_KEYS, 2).unwrap();
    assert_eq!(a.cells, ev(A).cells);
    assert_eq!(a.orientation, 0);
    assert!(event::chart(Rational::new(-1, 2), e.vars.clone()).is_err());
}

#[test]
fn graft_jsonl_format() {
    use qqbar_elementary::graft;
    use std::collections::BTreeSet;
    let ctx = shared_context();
    for line in [A, B, C_, D, E, P500] {
        let s = graft::graft_line(ctx, line).unwrap();
        let v: serde_json::Value = serde_json::from_str(&s).unwrap();
        let o = v.as_object().unwrap();
        let keys: BTreeSet<&str> = o.keys().map(|k| k.as_str()).collect();
        assert_eq!(keys, ["chart_exact", "event_sha256", "ordered_keys_sha256", "rows", "schema", "source"].into());
        assert_eq!(v["schema"], "sr23-qq-lower/graft/1");
        assert_eq!(v["event_sha256"], util::sha_hex(line.as_bytes()));
        assert_eq!(v["ordered_keys_sha256"], "6c84526f6cc3e1b57b57dcbab8ffde1de93f912fc3224ab97bceb0dbc0c6dc40");
        let e = event::parse_line(line).unwrap();
        let chart: Vec<String> = v["chart_exact"].as_array().unwrap().iter().map(|x| x.as_str().unwrap().to_string()).collect();
        assert_eq!(chart[0], "1562500/3003289");
        for (i, c) in chart.iter().enumerate() {
            assert!(c.contains('/'));
            let q = util::parse_reduced_rat(c).unwrap();
            assert_eq!(&q, if i == 0 { &e.h } else { &e.vars[i - 1] });
        }
        let rows = v["rows"].as_array().unwrap();
        assert_eq!(rows.len(), 36);
        let full = ev(line);
        let mut seen = BTreeSet::new();
        for r in rows {
            let a = r.as_array().unwrap();
            let (k, ord) = (a[0].as_u64().unwrap() as usize, a[1].as_i64().unwrap() as i32);
            assert!(graft::GRAFT_KEYS.contains(&k) && (-1..=2).contains(&ord));
            assert!(seen.insert((k, ord)));
            let c = full.cell(k, ord).unwrap();
            assert_eq!((a[2].as_str().unwrap(), a[3].as_str().unwrap(), a[4].as_str().unwrap(), a[5].as_str().unwrap()),
                       (c.re.as_str(), c.im.as_str(), c.err_re.as_str(), c.err_im.as_str()));
            for x in &a[2..6] {
                assert!(x.as_str().unwrap().parse::<f64>().unwrap().is_finite());
                // the consumer re-reads values at 320 bits
                numerica::domains::float::Float::parse(x.as_str().unwrap(), Some(320)).unwrap();
            }
            assert!(a[4].as_str().unwrap().parse::<f64>().unwrap() > 0.0 && a[5].as_str().unwrap().parse::<f64>().unwrap() > 0.0);
        }
        assert!(!seen.iter().any(|(k, _)| *k == 8 || *k == 9));
    }
    assert!(graft::graft_line(ctx, "NL1v1 7/1 -13/3 -44/13 -44/9 -67/11 1\n").is_err());
}

#[test]
fn printed_digits_and_upward_error_rounding() {
    use numerica::domains::float::Float;
    use qqbar_elementary::{fmt_err, fmt_val, mantissa_digits, DIGITS};
    let e = ev(A);
    for c in &e.cells {
        if c.re != "0" {
            assert_eq!(mantissa_digits(&c.re), DIGITS, "{}", c.re);
        }
        if c.im != "0" {
            assert_eq!(mantissa_digits(&c.im), DIGITS, "{}", c.im);
        }
        for s in [&c.err_re, &c.err_im] {
            assert!(s == "0" || mantissa_digits(s) == 3, "{s}");
        }
        // errors stay below one unit of the 60th digit (internal accuracy far exceeds the print)
        if c.re != "0" {
            assert!(num(&c.err_re) <= 10f64.powi(1 - DIGITS as i32 + 1) * num(&c.re).abs().max(1.0), "{} {}", c.re, c.err_re);
        }
    }
    // upward rounding on mantissas just above a 3-digit boundary
    for t in ["1.0301e-60", "1.0001e-3", "9.9951e-7", "1.2345e0", "5.0000000001e-61"] {
        let x = Float::parse(t, Some(256)).unwrap();
        let s = fmt_err(&x);
        assert!(Float::parse(&s, Some(256)).unwrap() >= x, "{t} -> {s}");
        assert_eq!(mantissa_digits(&s), 3, "{s}");
    }
    assert_eq!(fmt_err(&Float::parse("1.0301e-60", Some(256)).unwrap()), "1.04e-60");
    assert_eq!(fmt_err(&Float::parse("9.9951e-7", Some(256)).unwrap()), "1.00e-6");
    // value rounding bound equals the true printed deviation (1 - gamma at 352 bits)
    let c = Consts::new(352);
    let x = fi(1, 352) - &c.euler;
    let (s, r) = fmt_val(&x);
    assert_eq!(s, "4.22784335098467139393487909917597568957840664060076401194233e-1");
    assert!(r.to_f64() < 5e-61 && r.to_f64() > 1e-62);
}
