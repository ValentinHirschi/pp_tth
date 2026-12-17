//! Fast contract tests (no two-loop evaluation): intake, exact kinematics, realization witness, roster, zero
//! derivation, outward rounding, strict decimals, packet rendering and bundle refusal. Fixture packets below carry
//! placeholder numbers only; they test plumbing, not physics.
use m8hpc::num::{div, f, mul, neg, F};
use nl1q44::live::*;
use nl1q44::strict::*;
use std::collections::BTreeMap;
use symbolica::prelude::*;

// contract examples A, B and the 1000 GeV negative-orientation integration example C
const A: &str = "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n";
const B: &str = "NL1v1 3431/220 -841/192 -603/182 -119/24 -5327/880 1\n";
const C: &str = "NL1v1 100000000/3003289 -19441/3125 -16274883/1000000 -3938149/250000 -2369151/1000000 -1\n";
const SHA_A: &str = "4d3d0282752f8bc0decb4f02e60812bb521e6c66fc128404d5f44180f8b89b0c";
const SHA_C: &str = "380f017660f74213ef43a5bf4ac9e185f6ccc3708ed9f059d6617c6ec7733103";

#[test]
fn h_exact() {
    assert_eq!(format!("{}", h_q()), "1562500/3003289");
    assert_eq!(format!("{}", mt_q()), "1733/10");
}

#[test]
fn parse_accepts_canonical_and_hashes_full_line() {
    let e = parse_line(A).unwrap();
    assert_eq!(e.orientation, 1);
    assert_eq!(e.line_sha256, SHA_A);
    assert_eq!(format!("{}", e.inv[0]), "171/11");
    let c = parse_line(C).unwrap();
    assert_eq!(c.orientation, -1);
    assert_eq!(c.line_sha256, SHA_C);
}

#[test]
fn parse_refusals() {
    let long = format!("NL1v1 {}/1 -13/3 -44/13 -44/9 -67/11 1\n", "9".repeat(4100));
    for bad in [
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1",          // no LF
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n\n",      // extra line
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\r\n",      // CR
        "NL1v1  171/11 -13/3 -44/13 -44/9 -67/11 1\n",       // double space
        " NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n",       // leading space
        "NL1v2 171/11 -13/3 -44/13 -44/9 -67/11 1\n",        // tag
        "NL1v1 342/22 -13/3 -44/13 -44/9 -67/11 1\n",        // not reduced
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 0\n",        // orientation
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 +1\n",       // orientation
        "NL1v1 171/11 +13/3 -44/13 -44/9 -67/11 1\n",        // plus sign
        "NL1v1 171/11 -13/-3 -44/13 -44/9 -67/11 1\n",       // negative den
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67 1\n",           // missing /1
        "NL1v1 171/11 -13/3 -44/13 -44/9 -067/11 1\n",       // leading zero
        "NL1v1 171/11 -13/3 -44/13 -44/9 -0/1 1\n",          // -0
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1 1\n",      // extra token
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/0 1\n",         // zero den
        "NL1v1 1.5/1 -13/3 -44/13 -44/9 -67/11 1\n",         // decimal
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\u{a0}\n",  // non-ASCII
        long.as_str(),                                       // > 4096 bytes
    ] {
        assert!(parse_line(bad).is_err(), "accepted {bad:?}");
        assert!(nl1q44::validate_event(bad).is_err());
        // the contract entry refuses before any setup
        assert!(nl1q44::evaluate(bad).is_err());
    }
}

#[test]
fn physical_guards() {
    for l in [A, B, C] {
        kinematics(&parse_line(l).unwrap()).unwrap();
    }
    for bad in [
        "NL1v1 8/1 -13/3 -44/13 -44/9 -67/11 1\n",      // below threshold / unphysical
        "NL1v1 5/1 -13/3 -44/13 -44/9 -67/11 1\n",      // below threshold
        "NL1v1 171/11 3/1 -44/13 -44/9 -67/11 1\n",     // p1.p3 <= 0
        "NL1v1 -171/11 -13/3 -44/13 -44/9 -67/11 1\n",  // s < 0
    ] {
        assert!(kinematics(&parse_line(bad).unwrap()).is_err(), "accepted {bad:?}");
    }
}

#[test]
fn dots_consistent() {
    let k = kinematics(&parse_line(A).unwrap()).unwrap();
    let d = &k.d;
    let mut pp5 = Rational::zero();
    for i in 2..5 {
        pp5 = pp5 + &d[i][4];
    }
    assert_eq!(pp5, d[0][4].clone() + &d[1][4]);
    assert_eq!(d[4][4], h_q());
}

#[test]
fn realization_witness_and_orientation() {
    for l in [A, B, C] {
        let ev = parse_line(l).unwrap();
        let kin = kinematics(&ev).unwrap();
        let pm = EngineCfg::PRODUCTION.m_prec();
        let digits = ((pm + 64) as f64 * 0.30103) as usize + 8;
        let mom = momenta(&kin, ev.orientation, pm + 128, digits).unwrap();
        let (r, sign_ok) = realization_witness(&kin, &ev, &mom, pm).unwrap();
        assert!(sign_ok, "{l}");
        assert!(r <= f(pm, WITNESS_BOUND), "{l}: residual {r:e}");
        // the opposite orientation realizes the mirror event: the witness must catch a wrong sign
        let mut wrong = ev.clone();
        wrong.orientation = -ev.orientation;
        let (_, sign_wrong) = realization_witness(&kin, &wrong, &mom, pm).unwrap();
        assert!(!sign_wrong);
        // a perturbed invariant is caught
        let mut pert = ev.clone();
        pert.inv[1] = pert.inv[1].clone() + &Rational::from((1i64, 1_000_000i64));
        let (rp, _) = realization_witness(&kin, &pert, &mom, pm).unwrap();
        assert!(rp > f(pm, 1e-12));
    }
}

#[test]
fn roster_matches_contract() {
    let c: serde_json::Value = serde_json::from_str(include_str!("data/contract-roster.json")).unwrap();
    for role in ROLES {
        let r = roster(role).unwrap();
        let want: BTreeMap<String, String> = c[role].as_object().unwrap().iter().map(|(k, v)| (k.clone(), v.as_str().unwrap().to_string())).collect();
        assert_eq!(r, want, "{role}");
    }
    assert_eq!(roster("q36").unwrap().len(), 36);
    assert_eq!(roster("mixed8").unwrap().len(), 8);
}

#[test]
fn committed_tables_are_compiled_in_unchanged() {
    use nl1q44::q36::phys::*;
    assert_eq!(sha_hex(FORMS_BYTES), FORMS_SHA);
    assert_eq!(sha_hex(COEFFS_BYTES), COEFFS_SHA);
}

#[test]
fn q36_zero_pattern_derived_from_exact_algebra() {
    let su = nl1q44::q36::phys::setup(128, false).unwrap();
    assert!(su.units.iter().all(|u| u.exact[0].is_zero()));
    assert!(su.units.iter().any(|u| !u.exact[1].is_zero()));
}

fn pf(s: &str, p: u32) -> F {
    parse_float(s, p).unwrap()
}

#[test]
fn outward_rounding_three_digits() {
    let p = 320;
    // boundaries: exact decimals, just above/below digit boundaries, carries into the exponent
    let cases = [
        "1", "1.00", "1.001", "0.999999", "9.99", "9.991", "9.999999999", "9.995", "1.005", "3.3e-41", "3.30000000000000000000001e-41", "2.0999999999999999999e-39", "7.77e5", "1e-300", "123456789", "0.0001",
    ];
    for c in cases {
        let x = pf(c, p);
        let s = round_up_3(&x).unwrap();
        check_decimal(&s).unwrap();
        let y = pf(&s, p + 64);
        assert!(y >= x, "{c} -> {s} rounds inward");
        // at most one unit of the third digit above (plus the tiny inflation)
        let ratio = div(&y, &x);
        assert!(ratio <= f(p, 1.0101), "{c} -> {s} too loose");
        let (m, _) = s.split_once('e').unwrap();
        assert_eq!(m.len(), 4, "{c} -> {s}: three significant digits");
    }
    // a value exactly at a printed decimal is still rounded up past its own rounding
    let x = pf("1.25", p);
    assert_eq!(round_up_3(&x).unwrap(), "1.26e0");
    assert_eq!(round_up_3(&f(p, 0.0)).unwrap(), "0");
    assert_eq!(round_up_3(&pf("9.999", p)).unwrap(), "1.00e1");
}

#[test]
fn non_finite_and_negative_are_refused() {
    let p = 128;
    let nan = div(&f(p, 0.0), &f(p, 0.0));
    let inf = div(&f(p, 1.0), &f(p, 0.0));
    let ninf = neg(&inf);
    assert!(round_up_3(&nan).is_err());
    assert!(round_up_3(&inf).is_err());
    assert!(round_up_3(&neg(&f(p, 1e-30))).is_err());
    assert!(fmt_value(&nan).is_err());
    assert!(fmt_value(&inf).is_err());
    assert!(fmt_value(&ninf).is_err());
    let (s, q) = fmt_value(&mul(&f(p, 1.0), &pf("-1.234567890123456789012345678901234567e-8", p))).unwrap();
    check_decimal(&s).unwrap();
    assert!(q < pf("1e-41", p));
}

#[test]
fn strict_decimal_grammar() {
    for ok in ["0", "-0", "1", "-1.5", "3.30e-41", "1.00e1", "2E+3", "1e400", "-9.9e-400"] {
        check_decimal(ok).unwrap_or_else(|e| panic!("{ok}: {e}"));
    }
    let long81 = "1".repeat(81);
    for bad in ["", "-", "+1", "01", "1.", ".5", "1e", "1e1000", "1e401", "NaN", "nan", "inf", "-inf", "Infinity", "0x1p3", " 1", "1 ", "1.0.0", "1e+-3", long81.as_str()] {
        assert!(check_decimal(bad).is_err(), "accepted {bad:?}");
    }
}

// ------------------------------------------------------------- packet and bundle refusals (fixtures)
fn fixture(role: &str, sha: &str) -> String {
    let coeffs: Vec<[Option<String>; 4]> = vec![
        [Some("0".into()), Some("0".into()), Some("0".into()), Some("0".into())],
        [Some("-1.5e-8".into()), Some("0".into()), Some("3.30e-41".into()), Some("0".into())],
        [Some("2.5e-7".into()), Some("-6.5e-8".into()), Some("7.60e-40".into()), Some("2.10e-40".into())],
        [Some("7.0e-7".into()), Some("-1.5e-6".into()), Some("2.20e-39".into()), None],
        [Some("3.1e-6".into()), Some("3.5e-6".into()), Some("9.80e-39".into()), Some("1.10e-38".into())],
    ];
    render_packet(sha, role, &roster(role).unwrap(), "fixture method for plumbing tests", &[PERMANENT_LIMITATION.to_string(), "fixture issue".into()], &coeffs).unwrap()
}
fn bundle() -> String {
    format!("{}\n{}\n", fixture("q36", SHA_A), fixture("mixed8", SHA_A))
}

#[test]
fn bundle_positive_and_adapter_type() {
    let b = bundle();
    let [q, m] = split_bundle(&b, Some(SHA_A)).unwrap();
    assert!(q.contains("\"role\":\"q36\"") && m.contains("\"role\":\"mixed8\""));
    assert_eq!(top_level_keys(&q).unwrap(), KEYS);
    // the adapter has exactly the group-callback type of the qqlive-core combiner
    let cb: fn(&str) -> Result<String, String> = nl1q44::group_q36_mixed8;
    assert!(cb("not an event\n").is_err());
    assert_eq!(nl1q44::GROUP_SLOT, "q36_mixed8");
}

#[test]
fn bundle_refusals() {
    let b = bundle();
    let (q, m) = {
        let v: Vec<&str> = b.lines().collect();
        (v[0].to_string(), v[1].to_string())
    };
    let other = fixture("q36", SHA_C);
    let mut cases: Vec<(String, &str)> = vec![
        (String::new(), "empty"),
        (b.trim_end_matches('\n').to_string(), "no final LF"),
        (b.replace('\n', "\r\n"), "CR"),
        (format!("{m}\n{q}\n"), "swapped order"),
        (format!("{q}\n"), "one line"),
        (format!("{q}\n{m}\n{m}\n"), "extra line"),
        (format!("{q}\n\n{m}\n"), "blank line"),
        (format!(" {q}\n{m}\n"), "leading whitespace"),
        (format!("{q}\n{q}\n"), "duplicate role"),
        (format!("{other}\n{m}\n"), "different events"),
        (b.replace("\"status\":\"diagnostic\"", "\"status\":\"validated\""), "validated claim"),
        (b.replacen(PERMANENT_LIMITATION, "fine", 1), "limitation removed"),
        (b.replacen("\"3.30e-41\"", "\"NaN\"", 1), "NaN"),
        (b.replacen("\"3.30e-41\"", "\"inf\"", 1), "inf"),
        (b.replacen("\"3.30e-41\"", "\"-3.30e-41\"", 1), "negative uncertainty"),
        (b.replacen("\"-1.5e-8\"", "null", 1), "null value"),
        (b.replacen("\"-1.5e-8\"", "-1.5e-8", 1), "bare number"),
        (b.replacen("\"-1.5e-8\"", "\"-1.5e-8 \"", 1), "padded decimal"),
        (b.replacen("\"D000\":\"7fabd43c620d3009b026387be27f118c\"", "\"D000\":\"00000000000000000000000000000000\"", 1), "wrong id hash"),
        (b.replacen("\"D000\":", "\"D999\":", 1), "foreign id"),
        (b.replacen("\"D001\":\"5f2aeb5d0d853f934f53e6ca4eacbec6\"", "\"D000\":\"7fabd43c620d3009b026387be27f118c\"", 1), "duplicate id key"),
        (b.replacen("\"coeffs\":", "\"extra\":1,\"coeffs\":", 1), "extra key"),
        (b.replacen("\"method\":", "\"schema\":\"pp-tth-nl1-v1\",\"method\":", 1), "duplicate key"),
        (b.replacen("{\"schema\":\"pp-tth-nl1-v1\",\"event_sha256\":", "{\"event_sha256\":", 1), "missing key"),
        (b.replacen("fixture method", "SYNTHETIC method", 1), "synthetic marker"),
        (b.replacen("fixture issue", "fixture \u{e9}", 1), "non-ASCII"),
        (b.replacen(SHA_A, SHA_C, 1), "event hash mismatch"),
    ];
    cases.push((format!("{}\n{m}\n", q.replacen("\"coeffs\":[", "\"coeffs\":[[\"0\",\"0\",\"0\",\"0\"],", 1)), "six orders"));
    cases.push((format!("{q}\n{}{m}\n", " ".repeat(3 << 20)), "oversized"));
    for (text, why) in &cases {
        assert!(split_bundle(text, Some(SHA_A)).is_err(), "accepted bundle with {why}");
    }
}

#[test]
fn render_refuses_malformed_fields() {
    let ids = roster("q36").unwrap();
    let good = || -> Vec<[Option<String>; 4]> { (0..5).map(|_| [Some("1".into()), Some("0".into()), Some("1.00e-3".into()), Some("0".into())]).collect() };
    let lim = [PERMANENT_LIMITATION.to_string()];
    assert!(render_packet(SHA_A, "q36", &ids, "m", &lim, &good()).is_ok());
    let mut c = good();
    c[2][0] = Some("NaN".into());
    assert!(render_packet(SHA_A, "q36", &ids, "m", &lim, &c).is_err());
    let mut c = good();
    c[2][3] = Some("-1e-3".into());
    assert!(render_packet(SHA_A, "q36", &ids, "m", &lim, &c).is_err());
    let mut c = good();
    c[1][1] = None;
    assert!(render_packet(SHA_A, "q36", &ids, "m", &lim, &c).is_err());
    assert!(render_packet(SHA_A, "q36", &ids, "m", &lim, &good()[..4]).is_err());
    assert!(render_packet(SHA_A, "q36", &roster("mixed8").unwrap(), "m", &lim, &good()).is_err());
    assert!(render_packet(SHA_A, "q36", &ids, "m", &["no limitation".into()], &good()).is_err());
}

#[test]
fn settings_table_is_predeclared() {
    assert_eq!(EngineCfg::PRODUCTION.q_prec, 448);
    assert_eq!(EngineCfg::PRODUCTION.m_prec(), 320);
    for c in EngineCfg::ALL {
        assert_eq!(EngineCfg::by_label(c.label), Some(c));
    }
}
