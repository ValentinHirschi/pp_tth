//! fast44 additions: outward rounding sweep (mantissas 1.00..1.28 and digit carries, where a nearest-rounding
//! error printer is not an upper bound), predeclared fast settings, and failure containment of the public API.
//! No physics value is compared with a stored number.
use m8hpc::num::{add, div, f, mul, F};
use nl1q44::live::{parse_float, round_up_3, EngineCfg, MixedCfg};
use nl1q44::strict::check_decimal;

fn pf(s: &str, p: u32) -> F {
    parse_float(s, p).unwrap()
}

#[test]
fn outward_rounding_mantissa_1_to_1_28_sweep() {
    let p = 320;
    let mut n = 0;
    for e in [-300i32, -45, -12, -1, 0, 3, 40, 300] {
        for k in 0..=280u32 {
            // 1 + k/1000, then just below and just above it
            let base = format!("{}.{:03}e{}", 1 + k / 1000, k % 1000, e);
            for d in ["", "000000000000000000000000000001", "999999999999999999999999999"] {
                let s = if d.is_empty() { base.clone() } else if d.starts_with('9') { format!("{}.{:03}{}e{}", 1 + (k.saturating_sub(1)) / 1000, k.saturating_sub(1) % 1000, d, e) } else { format!("{}.{:03}{}e{}", 1 + k / 1000, k % 1000, d, e) };
                let x = pf(&s, p);
                let r = round_up_3(&x).unwrap();
                check_decimal(&r).unwrap();
                let y = pf(&r, p + 64);
                assert!(y >= x, "{s} -> {r} rounds inward");
                assert!(div(&y, &x) <= f(p, 1.0101), "{s} -> {r} too loose");
                let (m, _) = r.split_once('e').unwrap();
                assert_eq!(m.len(), 4, "{s} -> {r}");
                n += 1;
            }
        }
    }
    assert!(n > 6000);
    // carries: 9.995.. and 9.999.. go to 1.00e(+1), never to an inward or malformed string
    for s in ["9.99e-7", "9.9951e-7", "9.9999999999999999999999999e-7", "9.995e300"] {
        let x = pf(s, p);
        let r = round_up_3(&x).unwrap();
        assert!(pf(&r, p + 64) >= x, "{s} -> {r}");
    }
    // tiny relative excess above an exact 3-digit decimal still moves up one unit
    let x = mul(&pf("1.28", p), &add(&f(p, 1.0), &pf("1e-90", p)));
    assert_eq!(round_up_3(&x).unwrap(), "1.29e0");
}

#[test]
fn fast_settings_predeclared() {
    assert_eq!(EngineCfg::PRODUCTION.mixed, MixedCfg::Fast { prec: 320, j: 7 });
    assert_eq!(EngineCfg::PRODUCTION.q_prec, 448);
    assert_eq!(EngineCfg::CONTROL_PREC.mixed, MixedCfg::Fast { prec: 448, j: 8 });
    assert_eq!(EngineCfg::CONTROL_PREC_P.mixed, MixedCfg::Fast { prec: 448, j: 7 });
    assert_eq!(EngineCfg::CONTROL_PREC_P.q_prec, 640);
    assert_eq!(EngineCfg::CONTROL_256.mixed, MixedCfg::Fast { prec: 256, j: 7 });
    assert!(matches!(EngineCfg::SLOW_PRODUCTION.mixed, MixedCfg::Slow { prec: 320, .. }));
    for c in EngineCfg::ALL {
        assert_eq!(c.mutation, m8fast::kernel::Mutation::None);
    }
}

#[test]
fn refusals_are_errors_not_panics() {
    let long = format!("NL1v1 {}/1 -13/3 -44/13 -44/9 -67/11 1\n", "9".repeat(1200));
    let cases = [
        "".to_string(),
        "garbage".to_string(),
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1".to_string(),
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 2\n".to_string(),
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n\n".to_string(),
        "NL1v1 342/22 -13/3 -44/13 -44/9 -67/11 1\n".to_string(),
        "NL1v1 5/1 -13/3 -44/13 -44/9 -67/11 1\n".to_string(),
        "NL1v1 0/1 0/1 0/1 0/1 0/1 1\n".to_string(),
        long,
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\r\n".to_string(),
        format!("NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1{}\n", " ".repeat(5000)),
    ];
    for c in &cases {
        let r = std::panic::catch_unwind(|| nl1q44::evaluate(c));
        let r = r.unwrap_or_else(|_| panic!("panic escaped for {:?}", &c[..c.len().min(40)]));
        assert!(r.is_err(), "accepted {:?}", &c[..c.len().min(40)]);
    }
}
