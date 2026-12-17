// Controls written and frozen before any source change of this candidate (thresholds are not tuned afterwards).
//
//  * structural poles: every contributing Laurent factor of every word, the light bubble and the exp factor has a
//    lowest order >= -1 (support) / -1 (bubble) / 0 (exp), so eps^-4 and eps^-3 of the group are exact zeros; a
//    falsifier injects a double pole and must be detected
//  * truth control: the scalar bubble (massless line, massive line at B = p3 + p5) through the production fast route
//    against its closed form at orders eps^-1 and eps^0 (complex, above threshold, asymmetric line masses); wrong-sheet
//    and wrong-mass mutants must be detected
//  * invalid input, panics and non-finite handling of the library and of the CLI
const A: &str = "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n";
const B: &str = "NL1v1 3431/220 -841/192 -603/182 -119/24 -5327/880 1\n";

fn f(v: &serde_json::Value, k: &str) -> f64 {
    v[k].as_f64().unwrap_or_else(|| panic!("missing number {k}: {v}"))
}

#[test]
fn structural_poles_witness_and_falsifier() {
    for ev in [A, B] {
        let w = hepkit_q11::pole_witness(ev).unwrap();
        assert_eq!(w["words"].as_array().unwrap().len(), 11);
        for x in w["words"].as_array().unwrap() {
            let lo = x["lowest_order"].as_i64().unwrap();
            assert!(lo >= -1, "word {x}");
            for p in x["pieces"].as_array().unwrap() {
                assert!(p["lo"].as_i64().unwrap() >= -1, "piece {p}");
            }
        }
        assert_eq!(w["light_bubble_lowest_order"].as_i64().unwrap(), -1);
        assert_eq!(w["exp_lowest_order"].as_i64().unwrap(), 0);
        assert_eq!(w["V_lowest_order"].as_i64().unwrap(), -2);
        // exact zeros in the assembled output series (bitwise), and the falsifier is detected
        assert!(w["V_m4_m3_exact_zero"].as_bool().unwrap());
        assert!(w["falsifier_detected"].as_bool().unwrap());
        assert!(f(&w, "falsifier_V_m3_abs") > 0.0);
    }
}

#[test]
fn truth_scalar_bubble_and_mutants() {
    let t = hepkit_q11::truth_bubble(A, 40).unwrap();
    // non-vacuous: complex above threshold with a sizeable imaginary part
    assert!(f(&t, "expected_order0_im_abs") > 1e-1 * f(&t, "expected_order0_abs"));
    assert!(f(&t, "rel_order_m1") < 1e-10, "{t}");
    assert!(f(&t, "rel_order_0") < 1e-8, "{t}");
    assert!(f(&t, "abs_orders_m3_m2") == 0.0, "{t}");
    assert!(f(&t, "wrong_sheet_rel_order_0") > 1e-2, "{t}");
    assert!(f(&t, "wrong_mass_rel_order_0") > 1e-2, "{t}");
}

#[test]
fn invalid_inputs_are_errors_not_panics() {
    let long = format!("NL1v1 {}/1 -13/3 -44/13 -44/9 -67/11 1\n", "9".repeat(5000));
    let bad: Vec<String> = vec![
        "".into(),
        "\n".into(),
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\r\n".into(),
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1 \n".into(),
        "NL1v1 nan/1 -13/3 -44/13 -44/9 -67/11 1\n".into(),
        "NL1v1 inf/1 -13/3 -44/13 -44/9 -67/11 1\n".into(),
        "NL1v1 1/0 -13/3 -44/13 -44/9 -67/11 1\n".into(),
        "NL1v1 0/0 -13/3 -44/13 -44/9 -67/11 1\n".into(),
        "NL1v1 -0/1 -13/3 -44/13 -44/9 -67/11 1\n".into(),
        "NL1v1 171/-11 -13/3 -44/13 -44/9 -67/11 1\n".into(),
        "NL1v1 171.0/11 -13/3 -44/13 -44/9 -67/11 1\n".into(),
        "NL1v1 1e3/1 -13/3 -44/13 -44/9 -67/11 1\n".into(),
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 +1\n".into(),
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n".replace('3', "\u{663}"),
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\u{0}\n".into(),
        "NL1v1 171/11 13/3 44/13 44/9 67/11 1\n".into(),
        "NL1v1 -171/11 -13/3 -44/13 -44/9 -67/11 1\n".into(),
        "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 0\n".into(),
        long,
    ];
    for b in &bad {
        let r = std::panic::catch_unwind(|| (hepkit_q11::check_input(b), hepkit_q11::evaluate(b)));
        let (c, e) = r.unwrap_or_else(|_| panic!("panic on {b:?}"));
        assert!(c.is_err(), "check_input accepted {b:?}");
        assert!(e.is_err(), "evaluate accepted {b:?}");
    }
    assert!(hepkit_q11::check_input(A).is_ok());
    assert!(hepkit_q11::check_input(B).is_ok());
}

#[test]
fn cli_rejects_invalid_input_and_flags() {
    use std::io::Write;
    use std::process::{Command, Stdio};
    let exe = env!("CARGO_BIN_EXE_hepkit-q11");
    let run = |args: &[&str], input: &[u8]| -> (i32, String, String) {
        let mut c = Command::new(exe).args(args).stdin(Stdio::piped()).stdout(Stdio::piped()).stderr(Stdio::piped()).spawn().unwrap();
        c.stdin.take().unwrap().write_all(input).ok();
        let o = c.wait_with_output().unwrap();
        (o.status.code().unwrap_or(-1), String::from_utf8_lossy(&o.stdout).into(), String::from_utf8_lossy(&o.stderr).into())
    };
    for inp in [&b"NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1"[..], b"NL1v1 1/1 -13/3 -44/13 -44/9 -67/11 1\n", b"\xff\xfe\n", &[b'x'; 10000][..]] {
        let (rc, out, err) = run(&[], inp);
        assert_eq!(rc, 2, "{err}");
        assert!(out.is_empty());
        assert!(err.contains("ERROR"));
    }
    let (rc, out, _) = run(&["--bogus"], A.as_bytes());
    assert_eq!(rc, 2);
    assert!(out.is_empty());
    // the library and the CLI report the same validation message
    let bad = "NL1v1 1/1 -13/3 -44/13 -44/9 -67/11 1\n";
    let lib = hepkit_q11::check_input(bad).unwrap_err();
    let (_, _, err) = run(&[], bad.as_bytes());
    assert!(err.contains(&lib), "{err} vs {lib}");
}
