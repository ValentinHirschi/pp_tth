//! In-process elementary supply, key binding, and refusal controls on tampered supply objects.
//! Every tampered object below is a NEGATIVE CONTROL ONLY (deliberately invalid); none is used for results.
use serde_json::{Value, json};
use qqlive_lower::{elementary, event, graft, lower, masters, support::Clock};
use symbolica::domains::float::{Complex, Float};

const A: &str = "NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1\n";
const B: &str = "NL1v1 3431/220 -841/192 -603/182 -119/24 -5327/880 1\n";

fn edit(text: &str, f: impl FnOnce(&mut Value)) -> String {
    let mut v: Value = serde_json::from_str(text).unwrap();
    f(&mut v);
    serde_json::to_string(&v).unwrap()
}

fn rows(v: &mut Value) -> &mut Vec<Value> {
    v["rows"].as_array_mut().unwrap()
}

fn row_pos(v: &Value, j: u64, k: i64) -> usize {
    v["rows"].as_array().unwrap().iter().position(|r| r[0] == json!(j) && r[1] == json!(k)).unwrap()
}

fn neg(s: &str) -> String {
    if let Some(r) = s.strip_prefix('-') { r.to_string() } else { format!("-{s}") }
}

#[test]
fn key_binding_and_spoofed_bases() {
    let b = masters::Boundary::load().unwrap();
    let m = elementary::check_binding(&b).expect("binding of columns 0..=10");
    assert_eq!(m["columns_0_10_key_sha256"].as_object().unwrap().len(), 11);
    for (i, j) in [(1, 2), (8, 10), (2, 7), (0, 11)] {
        let mut s = masters::Boundary::load().unwrap();
        s.columns.swap(i, j);
        assert!(elementary::check_binding(&s).is_err(), "swapped columns {i},{j} accepted");
    }
    let mut s = masters::Boundary::load().unwrap();
    s.meta["ordered_keys_sha256"] = json!("0".repeat(64));
    assert!(elementary::check_binding(&s).is_err(), "spoofed list hash accepted");
}

#[test]
fn supply_exact_demand_and_refusals() {
    let ev = event::parse_line(A).unwrap();
    let mut clk = Clock::new();
    let base = lower::compute_base(&ev, &mut clk, &lower::Options::default()).unwrap();
    assert!(!base.graft_meta.is_null(), "in-process supply always active");
    let expect: Vec<(usize, i32)> = [0, 1, 2, 3, 4, 5, 6, 7, 10].iter().map(|&j| (j, 2)).collect();
    assert_eq!(base.missing_want, expect, "demand at A");
    let cs = lower::chart_strings(&ev);
    let evh = ev.line_sha256.clone();
    let need = base.need_want.clone();
    let series = base.tr.series.clone();
    let demand = base.missing_want.clone();
    lower::with_setup(|s| {
        let bnd = &s.boundary;
        let keys = bnd.meta["ordered_keys_sha256"].as_str().unwrap().to_string();
        let verify = |text: &str| -> Result<Value, String> { elementary::verify_object(text, A, &evh, 1, &cs, &demand, bnd, &series, &need) };
        let accept = |text: &str| -> Result<Value, String> {
            let m = graft::parse_text(text)?;
            let g = m.get(&evh).ok_or("object for another event")?;
            if m.len() != 1 {
                return Err("several objects".into());
            }
            graft::apply(g, &evh, &keys, &cs, &need, &series).map(|(_, meta)| meta)
        };
        // genuine
        let (text, meta, _) = elementary::generate(A, &evh, 1, &cs, &demand, bnd, &series)?;
        assert_eq!(meta["columns"], json!([0, 1, 2, 3, 4, 5, 6, 7, 10]));
        let am = accept(&text).expect("genuine object accepted");
        verify(&text).expect("genuine object verified");
        assert!(am["overlap_max_ratio"].as_f64().unwrap() <= 1.0);
        let (g, _, _) = elementary::supply(A, &evh, 1, &cs, &demand, bnd, &series)?;
        assert_eq!(g.cells.len(), 36);
        let (aug, _) = graft::apply(&g, &evh, &keys, &cs, &need, &series)?;
        assert!(masters::missing_cells(&need, &aug).is_empty(), "demand fully met");
        assert!(masters::missing_cells(&need, &series).len() == 9, "original transported series unchanged (9 holes)");
        // repeat in the same process: byte-identical object (shared context, no event cache)
        let (text2, _, _) = elementary::generate(A, &evh, 1, &cs, &demand, bnd, &series)?;
        assert_eq!(text, text2);

        // generation refusals: wrong/malformed event, orientation, chart, selection, structural zero
        let bad_gen: Vec<(&str, Result<(String, Value, Value), String>)> = vec![
            ("other event line", elementary::generate(B, &evh, 1, &cs, &demand, bnd, &series)),
            ("malformed line", elementary::generate("NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1", &evh, 1, &cs, &demand, bnd, &series)),
            ("orientation", elementary::generate(A, &evh, -1, &cs, &demand, bnd, &series)),
            ("chart", elementary::generate(A, &evh, 1, &{ let mut c = cs.clone(); c[1] = "16/1".into(); c }, &demand, bnd, &series)),
            ("non-elementary column", elementary::generate(A, &evh, 1, &cs, &[(11, 2)], bnd, &series)),
            ("order above +2", elementary::generate(A, &evh, 1, &cs, &[(1, 3)], bnd, &series)),
            ("negative order", elementary::generate(A, &evh, 1, &cs, &[(1, -1)], bnd, &series)),
            ("empty demand", elementary::generate(A, &evh, 1, &cs, &[], bnd, &series)),
            ("structural zero", {
                let mut t = series.clone();
                t[3].coefficients.insert(-2, Complex::new(Float::with_val(320, 1e-3), Float::with_val(320, 0.0)));
                elementary::generate(A, &evh, 1, &cs, &demand, bnd, &t)
            }),
        ];
        for (what, r) in bad_gen {
            assert!(r.is_err(), "generation accepted: {what}");
        }
        // demand-selection: a smaller demand yields exactly those columns, refused by apply as not the exact demand
        let (sub, m2, _) = elementary::generate(A, &evh, 1, &cs, &demand[..3], bnd, &series)?;
        assert_eq!(m2["columns"], json!([0, 1, 2]));
        assert!(accept(&sub).is_err(), "partial demand accepted");

        // tampered objects (NEGATIVE CONTROLS ONLY)
        let (btext, _, _) = elementary::generate(B, &event::sha256_hex(B.as_bytes()), 1, &lower::chart_strings(&event::parse_line(B).unwrap()), &demand, bnd, &series)?;
        let p = |j, k| row_pos(&serde_json::from_str(&text).unwrap(), j, k);
        let cases: Vec<(&str, String)> = vec![
            ("stale: B object", btext.clone()),
            ("spoofed event hash on B object", edit(&btext, |v| v["event_sha256"] = json!(evh))),
            ("wrong ordered keys hash", edit(&text, |v| v["ordered_keys_sha256"] = json!("1".repeat(64)))),
            ("wrong chart", edit(&text, |v| v["chart_exact"][2] = json!("-1/1"))),
            ("missing +2 row", edit(&text, |v| { let i = row_pos(v, 10, 2); rows(v).remove(i); })),
            ("duplicated row", edit(&text, |v| { let r = v["rows"][0].clone(); rows(v).push(r); })),
            ("extra non-demanded +2 cell", edit(&text, |v| { let mut r = v["rows"][p(10, 2)].clone(); r[0] = json!(8); rows(v).push(r); })),
            ("row for index outside basis", edit(&text, |v| { let mut r = v["rows"][p(1, 2)].clone(); r[0] = json!(40); rows(v).push(r); })),
            ("order labels 0<->1 swapped", edit(&text, |v| { let (a, b) = (p(2, 0), p(2, 1)); v["rows"][a][1] = json!(1); v["rows"][b][1] = json!(0); })),
            ("sign of Re eps^-1 flipped", edit(&text, |v| { let i = p(1, -1); let s = v["rows"][i][2].as_str().unwrap().to_string(); v["rows"][i][2] = json!(neg(&s)); })),
            ("sheet: Im eps^0 conjugated", edit(&text, |v| { let i = p(1, 0); let s = v["rows"][i][3].as_str().unwrap().to_string(); v["rows"][i][3] = json!(neg(&s)); })),
            ("columns swapped", edit(&text, |v| { for r in rows(v) { if r[0] == json!(4) { r[0] = json!(5) } else if r[0] == json!(5) { r[0] = json!(4) } } })),
            ("zero error", edit(&text, |v| v["rows"][p(3, 2)][4] = json!("0"))),
            ("negative error", edit(&text, |v| v["rows"][p(3, 2)][5] = json!("-1e-50"))),
            ("non-finite value", edit(&text, |v| v["rows"][p(3, 2)][2] = json!("NaN"))),
            ("numeric instead of string", edit(&text, |v| v["rows"][p(3, 2)][2] = json!(0.5))),
            ("extra object key", edit(&text, |v| v["note"] = json!("x"))),
            ("wrong schema", edit(&text, |v| v["schema"] = json!("sr23-qq-lower/graft/0"))),
            ("empty source", edit(&text, |v| v["source"] = json!(" "))),
            ("two objects (A twice)", format!("{text}\n{text}")),
        ];
        for (what, t) in &cases {
            assert!(accept(t).is_err(), "tampered object accepted by the rules: {what}");
            assert!(verify(t).is_err(), "tampered object verified: {what}");
        }
        // tampering the rules alone cannot see (no transported overlap above +1, or within the overlap tolerance):
        // refused only because the object differs from the in-process generation
        let scale = |s: &str| -> String { let x: f64 = s.parse().unwrap(); format!("{:e}", x * (1.0 + 1e-9)) };
        let silent: Vec<(&str, String)> = vec![
            ("+2 Re sign flipped", edit(&text, |v| { let i = p(1, 2); let s = v["rows"][i][2].as_str().unwrap().to_string(); v["rows"][i][2] = json!(neg(&s)); })),
            ("+2 Im sign flipped", edit(&text, |v| { let i = p(6, 2); let s = v["rows"][i][3].as_str().unwrap().to_string(); v["rows"][i][3] = json!(neg(&s)); })),
            ("+2 Re scaled by 1+1e-9", edit(&text, |v| { let i = p(10, 2); let s = v["rows"][i][2].as_str().unwrap().to_string(); v["rows"][i][2] = json!(scale(&s)); })),
            ("+2 errRe inflated x10", edit(&text, |v| { let i = p(0, 2); let s = v["rows"][i][4].as_str().unwrap().to_string(); v["rows"][i][4] = json!(format!("{:e}", s.parse::<f64>().unwrap() * 10.)); })),
            ("+2 errIm deflated /10", edit(&text, |v| { let i = p(2, 2); let s = v["rows"][i][5].as_str().unwrap().to_string(); v["rows"][i][5] = json!(format!("{:e}", s.parse::<f64>().unwrap() / 10.)); })),
            ("-1 overlap errRe inflated x1e6", edit(&text, |v| { let i = p(4, -1); let s = v["rows"][i][4].as_str().unwrap().to_string(); v["rows"][i][4] = json!(format!("{:e}", s.parse::<f64>().unwrap() * 1e6)); })),
            ("+1 overlap shifted within tolerance", edit(&text, |v| { let i = p(5, 1); let s = v["rows"][i][2].as_str().unwrap().to_string(); v["rows"][i][2] = json!(scale(&s)); })),
            ("+2 rows of columns 4 and 5 swapped", edit(&text, |v| { let (a, b) = (p(4, 2), p(5, 2)); v["rows"][a][0] = json!(5); v["rows"][b][0] = json!(4); })),
        ];
        for (what, t) in &silent {
            assert_ne!(t, &text, "{what}: edit did nothing");
            assert!(verify(t).is_err(), "tampered object verified: {what}");
        }
        // why no external object is trusted: the rules alone accept a +2 sign flip (no overlap exists there)
        assert!(accept(&silent[0].1).is_ok(), "documented rule limitation changed");
        Ok(())
    })
    .unwrap();
}

#[test]
fn full_evaluation_is_strict_and_reusable() {
    let ctx = qmake();
    let out = ctx.evaluate(A).expect("A evaluates");
    let v: Value = serde_json::from_str(&out).unwrap();
    assert_eq!(v["schema"], json!("qqlive-lower/1"));
    assert_eq!(v["status"], json!("diagnostic"));
    assert!(lower::first_null(&v, "").is_none(), "null in output");
    assert!(!out.contains("NaN") && !out.contains("inf"), "non-finite in output");
    assert_eq!(v["provenance"]["projection_master_order_sha256"], json!(qqbar_elementary::graft::BANK_ORDERED_KEYS_SHA256));
    assert_eq!(v["provenance"]["elementary"]["columns"], json!([0, 1, 2, 3, 4, 5, 6, 7, 10]));
    // changed event with the same context, then the first event again: values (all non-error fields) repeat exactly
    let outb = ctx.evaluate(B).expect("B evaluates");
    assert_ne!(outb, out);
    let again: Value = serde_json::from_str(&ctx.evaluate(A).unwrap()).unwrap();
    for key in ["born", "one_loop_projections_bare_2<B|X>", "bare_pole_prediction", "uv_addition", "bn_ir", "one_loop_square_n_l1", "hard_cross_finite"] {
        assert_eq!(values_only(&v[key]), values_only(&again[key]), "repeat changed values in {key}");
    }
    // refusals at the library entry
    assert!(ctx.evaluate("NL1v1 171/11 -13/3 -44/13 -44/9 -67/11 1").is_err(), "no LF accepted");
    assert!(ctx.evaluate("NL1v1 7/2 -13/3 -44/13 -44/9 -67/11 1\n").is_err(), "below threshold accepted");
}

fn qmake() -> qqlive_lower::Context {
    qqlive_lower::Context::new().expect("context")
}

/// Values without the uncertainty entries (tuples [Re, Im, errRe, errIm] -> [Re, Im]; pairs [v, err] -> [v]).
fn values_only(v: &Value) -> Value {
    match v {
        Value::Array(a) if a.len() == 4 && a.iter().all(|x| x.is_string()) => json!([a[0], a[1]]),
        Value::Array(a) if a.len() == 2 && a.iter().all(|x| x.is_string()) => json!([a[0]]),
        Value::Array(a) => Value::Array(a.iter().map(values_only).collect()),
        Value::Object(m) => Value::Object(m.iter().map(|(k, x)| (k.clone(), values_only(x))).collect()),
        x => x.clone(),
    }
}
