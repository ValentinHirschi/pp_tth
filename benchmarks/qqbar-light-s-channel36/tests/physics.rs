//! Physics, guard and CLI tests. Inputs: only this package's fixtures/ and the cited files of the same
//! repository (repository root = this package's directory/../..):
//!   benchmarks/qqbar-light-gluon-polarization14/forms.json, benchmarks/qqbar-incoming-nonabelian/coeffs.json,
//!   benchmarks/qqbar-bridge-partners/fixtures/{archived-point,authors1tev-point}.json
use q36::alg::*;
use q36::event::{self, NormArgs};
use q36::kin::*;
use q36::phys::*;
use serde_json::{json, Value};
use std::process::Command;
use symbolica::prelude::*;

fn pkg() -> String {
    env!("CARGO_MANIFEST_DIR").to_string()
}
fn repo() -> String {
    format!("{}/../..", pkg())
}
fn fx(name: &str) -> Vec<u8> {
    std::fs::read(format!("{}/fixtures/{name}", pkg())).unwrap()
}
fn anchor(name: &str) -> Vec<u8> {
    std::fs::read(format!("{}/benchmarks/qqbar-bridge-partners/fixtures/{name}", repo())).unwrap()
}
fn nargs(name: &str, mt: &str, mh: &str, chart: Option<(&str, &str)>, scales: &[(&str, &str)]) -> NormArgs {
    NormArgs {
        name: name.into(),
        channel: "qqbar->ttH".into(),
        units: "GeV".into(),
        roles: ["q", "qbar", "t", "tbar", "H"].iter().map(|s| s.to_string()).collect(),
        mt_key: mt.into(),
        mh_key: mh.into(),
        momenta_key: if chart.is_none() { Some("momenta_GeV".into()) } else { None },
        chart: chart.map(|(a, b)| (a.to_string(), b.to_string())),
        scales: scales.iter().map(|(a, b)| (a.to_string(), b.to_string())).collect(),
    }
}
fn norm(raw: &[u8], a: &NormArgs) -> Result<Value, String> {
    event::normalize(raw, "raw.json", a).map(|x| x.0)
}
fn e683() -> Value {
    norm(&fx("E683-raw.json"), &nargs("E683", "top_mass", "higgs_mass", None, &[("mu=mt", "mt2"), ("mu2=1GeV2", "1")])).unwrap()
}
fn reread(v: &Value) -> Result<(Value, Event), String> {
    event::read_normalized(&serde_json::to_vec(v).unwrap()).map(|x| (x.0, x.1))
}
fn rebind(mut v: Value) -> Value {
    let b = event::binding(&v);
    v["event_binding_sha256"] = json!(b);
    v
}
fn code(r: Result<(Value, Event), String>) -> String {
    let e = r.err().expect("must be rejected");
    e[6..e.find(']').unwrap()].to_string()
}
fn setq(v: &mut Value, i: usize, mu: usize, x: Rational) {
    v["momenta_GeV"][i][mu] = json!(format!("{}", x));
}
fn getq(v: &Value, i: usize, mu: usize) -> Rational {
    parse_q(v["momenta_GeV"][i][mu].as_str().unwrap()).unwrap()
}

#[test]
fn anchors_normalize_and_pass_guards() {
    let a = norm(&anchor("archived-point.json"), &nargs("archived", "mt_GeV", "mh_GeV", None, &[("mu=mt", "mt2"), ("mu2=1GeV2", "1")])).unwrap();
    let b = norm(&anchor("authors1tev-point.json"), &nargs("authors1tev", "mt_GeV", "mh_GeV", None, &[("mu=mt", "mt2"), ("mu2=30625", "30625"), ("mu2=1GeV2", "1")])).unwrap();
    assert!(reread(&a).is_ok() && reread(&b).is_ok() && reread(&e683()).is_ok());
    // authors: mt2 (binary64 175.00000000000017^2) and the literal 30625 are distinct, both explicit
    let (_, ev) = reread(&b).unwrap();
    assert_eq!(ev.scales.len(), 3);
    assert!(ev.scales[0].2 != ev.scales[1].2);
    assert_eq!(ev.scales[1].2, q(30625));
    assert!(ev.scales[0].2 > q(30625));
    assert_eq!(a["schema"], json!("qqbar-light-s-channel36/event/1"));
}

#[test]
fn chart_unit_rules_exact_decimal_and_binary64() {
    // binary64 file mass 173.3 with the exact decimal unit "173.3": accepted as binary64-nearest
    let v = norm(&fx("E683-raw.json"), &nargs("E683c", "top_mass", "higgs_mass", Some(("chart_exact", "173.3")), &[("mu=mt", "mt2")])).unwrap();
    assert_eq!(v["chart"]["unit_rule"], json!("binary64-nearest"));
    assert!(v["handedness"]["levi_civita_det_p1p2p3p4_sign"].is_null());
    let (_, evc) = reread(&v).unwrap();
    let u = parse_q("173.3").unwrap();
    assert_eq!(evc.scales[0].2, u.clone() * &u);
    assert_eq!(evc.mt, u);
    // exact decimal string file mass "173.3" (previously refused in chart mode): accepted as exact
    let w = norm(&fx("E683-decimal-mass-raw.json"), &nargs("E683dc", "top_mass", "higgs_mass", Some(("chart_exact", "173.3")), &[("mu=mt", "mt2")])).unwrap();
    assert_eq!(w["chart"]["unit_rule"], json!("exact"));
    assert_eq!(reread(&w).unwrap().1.mt, u);
    assert_eq!(w["raw_source"]["number_encoding"], json!("decimal-exact"));
    // decimal string mass, momenta route
    let m = norm(&fx("E683-decimal-mass-raw.json"), &nargs("E683d", "top_mass", "higgs_mass", None, &[("mu=mt", "mt2")])).unwrap();
    assert_eq!(m["mt_GeV"], json!("1733/10"));
    assert_eq!(m["raw_source"]["number_encoding"], json!("binary64-exact+decimal-exact"));
    // a nearby decimal that does not round to the file mass, and non-decimal unit spellings, are refused
    for bad in ["173.30000001", "1733/10", "1.733e2", "173.4"] {
        let r = norm(&fx("E683-raw.json"), &nargs("E683c", "top_mass", "higgs_mass", Some(("chart_exact", bad)), &[("mu=mt", "mt2")]));
        assert!(r.unwrap_err().starts_with("GUARD[chart]"), "{bad}");
    }
    let r = norm(&fx("E683-decimal-mass-raw.json"), &nargs("E683dc", "top_mass", "higgs_mass", Some(("chart_exact", "173.30000000000001")), &[("mu=mt", "mt2")]));
    assert!(r.unwrap_err().starts_with("GUARD[chart]"), "an exact decimal file mass admits only the exact unit");
    let mut x = v.clone();
    x["chart"]["s_t13_t14_t23_t24"][1] = json!("5");
    let c = code(reread(&rebind(x)));
    assert!(c == "physical" || c == "denominator", "{c}");
    for (k, val) in [("unit_mt_GeV", json!("1733/10000")), ("h", json!("1/2")), ("unit_rule", json!("exact"))] {
        let mut x = v.clone();
        x["chart"][k] = val;
        assert_eq!(code(reread(&rebind(x))), "chart", "{k}");
    }
}

#[test]
fn nearest_binary64_is_exact() {
    let t = parse_q("173.3").unwrap();
    assert_eq!(event::nearest_binary64(&t).unwrap(), Rational::try_from(173.3f64).unwrap());
    let h = parse_q("0.1").unwrap();
    assert_eq!(event::nearest_binary64(&h).unwrap(), Rational::try_from(0.1f64).unwrap());
}

#[test]
fn rational_strings_are_not_labelled_decimal() {
    let mut r: Value = serde_json::from_slice(&fx("E683-decimal-mass-raw.json")).unwrap();
    r["top_mass"] = json!("1733/10");
    let v = norm(&serde_json::to_vec(&r).unwrap(), &nargs("x", "top_mass", "higgs_mass", None, &[("mu=mt", "mt2")])).unwrap();
    assert_eq!(v["raw_source"]["number_encoding"], json!("binary64-exact+decimal-exact+rational-exact"));
}

#[test]
fn raw_vs_normalized_and_repeated() {
    let a = nargs("E683", "top_mass", "higgs_mass", None, &[("mu=mt", "mt2"), ("mu2=1GeV2", "1")]);
    let (n1, e1, v1) = event::normalize(&fx("E683-raw.json"), "raw.json", &a).unwrap();
    let (n2, _, _) = event::normalize(&fx("E683-raw.json"), "raw.json", &a).unwrap();
    assert_eq!(serde_json::to_vec(&n1).unwrap(), serde_json::to_vec(&n2).unwrap());
    let (n3, e3, v3) = event::read_normalized(&serde_json::to_vec_pretty(&n1).unwrap()).unwrap();
    assert_eq!(n3, n1);
    assert_eq!(v3, v1);
    assert_eq!(e3.d, e1.d);
    assert_eq!(e3.mt, e1.mt);
    // the event binding covers the Higgs: changing only m_H (and nothing else) changes the binding or is refused
    let mut r: Value = serde_json::from_slice(&fx("E683-raw.json")).unwrap();
    r["higgs_mass"] = json!(125.5);
    let e = event::normalize(&serde_json::to_vec(&r).unwrap(), "raw.json", &a).unwrap_err();
    assert!(e.starts_with("GUARD[onshell]"), "{e}");
}

#[test]
fn guards_one_at_a_time() {
    let v = e683();
    // on-shell but non-conserving: exact rotation of the Higgs 3-momentum about z
    let mut x = v.clone();
    let (px, py) = (getq(&x, 4, 1), getq(&x, 4, 2));
    setq(&mut x, 4, 1, px.clone() * &qq(3, 5) - &(py.clone() * &qq(4, 5)));
    setq(&mut x, 4, 2, px * &qq(4, 5) + &(py * &qq(3, 5)));
    assert_eq!(code(reread(&rebind(x))), "conservation");
    // negative energy with the same p^2
    let mut x = v.clone();
    let e = getq(&x, 2, 0);
    setq(&mut x, 2, 0, -e);
    assert_eq!(code(reread(&rebind(x))), "energy");
    // threshold
    let mut x = v.clone();
    for i in 0..2 {
        for mu in 0..4 {
            let c = getq(&x, i, mu);
            setq(&mut x, i, mu, c * &qq(1, 10));
        }
    }
    assert_eq!(code(reread(&rebind(x))), "threshold");
    // off shell
    let mut x = v.clone();
    let e = getq(&x, 2, 0);
    setq(&mut x, 2, 0, e * &qq(1001, 1000));
    assert_eq!(code(reread(&rebind(x))), "onshell");
    // declarations
    for (k, val, want) in [("units", json!("TeV"), "units"), ("channel", json!("gg->ttH"), "channel"), ("roles", json!(["q", "qbar", "tbar", "t", "H"]), "roles"), ("scales", json!([]), "scale")] {
        let mut x = v.clone();
        x[k] = val;
        assert_eq!(code(reread(&rebind(x))), want, "{k}");
    }
    let mut x = v.clone();
    x["extra"] = json!(0);
    assert_eq!(code(reread(&rebind(x))), "unknownkey");
    let mut x = v.clone();
    x["name"] = json!("other");
    assert_eq!(code(reread(&x)), "binding");
    // duplicate key in the raw bytes
    let s = String::from_utf8(serde_json::to_vec(&v).unwrap()).unwrap().replacen("{", "{\"units\":\"GeV\",", 1);
    assert!(event::read_normalized(s.as_bytes()).unwrap_err().starts_with("GUARD[dupkey]"));
    // no implicit scale
    let r = norm(&fx("E683-raw.json"), &nargs("E683", "top_mass", "higgs_mass", None, &[]));
    assert!(r.unwrap_err().starts_with("GUARD[scale]"));
    let r = norm(&fx("E683-raw.json"), &nargs("E683", "top_mass", "higgs_mass", None, &[("x", "-1")]));
    assert!(r.unwrap_err().starts_with("GUARD[scale]"));
    // declarations that do not match the only supported channel/units/roles
    let mut a = nargs("E683", "top_mass", "higgs_mass", None, &[("mu=mt", "mt2")]);
    a.units = "TeV".into();
    assert!(norm(&fx("E683-raw.json"), &a).unwrap_err().starts_with("GUARD[units]"));
    let mut a = nargs("E683", "top_mass", "higgs_mass", None, &[("mu=mt", "mt2")]);
    a.roles = ["qbar", "q", "t", "tbar", "H"].iter().map(|s| s.to_string()).collect();
    assert!(norm(&fx("E683-raw.json"), &a).unwrap_err().starts_with("GUARD[roles]"));
}

#[test]
fn denominator_guard_on_crafted_dot_matrix() {
    let (_, mut ev) = reread(&e683()).unwrap();
    // move p3.p5 so that (p3+p5)^2 - m_t^2 = 2 p3.p5 + m_H^2 <= 0 (other entries untouched)
    let x = -(ev.mh2.clone() * &qq(1, 2));
    ev.d[2][4] = x.clone();
    ev.d[4][2] = x;
    ev.p = None;
    let e = event::validate(&ev).unwrap_err();
    assert!(e.starts_with("GUARD[denominator]"), "{e}");
}

#[test]
fn parity_image_same_born_opposite_handedness() {
    let v = e683();
    let mut x = v.clone();
    for i in 0..5 {
        let y = getq(&x, i, 2);
        setq(&mut x, i, 2, -y);
    }
    let s = v["handedness"]["levi_civita_det_p1p2p3p4_sign"].as_i64().unwrap();
    assert!(s != 0);
    x["handedness"]["levi_civita_det_p1p2p3p4_sign"] = json!(-s);
    let x = rebind(x);
    let (_, ep) = reread(&x).unwrap();
    let (_, e0) = reread(&v).unwrap();
    let bp = born_polys();
    assert_eq!(born_exact(&bp, &ep), born_exact(&bp, &e0));
    assert_ne!(x["event_binding_sha256"], v["event_binding_sha256"]);
    // claiming the wrong handedness is rejected
    let mut w = v.clone();
    w["handedness"]["levi_civita_det_p1p2p3p4_sign"] = json!(-s);
    assert_eq!(code(reread(&rebind(w))), "binding");
}

#[test]
fn born_trace_equals_matrix_route() {
    for raw in ["E683-raw.json", "D683x-raw.json"] {
        let (mk, hk) = if raw.starts_with("D") { ("mt_GeV", "mh_GeV") } else { ("top_mass", "higgs_mass") };
        let v = norm(&fx(raw), &nargs("x", mk, hk, None, &[("mu=mt", "mt2")])).unwrap();
        let (_, ev) = reread(&v).unwrap();
        let bp = born_polys();
        let ex = born_exact(&bp, &ev);
        let m = born_matrix(&ev, 256).unwrap();
        for k in 0..2 {
            let z = Float::with_val(256, 0).from_rational(&ex[k]);
            let r = ((m[k].re.clone() - &z) / z.clone()).to_f64().abs();
            assert!(r <= 1e-60, "{raw} {r}");
        }
    }
}

#[test]
fn partition_is_24_units_each_id_once() {
    let p = partition_json();
    let o = p.as_object().unwrap();
    assert_eq!(o.len(), N_GROUPED_UNITS);
    let mut ids: Vec<&str> = o.values().flat_map(|v| v.as_array().unwrap().iter().map(|x| x.as_str().unwrap())).collect();
    ids.sort();
    let n = ids.len();
    ids.dedup();
    assert_eq!((n, ids.len()), (36, 36));
}

#[test]
fn coefficient_inputs_pinned_by_relative_path() {
    let mut fr = vec![];
    assert!(load_inputs(&repo(), &mut fr).is_ok());
    assert_eq!(fr.len(), 2);
    assert!(fr[0].starts_with("benchmarks/qqbar-light-gluon-polarization14/forms.json sha256="));
    let e = load_inputs(&format!("{}/fixtures", pkg()), &mut vec![]).err().unwrap();
    assert!(e.starts_with("GUARD[input]"), "{e}");
}

#[test]
fn physics_mutations_precision_and_frozen_e683() {
    let su = setup(&repo(), 256, false).unwrap();
    let su2 = setup(&repo(), 128, false).unwrap();
    assert_eq!(su.units.len(), N_GROUPED_UNITS);
    let (_, ev) = reread(&e683()).unwrap();
    let mus: Vec<(&str, Rational)> = ev.scales.iter().map(|(l, _, x)| (l.as_str(), x.clone())).collect();
    let r = evaluate(&su, &ev, &mus, Mut::None, false);
    let r2 = evaluate(&su2, &ev, &mus, Mut::None, false);
    let t = |r: &EventResult| r.charts["mu=mt|raw"]["group:all36"].clone();
    // frozen before this package's first run (inherited from the previous candidate's E683 output)
    let e0 = &t(&r)[4];
    assert_eq!(fstr(&e0.re), "2.18692692494021519717309189945e-6");
    assert_eq!(fstr(&e0.im), "5.27507460830916863029053589158e-6");
    let scale = |s: &Ser| s.iter().take(5).map(|c| c.re.to_f64().abs().max(c.im.to_f64().abs())).fold(0f64, f64::max);
    let diff = |a: &Ser, b: &Ser| a.iter().zip(b.iter()).map(|(x, y)| (x.re.to_f64() - y.re.to_f64()).abs().max((x.im.to_f64() - y.im.to_f64()).abs())).fold(0f64, f64::max) / scale(a);
    assert!(diff(&t(&r), &t(&r2)) <= 1e-14); // binary64 view of a <= 1e-30 agreement
    for m in [Mut::Branch, Mut::Conj, Mut::ColourSignG2, Mut::OverallSign, Mut::Scale2, Mut::OrderShift, Mut::ExpTwice] {
        let rm = evaluate(&su, &ev, &mus, m, false);
        let d = diff(&t(&r), &t(&rm)).max(diff(&r.charts["mu=mt|exp"]["group:all36"], &rm.charts["mu=mt|exp"]["group:all36"]));
        assert!(d > 1e-6, "{m:?} undetected {d}");
    }
    let rm = evaluate(&su, &ev, &mus, Mut::BornSwapUnit, false);
    assert!(diff(&r.charts["mu=mt|raw"]["unit:vertex_A/t"], &rm.charts["mu=mt|raw"]["unit:vertex_A/t"]) > 1e-6);
    // repeated evaluation of the same event is bit-identical
    let r3 = evaluate(&su, &ev, &mus, Mut::None, false);
    assert_eq!(ser_json(&t(&r)), ser_json(&t(&r3)));
    // eps^-4 exact zero in every unit; D086/D087 units identically zero (assumptions, checked)
    for u in &su.units {
        assert!(u.exact[0].is_zero(), "{}", u.key);
        if u.key.starts_with("pol_tadpole") {
            assert!(u.exact.iter().all(|x| x.is_zero()));
        }
    }
}

// ------------------------------------------------------------------ CLI (the built executable)
fn tmpdir(tag: &str) -> String {
    let d = format!("{}/q36-cli-{tag}-{}", env!("CARGO_TARGET_TMPDIR"), std::process::id());
    std::fs::create_dir_all(&d).unwrap();
    d
}
fn q36(args: &[&str]) -> (i32, String, String) {
    q36_in(&pkg(), args)
}
/// run the built executable with an explicit working directory
fn q36_in(cwd: &str, args: &[&str]) -> (i32, String, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_q36")).current_dir(cwd).args(args).output().unwrap();
    (o.status.code().unwrap_or(-1), String::from_utf8_lossy(&o.stdout).into(), String::from_utf8_lossy(&o.stderr).into())
}
fn read_v(path: &str) -> Value {
    serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap()
}
fn e683_args<'a>(raw: &'a str) -> Vec<&'a str> {
    vec!["--raw", raw, "--name", "E683", "--channel", "qqbar->ttH", "--units", "GeV", "--roles", "q,qbar,t,tbar,H", "--mt-key", "top_mass", "--mh-key", "higgs_mass", "--momenta-key", "momenta_GeV", "--mu2", "mu=mt:mt2", "--mu2", "mu2=1GeV2:1"]
}
fn fingerprint(path: &str) -> Value {
    let mut v: Value = serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
    let o = v.as_object_mut().unwrap();
    o.remove("timing");
    o.remove("event_stage_seconds");
    v
}

#[test]
fn cli_run_equals_normalize_then_eval_and_refuses_overrides() {
    let d = tmpdir("run");
    let raw = format!("{}/fixtures/E683-raw.json", pkg());
    let rp = repo();
    let (ev1, out1, ev2, out2) = (format!("{d}/e1.json"), format!("{d}/o1.json"), format!("{d}/e2.json"), format!("{d}/o2.json"));
    let mut a = vec!["run", "--repo", rp.as_str(), "--prec", "256"];
    a.extend(e683_args(&raw));
    a.extend(["--event-out", ev1.as_str(), "--out", out1.as_str()]);
    let (c, _, e) = q36(&a);
    assert_eq!(c, 0, "{e}");
    let mut b = vec!["normalize"];
    b.extend(e683_args(&raw));
    b.extend(["--event-out", ev2.as_str()]);
    assert_eq!(q36(&b).0, 0);
    assert_eq!(std::fs::read(&ev1).unwrap(), std::fs::read(&ev2).unwrap());
    let (c, _, e) = q36(&["eval", "--repo", rp.as_str(), "--prec", "256", "--event", ev2.as_str(), "--out", out2.as_str()]);
    assert_eq!(c, 0, "{e}");
    let (f1, f2) = (fingerprint(&out1), fingerprint(&out2));
    assert_eq!(f1["charts"], f2["charts"]);
    assert_eq!(f1["born"], f2["born"]);
    assert_eq!(f1["provenance"]["event_binding_sha256"], f2["provenance"]["event_binding_sha256"]);
    assert_eq!(f1["schema"], json!("qqbar-light-s-channel36/result/1"));
    assert_eq!(f1["charts"]["mu=mt|raw"]["group:all36"]["two_re"][4], json!("2.18692692494021519717309189945e-6"));
    // O_EXCL: an existing output is never overwritten
    assert_eq!(q36(&a).0, 26);
    // silent overrides and reference-derived inputs are refused (exit 28 = arguments)
    let mut x = a.clone();
    x.extend(["--name", "other"]);
    assert_eq!(q36(&x).0, 28);
    let mut x = vec!["eval", "--repo", rp.as_str(), "--prec", "256", "--event", ev2.as_str(), "--out", "unused.json", "--errors", "none"];
    assert_eq!(q36(&x).0, 28);
    x.truncate(0);
    let mut y = vec!["normalize"];
    y.extend(e683_args(&raw));
    y.extend(["--chart", "chart_exact", "173.3", "--event-out", "unused.json"]);
    assert_eq!(q36(&y).0, 28);
    // wrong repository root: refused before any evaluation
    let mut z = vec!["run", "--repo", d.as_str(), "--prec", "256"];
    let ev3 = format!("{d}/e3.json");
    let out3 = format!("{d}/o3.json");
    z.extend(e683_args(&raw));
    z.extend(["--event-out", ev3.as_str(), "--out", out3.as_str()]);
    assert_eq!(q36(&z).0, 26);
    // regress: identical physics -> 0; one altered value -> 30 (verification failed), output still written
    let (r1, r2) = (format!("{d}/reg1.json"), format!("{d}/reg2.json"));
    let (c, _, e) = q36(&["regress", "--old", out1.as_str(), "--new", out2.as_str(), "--out", r1.as_str()]);
    assert_eq!(c, 0, "{e}");
    let mut t = read_v(&out2);
    t["charts"]["mu=mt|raw"]["group:all36"]["two_re"][4] = json!("2.18692692494021519717309189946e-6");
    let tp = format!("{d}/o2-tampered.json");
    std::fs::write(&tp, serde_json::to_vec_pretty(&t).unwrap()).unwrap();
    assert_eq!(q36(&["regress", "--old", out1.as_str(), "--new", tp.as_str(), "--out", r2.as_str()]).0, 30);
    assert_eq!(read_v(&r2)["rows_differ"], json!(1));
}

#[test]
fn cli_displaced_fixture_regenerates_byte_identically() {
    let d = tmpdir("disp");
    let raw = format!("{}/fixtures/E683-raw.json", pkg());
    let ev = format!("{d}/E683.json");
    let mut b = vec!["normalize"];
    b.extend(e683_args(&raw));
    b.extend(["--event-out", ev.as_str()]);
    assert_eq!(q36(&b).0, 0);
    let out = format!("{d}/D683x-raw.json");
    let (c, _, e) = q36(&["displace", "--event", ev.as_str(), "--out", out.as_str(), "--name", "D683x", "--sqrt-s-ratio", "11/10", "--ph-ratio", "4/5", "--h-dtheta", "0", "--h-dphi", "0", "--t-dtheta", "0", "--t-dphi", "0"]);
    assert_eq!(c, 0, "{e}");
    assert_eq!(std::fs::read(&out).unwrap(), fx("D683x-raw.json"));
}

#[test]
fn cli_time_plan_paths_are_repo_relative_from_any_cwd() {
    let d = tmpdir("time");
    // literally as documented, from the package directory
    let (o1, t1) = (format!("{d}/w1"), format!("{d}/t1.json"));
    std::fs::create_dir(&o1).unwrap();
    let (c, _, e) = q36_in(&pkg(), &["time", "--repo", "../..", "--prec", "256", "--plan", "scripts/timing-plan.json", "--rounds", "1", "--outdir", o1.as_str(), "--out", t1.as_str()]);
    assert_eq!(c, 0, "{e}");
    let j1 = read_v(&t1);
    assert_eq!(j1["schema"], json!("qqbar-light-s-channel36/timing/1"));
    assert_eq!(j1["outputs_compared"], json!(10));
    assert_eq!(j1["output_mismatches"], json!([]));
    assert!(j1["clocks"]["thread_cpu_reported_resolution_s"].as_f64().unwrap() <= 1e-6);
    // from an unrelated working directory with absolute --repo/--plan
    let (o2, t2) = (format!("{d}/w2"), format!("{d}/t2.json"));
    std::fs::create_dir(&o2).unwrap();
    let plan = format!("{}/scripts/timing-plan.json", pkg());
    let rp = std::fs::canonicalize(repo()).unwrap().to_string_lossy().to_string();
    let (c, _, e) = q36_in(&d, &["time", "--repo", rp.as_str(), "--prec", "256", "--plan", plan.as_str(), "--rounds", "1", "--outdir", o2.as_str(), "--out", t2.as_str()]);
    assert_eq!(c, 0, "{e}");
    let j2 = read_v(&t2);
    for (k, v) in j1["cases"].as_object().unwrap() {
        assert_eq!(v["fingerprint_round0"], j2["cases"][k]["fingerprint_round0"], "{k}");
    }
    // a wrong repository root is refused (exit 26), not silently resolved against the working directory
    let (o3, t3) = (format!("{d}/w3"), format!("{d}/t3.json"));
    std::fs::create_dir(&o3).unwrap();
    assert_eq!(q36_in(&d, &["time", "--repo", d.as_str(), "--prec", "256", "--plan", plan.as_str(), "--rounds", "1", "--outdir", o3.as_str(), "--out", t3.as_str()]).0, 26);
}

fn normalize_anchor(d: &str, raw: &str, name: &str, scales: &[&str]) -> String {
    let ev = format!("{d}/{name}.event.json");
    let mut a = vec!["normalize", "--raw", raw, "--name", name, "--channel", "qqbar->ttH", "--units", "GeV", "--roles", "q,qbar,t,tbar,H", "--mt-key", "mt_GeV", "--mh-key", "mh_GeV", "--momenta-key", "momenta_GeV"];
    for s in scales {
        a.extend(["--mu2", s]);
    }
    a.extend(["--event-out", ev.as_str()]);
    let (c, _, e) = q36(&a);
    assert_eq!(c, 0, "{e}");
    ev
}
fn scale_floats(v: &mut Value, f: f64) {
    match v {
        Value::Number(n) if n.is_f64() => *v = json!(n.as_f64().unwrap() * f),
        Value::Array(a) => a.iter_mut().for_each(|x| scale_floats(x, f)),
        Value::Object(o) => o.values_mut().for_each(|x| scale_floats(x, f)),
        _ => {}
    }
}

#[test]
fn cli_compare_exits_nonzero_on_a_tampered_published_value() {
    let d = tmpdir("cmp");
    let rp = repo();
    let arch = normalize_anchor(&d, &format!("{rp}/benchmarks/qqbar-bridge-partners/fixtures/archived-point.json"), "archived", &["mu=mt:mt2", "mu2=1GeV2:1"]);
    let auth = normalize_anchor(&d, &format!("{rp}/benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json"), "authors1tev", &["mu=mt:mt2", "mu2=30625GeV2-authors-literal:30625", "mu2=1GeV2:1"]);
    // untampered repository: all rows pass, known explained discrepancies only -> exit 0
    let ok = format!("{d}/compare-ok.json");
    let (c, _, e) = q36(&["compare", "--repo", rp.as_str(), "--prec", "256", "--archived", arch.as_str(), "--authors1tev", auth.as_str(), "--out", ok.as_str()]);
    assert_eq!(c, 0, "{e}");
    let j = read_v(&ok);
    assert_eq!(j["n_rows"], json!(624));
    assert_eq!(j["own_order_unexplained_eps_le_0"], json!(0));
    assert_eq!(j["own_order_investigations"].as_array().unwrap().len(), 4);
    assert_eq!(j["zero_classification_disagreements_strict"].as_array().unwrap().len(), 4);
    // copy of the cited files with every binary64 value of one published results.json scaled by (1 + 1e-6)
    let bad = format!("{d}/badrepo");
    for f in ["benchmarks/qqbar-light-gluon-polarization14/forms.json", "benchmarks/qqbar-incoming-nonabelian/coeffs.json", "benchmarks/qqbar-bridge-partners/results.json",
              "benchmarks/qqbar-light-gluon-polarization14/results.json", "benchmarks/qqbar-incoming-nonabelian/results.json"] {
        let dst = format!("{bad}/{f}");
        std::fs::create_dir_all(std::path::Path::new(&dst).parent().unwrap()).unwrap();
        std::fs::copy(format!("{rp}/{f}"), &dst).unwrap();
    }
    let pf = format!("{bad}/benchmarks/qqbar-light-gluon-polarization14/results.json");
    let mut v = read_v(&pf);
    scale_floats(&mut v, 1.0 + 1e-6);
    std::fs::write(&pf, serde_json::to_vec(&v).unwrap()).unwrap();
    let out = format!("{d}/compare-bad.json");
    let (c, _, e) = q36(&["compare", "--repo", bad.as_str(), "--prec", "256", "--archived", arch.as_str(), "--authors1tev", auth.as_str(), "--out", out.as_str()]);
    assert_eq!(c, 30, "{e}");
    assert!(e.contains("GUARD[verify]"), "{e}");
    let j = read_v(&out);
    assert!(j["rows"].as_array().unwrap().iter().any(|r| r["status"] == json!("FAIL")));
}

#[test]
fn cli_check_exits_nonzero_when_controls_cannot_discriminate() {
    // a physical but coplanar event (all p_y = 0): handedness 0, so the parity-image and handedness-flip controls
    // cannot discriminate and `check` must fail (exit 30) instead of reporting success
    let d = tmpdir("chk");
    let (mt, mh, rs) = (173.3f64, 125.0f64, 800.0f64);
    let (ph, th, tt) = (150.0f64, 0.7f64, 1.9f64);
    let eh = (ph * ph + mh * mh).sqrt();
    let h = [eh, ph * th.sin(), 0.0, ph * th.cos()];
    let pt = [rs - h[0], -h[1], 0.0, -h[3]]; // t tbar system
    let m2 = pt[0] * pt[0] - pt[1] * pt[1] - pt[3] * pt[3];
    let mtt = m2.sqrt();
    let q = (m2 / 4.0 - mt * mt).sqrt();
    let rest = [mtt / 2.0, q * tt.sin(), 0.0, q * tt.cos()];
    // boost the rest-frame top by the t tbar velocity (x-z plane)
    let (bx, bz) = (pt[1] / pt[0], pt[3] / pt[0]);
    let b2 = bx * bx + bz * bz;
    let g = 1.0 / (1.0 - b2).sqrt();
    let bp = bx * rest[1] + bz * rest[3];
    let e = g * (rest[0] + bp);
    let k = (g - 1.0) * bp / b2 + g * rest[0];
    let t = [e, rest[1] + k * bx, 0.0, rest[3] + k * bz];
    let tb = [pt[0] - t[0], pt[1] - t[1], 0.0, pt[3] - t[3]];
    let raw = json!({"mt_GeV": mt, "mh_GeV": mh, "momenta_GeV": [[rs / 2.0, 0.0, 0.0, rs / 2.0], [rs / 2.0, 0.0, 0.0, -rs / 2.0], t, tb, h]});
    let rawp = format!("{d}/coplanar-raw.json");
    std::fs::write(&rawp, serde_json::to_vec_pretty(&raw).unwrap()).unwrap();
    let ev = normalize_anchor(&d, &rawp, "coplanar", &["mu=mt:mt2"]);
    assert_eq!(read_v(&ev)["handedness"]["levi_civita_det_p1p2p3p4_sign"], json!(0));
    let rp = repo();
    let out = format!("{d}/checks-bad.json");
    let (c, _, e) = q36(&["check", "--repo", rp.as_str(), "--events", ev.as_str(), "--out", out.as_str()]);
    assert_eq!(c, 30, "{e}");
    let failed = read_v(&out)["failed"].clone();
    assert!(failed.as_array().unwrap().iter().any(|x| x == "C10:coplanar") && failed.as_array().unwrap().iter().any(|x| x == "M1:coplanar"), "{failed}");
    // the off-grid event passes every check (exit 0)
    let e683 = format!("{d}/E683.event.json");
    let raw = format!("{}/fixtures/E683-raw.json", pkg());
    let mut b = vec!["normalize"];
    b.extend(e683_args(&raw));
    b.extend(["--event-out", e683.as_str()]);
    assert_eq!(q36(&b).0, 0);
    let ok = format!("{d}/checks-ok.json");
    let (c, _, e) = q36(&["check", "--repo", rp.as_str(), "--events", e683.as_str(), "--out", ok.as_str()]);
    assert_eq!(c, 0, "{e}");
    assert_eq!(read_v(&ok)["failed"], json!([]));
}
