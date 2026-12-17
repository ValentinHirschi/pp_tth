//! Numerical controls (not part of the contract API). Events are given as LABEL=PATH; only labels are printed.
//! All comparisons use the unrounded working-precision values, per eps order and per real part.
//!
//!   run CFG [--expect-fail "GATE;GATE"] LABEL=PATH...
//!       one process, setup once (timed), then each event in order (wall + thread CPU, output hash, repeat
//!       identity); exit 1 if the set of failed gates differs from the expected set for any event
//!   compare CAND CTRL LABEL=PATH...
//!       both settings in one process; pass iff every |cand - ctrl| <= cand reported uncertainty and CAND has
//!       no failed gate, and, when CAND and CTRL share the mixed8 level J (fast) or both grids (slow), i.e. a pure
//!       precision change, every |cand - ctrl| <= cand precision model alone; exit 1 otherwise
//!   compare --both CAND CTRL LABEL=PATH...
//!       as compare, allowance err(cand) + err(ctrl). When both settings share the q36 precision (e.g. the slow
//!       mixed8 control), the q36 packets must also agree field by field: identical key sets, exact equality of
//!       every field except `method` (each reported separately), and `method` equal after isolating exactly one
//!       occurrence of the documented settings tag `Settings <EngineCfg::describe()>.` in each packet; the mixed8
//!       packets must agree exactly in schema, event_sha256, role, ids and status (`method` and `issues` name the
//!       kernel and settings by design; `coeffs` are compared with errors above). The older whole-packet byte comparison of q36 is still reported
//!       (`q36_bytes_identical`) but is informational, because `method` names the settings by design.
//!   flip CFG LABEL=PATH...
//!       orientation-flip invariance: |v(+) - v(-)| <= err(+) + err(-) per part; exit 1 otherwise
//!   mutate CFG MUTATION LABEL=PATH...
//!       FastKernel mutation (DropC1, FlipN0, WrongPerm, TransposeA) must be detected: evaluation refused, a
//!       failed gate, or a mixed8 part outside err(unmutated) + err(mutated); exit 1 if undetected
//!   analytic CFG LABEL=PATH...
//!       mixed8 eps^-2: Re vs 4 B F^2/36 = (16/9) <B|B>_exact / (16 pi^2)^2 from the q36 exact rational Born
//!       overlap (independent of the kernel Born), Im vs 0; pass iff |value - analytic| <= reported uncertainty,
//!       unrounded and printed; the analytic value's own numerical uncertainty is |a(1024 bits) - a(2048 bits)|
//!   lines A.jsonl B.jsonl
//!       printed-value comparison of saved role lines (same role order): per order and part
//!       |a - b| <= errA + errB at 320 bits; null error fails; exit 1 on any miss (misses are reported, not rescored)
//! CFG is one of: production, reference320, control-prec, control-prec-p, control-256, slow-production.
//! Every JSON record carries the sha256 of the running executable (binding).
use nl1q44::live::{self, Engine, EngineCfg, Evaluation};
#[allow(unused_imports)]
use symbolica::prelude::*;
use serde_json::json;
use std::io::Read;
use std::time::Instant;

fn die(msg: &str) -> ! {
    eprintln!("error: {msg}");
    std::process::exit(2);
}
fn cfg(s: &str) -> EngineCfg {
    EngineCfg::by_label(s).unwrap_or_else(|| die(&format!("unknown settings {s}")))
}
fn events(args: &[String]) -> Vec<(String, String)> {
    args.iter()
        .map(|a| {
            let (l, p) = a.split_once('=').unwrap_or_else(|| die("events are LABEL=PATH"));
            let mut b = Vec::new();
            std::fs::File::open(p).and_then(|f| f.take(live::MAX_LINE as u64 + 1).read_to_end(&mut b)).unwrap_or_else(|e| die(&format!("{l}: {e}")));
            (l.to_string(), String::from_utf8(b).unwrap_or_else(|_| die(&format!("{l}: not ASCII"))))
        })
        .collect()
}
fn exe_sha_bytes() -> String {
    use sha2::Digest;
    std::fs::read("/proc/self/exe").map(|b| sha2::Sha256::digest(&b).iter().map(|x| format!("{x:02x}")).collect()).unwrap_or_else(|_| "unavailable".into())
}
fn mutation(s: &str) -> m8fast::kernel::Mutation {
    use m8fast::kernel::Mutation::*;
    match s {
        "DropC1" => DropC1,
        "FlipN0" => FlipN0,
        "WrongPerm" => WrongPerm,
        "TransposeA" => TransposeA,
        _ => die(&format!("unknown mutation {s}")),
    }
}
fn engine(c: &EngineCfg) -> Engine {
    let t = Instant::now();
    let c0 = nl1q44::thread_cpu_s();
    let en = Engine::new(c).unwrap_or_else(|e| die(&e));
    println!("{}", json!({"stage": "setup", "settings": c.describe(), "wall_s": t.elapsed().as_secs_f64(), "thread_cpu_s": nl1q44::thread_cpu_s().zip(c0).map(|(a, b)| a - b)}));
    en
}
fn eval(en: &Engine, label: &str, line: &str) -> (nl1q44::Bundle, Evaluation, f64, Option<f64>) {
    let t = Instant::now();
    let c0 = nl1q44::thread_cpu_s();
    let (b, ev) = nl1q44::evaluate_detailed_with(en, line).unwrap_or_else(|e| {
        eprintln!("error: {label}: {e}");
        std::process::exit(3)
    });
    (b, ev, t.elapsed().as_secs_f64(), nl1q44::thread_cpu_s().zip(c0).map(|(a, b)| a - b))
}
fn sha(s: &str) -> String {
    nl1q44::q36::phys::sha_hex(s.as_bytes())
}
fn sci(x: &m8hpc::num::F) -> String {
    if x.is_zero() {
        "0".into()
    } else {
        format!("{:.3e}", x)
    }
}

/// settings tag embedded in every packet `method` text (documented in `live.rs`)
fn settings_tag(c: &EngineCfg) -> String {
    format!("Settings {}.", c.describe())
}
/// field-by-field packet agreement for two settings: (pass, report). `excluded` fields are left out of the exact
/// check (numbers are compared with errors elsewhere; settings-dependent text is reported only); with
/// `method_rule`, `method` must be equal after isolating the settings tags, otherwise it is not compared.
fn packet_fields(a: &str, b: &str, ta: &str, tb: &str, excluded: &[&str], method_rule: bool) -> (bool, serde_json::Value) {
    let (va, vb): (serde_json::Value, serde_json::Value) = match (serde_json::from_str(a), serde_json::from_str(b)) {
        (Ok(x), Ok(y)) => (x, y),
        _ => return (false, json!({"error": "packet is not JSON"})),
    };
    let (oa, ob) = match (va.as_object(), vb.as_object()) {
        (Some(x), Some(y)) => (x, y),
        _ => return (false, json!({"error": "packet is not a JSON object"})),
    };
    let ka: Vec<&String> = oa.keys().collect();
    let kb: Vec<&String> = ob.keys().collect();
    let keys_equal = ka == kb;
    let mut ok = keys_equal;
    let mut fields = serde_json::Map::new();
    for k in oa.keys() {
        if k == "method" || excluded.contains(&k.as_str()) {
            continue;
        }
        let eq = ob.get(k).map(|y| y == &oa[k] && y.to_string() == oa[k].to_string()).unwrap_or(false);
        ok &= eq;
        fields.insert(k.clone(), json!(eq));
    }
    let (ma, mb) = (oa.get("method").and_then(|m| m.as_str()).unwrap_or(""), ob.get("method").and_then(|m| m.as_str()).unwrap_or(""));
    let (na, nb) = (ma.matches(ta).count(), mb.matches(tb).count());
    let method_ok = na == 1 && nb == 1 && ma.replacen(ta, "Settings <TAG>.", 1) == mb.replacen(tb, "Settings <TAG>.", 1);
    if method_rule {
        ok &= method_ok;
    }
    (ok, json!({"keys_equal": keys_equal, "exact_field_equal": fields, "excluded_fields": excluded, "method_rule": method_rule, "method_tag_count": [na, nb], "method_equal_with_settings_tag_isolated": method_ok, "pass": ok}))
}

/// per role/order/part: (|a-b|, allowed, pass)
fn compare_parts(a: &Evaluation, b: &Evaluation, both_errors: bool) -> (bool, Vec<serde_json::Value>) {
    use m8hpc::num::{add, div, sub, FAbs};
    let mut ok = true;
    let mut rows = vec![];
    for (ra, rb) in [(&a.q36, &b.q36), (&a.mixed8, &b.mixed8)] {
        for k in 0..5 {
            for j in 0..2 {
                let (pa, pb) = (&ra.coeffs[k][j], &rb.coeffs[k][j]);
                let d = sub(&pa.value, &pb.value).fabs();
                let allow = match (pa.total(), pb.total()) {
                    (Some(x), Some(y)) if both_errors => Some(add(&x, &y)),
                    (Some(x), _) if !both_errors => Some(x),
                    _ => None,
                };
                let pass = match &allow {
                    Some(e) => d <= *e,
                    None => false,
                };
                ok &= pass;
                let ratio = allow.as_ref().map(|e| if e.is_zero() { if d.is_zero() { "0".into() } else { "inf".to_string() } } else { sci(&div(&d, e)) });
                rows.push(json!({"role": ra.role, "order": k as i32 - 4, "part": live::PART_NAMES[j], "abs_diff": sci(&d), "allowed": allow.as_ref().map(sci), "diff_over_allowed": ratio, "pass": pass}));
            }
        }
    }
    (ok, rows)
}

/// precision-only check for a pure precision change (same nodes): |cand - ctrl| <= cand precision model, unrounded
fn compare_precision(a: &Evaluation, b: &Evaluation) -> (bool, Vec<serde_json::Value>) {
    use m8hpc::num::{div, sub, FAbs};
    let mut ok = true;
    let mut rows = vec![];
    for (ra, rb) in [(&a.q36, &b.q36), (&a.mixed8, &b.mixed8)] {
        for k in 0..5 {
            for j in 0..2 {
                let (pa, pb) = (&ra.coeffs[k][j], &rb.coeffs[k][j]);
                let d = sub(&pa.value, &pb.value).fabs();
                let pass = d <= pa.prec;
                ok &= pass;
                let ratio = if pa.prec.is_zero() { if d.is_zero() { "0".to_string() } else { "inf".to_string() } } else { sci(&div(&d, &pa.prec)) };
                rows.push(json!({"role": ra.role, "order": k as i32 - 4, "part": live::PART_NAMES[j], "abs_diff": sci(&d), "precision_model": sci(&pa.prec), "diff_over_precision_model": ratio, "pass": pass}));
            }
        }
    }
    (ok, rows)
}
fn same_nodes(a: &EngineCfg, b: &EngineCfg) -> bool {
    use nl1q44::live::MixedCfg::*;
    match (a.mixed, b.mixed) {
        (Fast { j: x, .. }, Fast { j: y, .. }) => x == y,
        (Slow { base: b1, alt: a1, .. }, Slow { base: b2, alt: a2, .. }) => b1 == b2 && a1 == a2,
        _ => false,
    }
}
/// saved role lines: decimal strings parsed at 320 bits; |a - b| <= errA + errB per order and part
fn compare_lines(pa: &str, pb: &str) -> (bool, Vec<serde_json::Value>) {
    use m8hpc::num::{add, sub, FAbs};
    let rd = |p: &str| std::fs::read_to_string(p).unwrap_or_else(|e| die(&format!("{p}: {e}")));
    let (ta, tb) = (rd(pa), rd(pb));
    let (la, lb): (Vec<&str>, Vec<&str>) = (ta.lines().collect(), tb.lines().collect());
    if la.len() != lb.len() {
        die("lines: different line counts");
    }
    let num = |s: &serde_json::Value| -> Option<m8hpc::num::F> { s.as_str().and_then(|x| live::parse_float(x, 320).ok()) };
    let mut ok = true;
    let mut rows = vec![];
    for (x, y) in la.iter().zip(lb.iter()) {
        let (vx, vy): (serde_json::Value, serde_json::Value) = (serde_json::from_str(x).unwrap_or_else(|_| die("lines: not JSON")), serde_json::from_str(y).unwrap_or_else(|_| die("lines: not JSON")));
        if vx["role"] != vy["role"] || vx["event_sha256"] != vy["event_sha256"] {
            die("lines: role or event mismatch");
        }
        for k in 0..5 {
            for j in 0..2 {
                let (cx, cy) = (&vx["coeffs"][k], &vy["coeffs"][k]);
                let r = match (num(&cx[j]), num(&cy[j]), num(&cx[2 + j]), num(&cy[2 + j])) {
                    (Some(a), Some(b), Some(ea), Some(eb)) => {
                        let d = sub(&a, &b).fabs();
                        let e = add(&ea, &eb);
                        let pass = d <= e;
                        let ratio = if e.is_zero() { if d.is_zero() { "0".to_string() } else { "inf".to_string() } } else { sci(&m8hpc::num::div(&d, &e)) };
                        json!({"role": vx["role"], "order": k as i32 - 4, "part": live::PART_NAMES[j], "abs_diff": sci(&d), "allowed": sci(&e), "diff_over_allowed": ratio, "pass": pass})
                    }
                    _ => json!({"role": vx["role"], "order": k as i32 - 4, "part": live::PART_NAMES[j], "pass": false, "issue": "unparsable value or null error"}),
                };
                ok &= r["pass"] == true;
                rows.push(r);
            }
        }
    }
    (ok, rows)
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mode = a.get(1).map(|s| s.as_str()).unwrap_or("");
    let mut code = 0;
    println!("{}", json!({"stage": "binding", "mode": mode, "exe_sha256": exe_sha_bytes(), "args": a[1..].iter().map(|x| x.split_once('=').map(|(l, _)| l.to_string()).unwrap_or_else(|| x.clone())).collect::<Vec<_>>(), "cpus_allowed": std::fs::read_to_string("/proc/self/status").ok().and_then(|s| s.lines().find(|l| l.starts_with("Cpus_allowed_list:")).map(|l| l.split_whitespace().last().unwrap_or("").to_string()))}));
    match mode {
        "run" => {
            let c = cfg(a.get(2).map(|s| s.as_str()).unwrap_or_else(|| die("run CFG ...")));
            let mut rest = &a[3..];
            let mut expect: Vec<String> = vec![];
            if rest.first().map(|s| s.as_str()) == Some("--expect-fail") {
                expect = rest.get(1).unwrap_or_else(|| die("--expect-fail needs a value")).split(';').filter(|s| !s.is_empty()).map(String::from).collect();
                rest = &rest[2..];
            }
            expect.sort();
            let en = engine(&c);
            let mut seen: std::collections::BTreeMap<String, String> = Default::default();
            for (l, line) in events(rest) {
                let (b, ev, wall, cpu) = eval(&en, &l, &line);
                let h = sha(&b.joined());
                let rep = seen.get(&l).map(|x| x == &h);
                seen.insert(l.clone(), h.clone());
                let mut failed: Vec<String> = ev.failed_gates().iter().map(|g| g.name.clone()).collect();
                failed.sort();
                let as_expected = failed == expect && rep != Some(false);
                if !as_expected {
                    code = 1;
                }
                println!("{}", json!({"stage": "event", "label": l, "event_sha256": b.event_sha256, "wall_s": wall, "thread_cpu_s": cpu, "output_sha256": h, "repeat_identical": rep, "failed_gates": failed, "expected_failed_gates": expect, "as_expected": as_expected, "report": serde_json::from_str::<serde_json::Value>(&ev.report_json()).unwrap(), "bundle": b.joined()}));
            }
        }
        "compare" => {
            let both = a.get(2).map(|s| s.as_str()) == Some("--both");
            let o = if both { 1 } else { 0 };
            let (ca, cb) = (cfg(a.get(2 + o).map(|s| s.as_str()).unwrap_or_else(|| die("compare CAND CTRL ..."))), cfg(a.get(3 + o).map(|s| s.as_str()).unwrap_or_else(|| die("compare CAND CTRL ..."))));
            let (ea, eb) = (engine(&ca), engine(&cb));
            for (l, line) in events(&a[4 + o..]) {
                let (bx, x, wx, cx) = eval(&ea, &l, &line);
                let (by, y, wy, cy) = eval(&eb, &l, &line);
                let (mut ok, rows) = compare_parts(&x, &y, both);
                let q36_same = bx.q36 == by.q36;
                let same_q = both && ca.q_prec == cb.q_prec;
                let (ta, tb) = (settings_tag(&ca), settings_tag(&cb));
                let (q_ok, q_rep) = if same_q { packet_fields(&bx.q36, &by.q36, &ta, &tb, &[], true) } else { (true, json!(null)) };
                let (m_ok, m_rep) = if same_q { packet_fields(&bx.mixed8, &by.mixed8, &ta, &tb, &["coeffs", "issues"], false) } else { (true, json!(null)) };
                if same_q && !(q_ok && m_ok) {
                    ok = false;
                }
                let cand_gates_ok = x.failed_gates().is_empty();
                let same = same_nodes(&ca, &cb);
                let (pok, prows) = if same { compare_precision(&x, &y) } else { (true, vec![]) };
                ok &= pok;
                let pworst = prows.iter().filter_map(|r| r["diff_over_precision_model"].as_str().map(String::from)).max_by(|p, q| p.parse::<f64>().unwrap_or(f64::INFINITY).partial_cmp(&q.parse::<f64>().unwrap_or(f64::INFINITY)).unwrap());
                println!("{}", json!({"stage": "compare_packets", "label": l, "q36_bytes_identical": q36_same, "q36_bytes_rule": "informational", "q36_fields": q_rep, "mixed8_fields": m_rep, "q36_fields_pass": q_ok, "mixed8_fields_pass": m_ok, "candidate_bundle": bx.joined(), "control_bundle": by.joined(), "candidate_report": serde_json::from_str::<serde_json::Value>(&x.report_json()).unwrap(), "control_report": serde_json::from_str::<serde_json::Value>(&y.report_json()).unwrap()}));
                if !(ok && cand_gates_ok) {
                    code = 1;
                }
                let worst = rows.iter().filter_map(|r| r["diff_over_allowed"].as_str().map(String::from)).max_by(|p, q| p.parse::<f64>().unwrap_or(f64::INFINITY).partial_cmp(&q.parse::<f64>().unwrap_or(f64::INFINITY)).unwrap());
                println!(
                    "{}",
                    json!({"test": "compare", "allowance": if both { "err(candidate) + err(control)" } else { "err(candidate)" }, "precision_only_applicable": same, "precision_only_pass": if same { Some(pok) } else { None }, "worst_diff_over_precision_model": pworst, "precision_rows": prows, "label": l, "candidate": ca.label, "control": cb.label, "pass": ok && cand_gates_ok, "candidate_failed_gates": x.failed_gates().iter().map(|g| g.name.clone()).collect::<Vec<_>>(), "control_failed_gates": y.failed_gates().iter().map(|g| g.name.clone()).collect::<Vec<_>>(), "worst_diff_over_candidate_uncertainty": worst, "candidate_wall_s": wx, "candidate_thread_cpu_s": cx, "control_wall_s": wy, "control_thread_cpu_s": cy, "rows": rows})
                );
            }
        }
        "lines" => {
            let (pa, pb) = (a.get(2).unwrap_or_else(|| die("lines A B")), a.get(3).unwrap_or_else(|| die("lines A B")));
            let (ok, rows) = compare_lines(pa, pb);
            if !ok {
                code = 1;
            }
            let worst = rows.iter().filter_map(|r| r["diff_over_allowed"].as_str().map(String::from)).max_by(|p, q| p.parse::<f64>().unwrap_or(f64::INFINITY).partial_cmp(&q.parse::<f64>().unwrap_or(f64::INFINITY)).unwrap());
            println!("{}", json!({"test": "lines", "allowance": "errA + errB (printed)", "pass": ok, "worst_diff_over_allowed": worst, "rows": rows}));
        }
        "flip" => {
            let c = cfg(a.get(2).map(|s| s.as_str()).unwrap_or_else(|| die("flip CFG ...")));
            let en = engine(&c);
            for (l, line) in events(&a[3..]) {
                let flipped = if let Some(x) = line.strip_suffix(" 1\n") { format!("{x} -1\n") } else if let Some(x) = line.strip_suffix(" -1\n") { format!("{x} 1\n") } else { die("bad orientation") };
                let (_, x, _, _) = eval(&en, &l, &line);
                let (_, y, _, _) = eval(&en, &l, &flipped);
                let (ok, rows) = compare_parts(&x, &y, true);
                if !ok {
                    code = 1;
                }
                println!("{}", json!({"test": "orientation_flip", "label": l, "pass": ok, "rows": rows}));
            }
        }
        "mutate" => {
            let c = cfg(a.get(2).map(|s| s.as_str()).unwrap_or_else(|| die("mutate CFG MUTATION ...")));
            let mname = a.get(3).map(|s| s.as_str()).unwrap_or_else(|| die("mutate CFG MUTATION ..."));
            let cm = c.with_mutation(mutation(mname));
            let (e0, em) = (engine(&c), engine(&cm));
            for (l, line) in events(&a[4..]) {
                let (_, x, _, _) = eval(&e0, &l, &line);
                let r = nl1q44::evaluate_detailed_with(&em, &line);
                let (detected, how, failed) = match &r {
                    Err(e) => (true, format!("refused: {e}"), vec![]),
                    Ok((_, y)) => {
                        let failed: Vec<String> = y.failed_gates().iter().map(|g| g.name.clone()).collect();
                        let (ok, rows) = compare_parts(&x, y, true);
                        let outside: Vec<String> = rows.iter().filter(|r| r["pass"] == false).map(|r| format!("{} {} {}", r["role"], r["order"], r["part"])).collect();
                        let det = !failed.is_empty() || !ok;
                        (det, format!("failed gates {}, parts outside err {}", failed.len(), outside.len()), failed)
                    }
                };
                if !detected {
                    code = 1;
                }
                println!("{}", json!({"test": "mutation", "label": l, "mutation": mname, "detected": detected, "how": how, "failed_gates": failed}));
            }
        }
        "analytic" => {
            use m8hpc::num::{div, mul, sub, FAbs};
            let c = cfg(a.get(2).map(|s| s.as_str()).unwrap_or_else(|| die("analytic CFG ...")));
            let en = engine(&c);
            for (l, line) in events(&a[3..]) {
                let (b, x, _, _) = eval(&en, &l, &line);
                let ana = |p: u32| -> m8hpc::num::F {
                    let pi = m8hpc::num::f(p, 1.0).pi();
                    let l16 = mul(&m8hpc::num::f(p, 16.0), &mul(&pi, &pi));
                    div(&mul(&m8hpc::num::f(p, 16.0), &live::ff(p, &x.born_exact)), &mul(&m8hpc::num::f(p, 9.0), &mul(&l16, &l16)))
                };
                let (a1, a2) = (ana(1024), ana(2048));
                let mut a1x = a1.clone();
                a1x.set_prec(2048);
                let ana_unc = sub(&a1x, &a2).fabs();
                let re = &x.mixed8.coeffs[2][0];
                let im = &x.mixed8.coeffs[2][1];
                let mut v = re.value.clone();
                v.set_prec(1024);
                let d = sub(&v, &a1).fabs();
                let err = re.total();
                let pass_u = err.as_ref().map(|e| d <= *e).unwrap_or(false);
                // printed: value and rounded-up uncertainty from the emitted packet
                let pk: serde_json::Value = serde_json::from_str(&b.mixed8).unwrap();
                let pv = live::parse_float(pk["coeffs"][2][0].as_str().unwrap(), 1024).unwrap();
                let pe = pk["coeffs"][2][2].as_str().map(|s| live::parse_float(s, 1024).unwrap());
                let dp = sub(&pv, &a1).fabs();
                let pass_p = pe.as_ref().map(|e| dp <= *e).unwrap_or(false);
                let ime = im.total();
                let pass_im = ime.as_ref().map(|e| im.value.clone().fabs() <= *e).unwrap_or(false);
                let pass = pass_u && pass_p && pass_im;
                if !pass {
                    code = 1;
                }
                println!("{}", json!({"test": "analytic_leading_mixed8", "label": l, "event_sha256": b.event_sha256, "analytic_re": format!("{:.40e}", a1), "analytic_numerical_uncertainty": sci(&ana_unc), "abs_diff_unrounded": sci(&d), "err_unrounded": err.as_ref().map(sci), "diff_over_err": err.as_ref().map(|e| if e.is_zero() { "inf".to_string() } else { sci(&div(&d, e)) }), "pass_unrounded": pass_u, "abs_diff_printed": sci(&dp), "err_printed": pk["coeffs"][2][2], "pass_printed": pass_p, "im_value": sci(&im.value), "im_err": ime.as_ref().map(sci), "pass_im_within_err": pass_im, "pass": pass}));
            }
        }
        _ => die("usage: nl1q44-control run|compare|lines|flip|mutate|analytic ... (see source header)"),
    }
    std::process::exit(code);
}
