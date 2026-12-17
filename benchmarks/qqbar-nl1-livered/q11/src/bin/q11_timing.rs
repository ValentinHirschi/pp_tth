//! one-core timing, controls, validation and comparison driver (one math thread; the caller only waits).
//!   q11-timing run [--schedule prod|ind|hr] <event>...   setup once, then each event as a fresh changed event
//!   q11-timing controls <A> <X> <O>      A, A repeat (bitwise), p1<->p2 exchanged X, orientation-flipped O
//!   q11-timing validate <event> [nq]     separately callable validation route (circle, Ward + drop mutants, E, spin)
//!   q11-timing witness <event>...        structural eps^-4, eps^-3 zero witness and falsifier
//!   q11-timing truth <event> [nq]        scalar-bubble truth control and mutants
//!   q11-timing pick <candidates-file>    first line accepted by check_input
//!   q11-timing compare <run1.json> <run2.json>             per word and per role |run1 - run2| / u(run1)
//!   q11-timing reference <fixture.json|-> <run.json> [<alt-run.json>]   per member and group vs a reference fixture
//! Exit code 2 on usage or input errors, 1 on runtime failures.
use serde_json::{Value, json};
use std::time::Instant;

fn rd(p: &str) -> Result<String, String> {
    if p == "-" {
        let mut s = String::new();
        std::io::Read::read_to_string(&mut std::io::stdin(), &mut s).map_err(|e| format!("stdin: {e}"))?;
        return Ok(s);
    }
    std::fs::read_to_string(p).map_err(|e| format!("cannot read {p}: {e}"))
}
fn rj(p: &str) -> Result<Value, String> {
    serde_json::from_str(&rd(p)?).map_err(|e| format!("{p}: {e}"))
}
fn proc_status(key: &str) -> Option<String> {
    let s = std::fs::read_to_string("/proc/self/status").ok()?;
    s.lines().find(|l| l.starts_with(key)).map(|l| l[key.len()..].trim().to_string())
}
/// process CPU seconds (user, system) over all threads, from getrusage-equivalent /proc/self/stat (ticks of 1/100 s)
fn cpu() -> (f64, f64) {
    let s = std::fs::read_to_string("/proc/self/stat").unwrap_or_default();
    let tail = s.rsplit(')').next().unwrap_or("");
    let f: Vec<&str> = tail.split_whitespace().collect();
    let g = |i: usize| f.get(i).and_then(|x| x.parse::<f64>().ok()).unwrap_or(f64::NAN) / 100.0;
    (g(11), g(12))
}
fn snap() -> Value {
    let (u, s) = cpu();
    json!({"cpu_user_s": u, "cpu_sys_s": s, "VmHWM": proc_status("VmHWM:"), "VmRSS": proc_status("VmRSS:"),
        "Cpus_allowed_list": proc_status("Cpus_allowed_list:"), "Threads": proc_status("Threads:")})
}
fn num(v: &Value) -> Result<f64, String> {
    match v {
        Value::String(s) => s.parse::<f64>().map_err(|e| format!("{s}: {e}")),
        Value::Number(n) => n.as_f64().ok_or_else(|| "number".to_string()),
        _ => Err(format!("not a number: {v}")),
    }
}
fn cplx(v: &Value) -> Result<(f64, f64), String> {
    Ok((num(&v[0])?, num(&v[1])?))
}
fn by_sha(run: &Value) -> Result<std::collections::BTreeMap<String, Value>, String> {
    let mut m = std::collections::BTreeMap::new();
    for e in run["events"].as_array().ok_or("run file without events")? {
        if e["ok"].as_bool() == Some(true) {
            m.insert(e["diag"]["event_sha256"].as_str().ok_or("event sha")?.to_string(), e.clone());
        }
    }
    Ok(m)
}
fn schedule_of(name: &str) -> Result<hepkit_q11::Schedule, String> {
    match name {
        "prod" => Ok(hepkit_q11::Schedule::default()),
        "ind" => Ok(hepkit_q11::Schedule::independent()),
        "hr" => Ok(hepkit_q11::Schedule::higher_resolution()),
        _ => Err(format!("unknown schedule {name}")),
    }
}

/// per word (S orders -1..+1, complex modulus) and per role (V orders -2..0, Re and Im) differences in units of u(a)
fn compare(a: &Value, b: &Value) -> Result<Value, String> {
    let (ma, mb) = (by_sha(a)?, by_sha(b)?);
    let mut out = vec![];
    for (sha, ea) in &ma {
        let Some(eb) = mb.get(sha) else { continue };
        let (da, db) = (&ea["diag"], &eb["diag"]);
        let so: Vec<i64> = da["S_orders"].as_array().ok_or("S_orders")?.iter().map(|x| x.as_i64().unwrap_or(0)).collect();
        let mut words = vec![];
        let mut worst_word = 0.0f64;
        for (id, sa) in da["per_word_S4_hi"].as_object().ok_or("per_word_S4_hi")? {
            let sb = &db["per_word_S4_hi"][id];
            let ua = &da["per_word_u"][id];
            let ub = &db["per_word_u"][id];
            let mut rows = vec![];
            for (i, o) in so.iter().enumerate() {
                if !(-1..=1).contains(o) {
                    continue;
                }
                let (x, y) = (cplx(&sa[i])?, cplx(&sb[i])?);
                let d = (x.0 - y.0).hypot(x.1 - y.1);
                let (u1, u2) = (num(&ua[i])?, num(&ub[i])?);
                let r = d / u1.max(1e-300);
                worst_word = worst_word.max(r);
                rows.push(json!({"order": o, "abs_diff": d, "u_a": u1, "u_b": u2, "ratio_to_u_a": r, "ratio_to_u_a_plus_u_b": d / (u1 + u2).max(1e-300),
                    "rel_diff": d / x.0.hypot(x.1).max(1e-300)}));
            }
            words.push(json!({"id": id, "orders": rows}));
        }
        let vo: Vec<i64> = da["V_orders"].as_array().ok_or("V_orders")?.iter().map(|x| x.as_i64().unwrap_or(0)).collect();
        let mut role = vec![];
        let mut worst_role = 0.0f64;
        for (i, o) in vo.iter().enumerate() {
            if !(-2..=0).contains(o) {
                continue;
            }
            let (x, y) = (cplx(&da["V_S4_exp_mt"][i])?, cplx(&db["V_S4_exp_mt"][i])?);
            let (u1, u2) = (num(&da["u_V_S4"][i])?, num(&db["u_V_S4"][i])?);
            let (dr, di) = ((x.0 - y.0).abs(), (x.1 - y.1).abs());
            let r = [dr / u1.max(1e-300), di / u1.max(1e-300)];
            worst_role = worst_role.max(r[0]).max(r[1]);
            role.push(json!({"order": o, "abs_diff_re_im": [dr, di], "u_a": u1, "u_b": u2, "ratio_to_u_a_re_im": r,
                "ratio_to_u_a_plus_u_b_re_im": [dr / (u1 + u2).max(1e-300), di / (u1 + u2).max(1e-300)], "rel_diff": (x.0 - y.0).hypot(x.1 - y.1) / x.0.hypot(x.1).max(1e-300)}));
        }
        let pass = worst_word <= 1.0 && worst_role <= 1.0;
        out.push(json!({"event_sha256": sha, "schedule_a": da["schedule"], "schedule_b": db["schedule"], "words": words, "role": role,
            "worst_word_ratio_to_u_a": worst_word, "worst_role_ratio_to_u_a": worst_role, "u_a_covers_difference": pass}));
    }
    Ok(json!({"comparisons": out}))
}

fn five(v: &Value, k: &str) -> Result<Vec<f64>, String> {
    let a = v[k].as_array().ok_or_else(|| format!("missing {k}"))?;
    if a.len() != 5 {
        return Err(format!("{k}: expected 5 orders"));
    }
    a.iter().map(num).collect()
}
/// per member and group comparison with a reference fixture (graphs[stable id].charts["exp|mu=mt"], orders -4..0)
fn reference(fx: &Value, run: &Value, alt: Option<&Value>) -> Result<Value, String> {
    let chart = "exp|mu=mt";
    let graphs = fx["graphs"].as_object().ok_or("fixture without graphs")?;
    let alt_m = match alt { Some(a) => Some(by_sha(a)?), None => None };
    let mut out = vec![];
    for (sha, e) in by_sha(run)? {
        let d = &e["diag"];
        let ad = alt_m.as_ref().and_then(|m| m.get(&sha)).map(|x| &x["diag"]);
        let mut members = vec![];
        let (mut gre, mut gim, mut gur, mut gui) = ([0.0f64; 5], [0.0f64; 5], [0.0f64; 5], [0.0f64; 5]);
        for (name, sid) in hepkit_q11::ROSTER {
            let g = graphs.get(sid).ok_or_else(|| format!("fixture lacks {name}"))?;
            if g["name"].as_str() != Some(name) {
                return Err(format!("name/stable id mismatch for {name}"));
            }
            let c = &g["charts"][chart];
            let (r, i) = (five(c, "re")?, five(c, "im")?);
            let (a1, a2, b1, b2) = (five(c, "unc_re")?, five(c, "unc_im")?, five(c, "round_re")?, five(c, "round_im")?);
            let mut rows = vec![];
            for k in 0..5 {
                gre[k] += r[k];
                gim[k] += i[k];
                gur[k] += a1[k] + b1[k];
                gui[k] += a2[k] + b2[k];
                let o = cplx(&d["per_word_V_exp_mt"][name][k])?;
                let u = num(&d["per_word_u_V"][name][k])?;
                let ind = match ad { Some(x) => { let y = cplx(&x["per_word_V_exp_mt"][name][k])?; Some([(o.0 - y.0).abs(), (o.1 - y.1).abs()]) } None => None };
                let (dr, di) = (o.0 - r[k], o.1 - i[k]);
                rows.push(json!({"order": k as i32 - 4, "ours": [o.0, o.1], "u": u, "ref": [r[k], i[k]], "u_ref": [a1[k] + b1[k], a2[k] + b2[k]],
                    "diff": [dr, di], "diff_over_u": [dr.abs() / u.max(1e-300), di.abs() / u.max(1e-300)],
                    "norm_dev": [dr.abs() / (u + a1[k] + b1[k]).max(1e-300), di.abs() / (u + a2[k] + b2[k]).max(1e-300)],
                    "abs_prod_minus_alt_re_im": ind}));
            }
            members.push(json!({"name": name, "orders": rows}));
        }
        let plu = &fx["package_level_uncertainty"]["benchmarks/qqbar-bridge-top-current"][chart];
        let pkg = if plu.is_null() { None } else { Some((five(plu, "unc_re")?, five(plu, "unc_im")?)) };
        let mut group = vec![];
        for k in 0..5 {
            let o = cplx(&d["V_S4_exp_mt"][k])?;
            let u = num(&d["u_V_S4"][k])?;
            let (ur, ui) = match &pkg { Some((p1, p2)) => (gur[k] + p1[k], gui[k] + p2[k]), None => (gur[k], gui[k]) };
            let ind = match ad { Some(x) => { let y = cplx(&x["V_S4_exp_mt"][k])?; Some([(o.0 - y.0).abs(), (o.1 - y.1).abs()]) } None => None };
            let (dr, di) = (o.0 - gre[k], o.1 - gim[k]);
            group.push(json!({"order": k as i32 - 4, "ours": [o.0, o.1], "u": u, "ref": [gre[k], gim[k]], "u_ref_incl_package": [ur, ui],
                "diff": [dr, di], "diff_over_u": [dr.abs() / u.max(1e-300), di.abs() / u.max(1e-300)],
                "norm_dev": [dr.abs() / (u + ur).max(1e-300), di.abs() / (u + ui).max(1e-300)],
                "abs_prod_minus_alt_re_im": ind, "rel_diff_abs": dr.hypot(di) / gre[k].hypot(gim[k]).max(1e-300)}));
        }
        out.push(json!({"event_sha256": sha, "chart": chart, "members": members, "group": group}));
    }
    Ok(json!({"reference": out}))
}

fn real_main(a: Vec<String>) -> Result<Value, (i32, String)> {
    let usage = |m: &str| (2, m.to_string());
    let rt = |m: String| (1, m);
    let mode = a.get(1).cloned().unwrap_or_default();
    let t_proc = Instant::now();
    let mut out = serde_json::Map::new();
    out.insert("start".into(), snap());
    match mode.as_str() {
        "run" => {
            let (sname, files) = if a.get(2).map(|s| s.as_str()) == Some("--schedule") {
                (a.get(3).cloned().ok_or_else(|| usage("missing schedule"))?, a[4..].to_vec())
            } else {
                ("prod".to_string(), a[2..].to_vec())
            };
            let sch = schedule_of(&sname).map_err(|e| usage(&e))?;
            out.insert("schedule_name".into(), sname.clone().into());
            out.insert("schedule".into(), format!("{:?}", sch).into());
            let t = Instant::now();
            let q = hepkit_q11::Q11::with_schedule(sch).map_err(|e| usage(&e))?;
            out.insert("setup_seconds".into(), q.setup_seconds.into());
            out.insert("setup_wall_s".into(), t.elapsed().as_secs_f64().into());
            out.insert("after_setup".into(), snap());
            let mut evs = vec![];
            for f in &files {
                let ev = rd(f).map_err(|e| usage(&e))?;
                let c0 = cpu();
                let t = Instant::now();
                let r = q.evaluate_full(&ev);
                let wall = t.elapsed().as_secs_f64();
                let c1 = cpu();
                let rec = match r {
                    Ok((l, d)) => json!({"file": f, "ok": true, "wall_s": wall, "cpu_s": (c1.0 - c0.0) + (c1.1 - c0.1), "line": l, "diag": d, "after": snap()}),
                    Err(e) => json!({"file": f, "ok": false, "wall_s": wall, "cpu_s": (c1.0 - c0.0) + (c1.1 - c0.1), "error": e}),
                };
                evs.push(rec);
            }
            out.insert("events".into(), evs.into());
        }
        "controls" => {
            if a.len() < 5 {
                return Err(usage("controls <A> <X> <O>"));
            }
            let q = hepkit_q11::Q11::setup();
            for (tag, f) in [("A", &a[2]), ("A_repeat", &a[2]), ("X_exchange_p1p2", &a[3]), ("O_orientation_flip", &a[4])] {
                let t = Instant::now();
                let (l, d) = q.evaluate_full(&rd(f).map_err(|e| usage(&e))?).map_err(rt)?;
                out.insert(tag.into(), json!({"wall_s": t.elapsed().as_secs_f64(), "line": l, "V_S4_exp_mt": d["V_S4_exp_mt"], "u_V_S4": d["u_V_S4"],
                    "per_word_S4_hi": d["per_word_S4_hi"], "all_internal_gates_pass": d["all_internal_gates_pass"]}));
            }
        }
        "validate" | "truth" => {
            let ev = rd(a.get(2).ok_or_else(|| usage("missing event"))?).map_err(|e| usage(&e))?;
            let nq: usize = match a.get(3) { Some(x) => x.parse().map_err(|_| usage("nq"))?, None => if mode == "validate" { 54 } else { 40 } };
            let _ = hepkit_q11::setup();
            let t = Instant::now();
            let v = if mode == "validate" { hepkit_q11::validate(&ev, nq) } else { hepkit_q11::truth_bubble(&ev, nq) }.map_err(rt)?;
            out.insert(mode.clone(), v);
            out.insert("wall_s".into(), t.elapsed().as_secs_f64().into());
        }
        "witness" => {
            let mut v = vec![];
            for f in &a[2..] {
                v.push(hepkit_q11::pole_witness(&rd(f).map_err(|e| usage(&e))?).map_err(rt)?);
            }
            out.insert("witness".into(), v.into());
        }
        "pick" => {
            let txt = rd(a.get(2).ok_or_else(|| usage("missing file"))?).map_err(|e| usage(&e))?;
            let mut tried = vec![];
            let mut chosen = Value::Null;
            for l in txt.lines() {
                let line = format!("{l}\n");
                let r = hepkit_q11::check_input(&line);
                tried.push(json!({"line": l, "accepted": r.is_ok(), "error": r.err()}));
                if tried.last().unwrap()["accepted"] == true {
                    chosen = l.into();
                    break;
                }
            }
            out.insert("tried".into(), tried.into());
            out.insert("chosen".into(), chosen);
        }
        "compare" => {
            let (x, y) = (a.get(2).ok_or_else(|| usage("compare <a> <b>"))?, a.get(3).ok_or_else(|| usage("compare <a> <b>"))?);
            out.insert("compare".into(), compare(&rj(x).map_err(|e| usage(&e))?, &rj(y).map_err(|e| usage(&e))?).map_err(rt)?);
        }
        "reference" => {
            let fx = rj(a.get(2).ok_or_else(|| usage("reference <fixture> <run> [alt]"))?).map_err(|e| usage(&e))?;
            let run = rj(a.get(3).ok_or_else(|| usage("reference <fixture> <run> [alt]"))?).map_err(|e| usage(&e))?;
            let alt = match a.get(4) { Some(p) => Some(rj(p).map_err(|e| usage(&e))?), None => None };
            out.insert("reference".into(), reference(&fx, &run, alt.as_ref()).map_err(rt)?);
        }
        _ => return Err(usage("usage: q11-timing run|controls|validate|witness|truth|pick|compare|reference ...")),
    }
    out.insert("end".into(), snap());
    out.insert("process_wall_s".into(), t_proc.elapsed().as_secs_f64().into());
    Ok(Value::Object(out))
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    match real_main(a) {
        Ok(v) => println!("{}", serde_json::to_string(&v).unwrap_or_default()),
        Err((c, m)) => {
            eprintln!("ERROR: {m}");
            std::process::exit(c);
        }
    }
}
