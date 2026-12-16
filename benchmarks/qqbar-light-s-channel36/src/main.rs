use q36::alg::*;
use q36::event::{self, gerr};
use q36::kin::*;
use q36::phys::*;
use q36::sjson::{canonical, parse_strict};
use q36::{clock_info, peak_rss_kib, proc_cpu_s, thread_cpu_s};
use serde_json::{json, Value};
use std::collections::BTreeMap;
use std::io::Write;
#[cfg(unix)]
use std::os::unix::fs::OpenOptionsExt;
use std::time::Instant;
use symbolica::prelude::*;

// ------------------------------------------------------------------ strict CLI
struct Args {
    v: BTreeMap<String, Vec<String>>,
    flags: Vec<String>,
}
/// every flag must be declared; value flags take exactly the following tokens up to the next --flag
fn parse_args(a: &[String], value_flags: &[&str], bool_flags: &[&str]) -> Result<Args, String> {
    let mut v: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let mut flags = vec![];
    let mut i = 2;
    while i < a.len() {
        let k = a[i].as_str();
        if bool_flags.contains(&k) {
            if flags.iter().any(|f| f == k) {
                return Err(gerr("args", format!("repeated {k}")));
            }
            flags.push(k.to_string());
            i += 1;
        } else if value_flags.contains(&k) {
            let mut vals = vec![];
            i += 1;
            while i < a.len() && !(a[i].starts_with("--") && a[i].len() > 2 && a[i].as_bytes()[2].is_ascii_alphabetic()) {
                vals.push(a[i].clone());
                i += 1;
            }
            if vals.is_empty() {
                return Err(gerr("args", format!("{k} needs a value")));
            }
            v.entry(k.to_string()).or_default().extend(vals);
        } else {
            return Err(gerr("args", format!("unknown argument {k:?}")));
        }
    }
    Ok(Args { v, flags })
}
impl Args {
    fn one(&self, k: &str) -> Result<String, String> {
        match self.v.get(k).map(|x| x.as_slice()) {
            Some([x]) => Ok(x.clone()),
            Some(_) => Err(gerr("args", format!("{k} takes exactly one value"))),
            None => Err(gerr("args", format!("{k} is required (no implicit default)"))),
        }
    }
    fn many(&self, k: &str) -> Result<Vec<String>, String> {
        self.v.get(k).cloned().ok_or_else(|| gerr("args", format!("{k} is required (no implicit default)")))
    }
    fn flag(&self, k: &str) -> bool {
        self.flags.iter().any(|f| f == k)
    }
    fn prec(&self) -> Result<u32, String> {
        let p: u32 = self.one("--prec")?.parse().map_err(|_| gerr("args", "--prec"))?;
        if !(64..=4096).contains(&p) {
            return Err(gerr("args", "--prec out of range"));
        }
        Ok(p)
    }
}

fn write_excl(path: &str, v: &Value) -> Result<String, String> {
    let s = serde_json::to_string_pretty(v).unwrap() + "\n";
    write_excl_bytes(path, s.as_bytes())
}
fn write_excl_bytes(path: &str, b: &[u8]) -> Result<String, String> {
    let mut o = std::fs::OpenOptions::new();
    o.write(true).create_new(true);
    #[cfg(unix)]
    o.mode(0o600);
    let mut f = o.open(path).map_err(|e| gerr("input", format!("{path}: {e}")))?;
    f.write_all(b).map_err(|e| e.to_string())?;
    Ok(sha_hex(b))
}
fn read_bytes(path: &str) -> Result<Vec<u8>, String> {
    std::fs::read(path).map_err(|e| gerr("input", format!("{path}: {e}")))
}
fn read_json(path: &str) -> Result<(Value, String), String> {
    let b = read_bytes(path)?;
    let v = parse_strict(&b).map_err(|e| if e.starts_with("duplicate") { gerr("dupkey", format!("{path}: {e}")) } else { gerr("shape", format!("{path}: {e}")) })?;
    Ok((v, sha_hex(&b)))
}
/// provenance of this executable: sha256 of every compiled source file (no binary hashing at run time)
fn src_manifest() -> Value {
    q36::source_manifest()
}
fn rel(a: &Float, b: &Float, scale: &Float) -> f64 {
    if scale.is_zero() {
        return (a.clone() - b).to_f64().abs();
    }
    ((a.clone() - b) / scale.clone()).to_f64().abs()
}
fn ser_scale(s: &Ser) -> Float {
    let mut m = Float::with_val(s[0].re.prec(), 0);
    for c in s.iter().take(5) {
        for x in [&c.re, &c.im] {
            let a = x.clone().norm();
            if a > m {
                m = a;
            }
        }
    }
    m
}
fn ser_maxrel(a: &Ser, b: &Ser) -> f64 {
    let sc = ser_scale(a);
    let mut m = 0f64;
    for (x, y) in a.iter().zip(b.iter()) {
        m = m.max(rel(&x.re, &y.re, &sc)).max(rel(&x.im, &y.im, &sc));
    }
    m
}
fn mus_of(ev: &Event) -> Vec<(&str, Rational)> {
    ev.scales.iter().map(|(l, _, x)| (l.as_str(), x.clone())).collect()
}
/// normalized event file -> (json, event, file sha256, validation); validated exactly once
fn load_event(path: &str) -> Result<(Value, Event, String, Value), String> {
    let b = read_bytes(path)?;
    let (v, ev, val) = event::read_normalized(&b)?;
    Ok((v, ev, sha_hex(&b), val))
}

fn order_caveats() -> Value {
    json!({
        "-4": "exact zero in every grouped unit (check C8); reported as exact zero",
        "-3": "physical; reference-checked at archived500 and authors1tev (C1); mu independent (C9)",
        "-2": "physical; reference-checked (C1); own-order errors reported per row by compare",
        "-1": "physical; reference-checked (C1)",
        "0": "physical; reference-checked (C1); bare two-loop finite part only (no |M1|^2, UV, IR or H^(2))",
        "1": "supported by all three groups; NO frozen pass threshold; reported for future O(eps) products only; not a physical order",
        "scope": "36 of 87 qqbar n_l^1 bare s-channel IDs only; no other families assembled; not a channel total",
        "events_without_reference": "values at events other than archived500/authors1tev have no external reference: only internal checks (C2 C4 C9 C10 C11) apply"
    })
}

fn event_json(su: &Setup, ev: &Event, norm: &Value, norm_sha: &str, val: &Value, r: &EventResult, mtx: Option<f64>, stages: &BTreeMap<String, f64>, diag: bool, src: &Value) -> Value {
    let mut charts = serde_json::Map::new();
    for (ck, tab) in &r.charts {
        let mut m = serde_json::Map::new();
        for (k, s) in tab {
            if !diag && k.starts_with("graph:") {
                continue;
            }
            m.insert(k.clone(), ser_json(s));
        }
        charts.insert(ck.clone(), Value::Object(m));
    }
    let first = format!("{}|raw", ev.scales[0].0);
    let mut head = serde_json::Map::new();
    let tab = &r.charts[&first];
    for (g, _) in groups() {
        let s = &tab[&format!("group:{g}")];
        let v0 = &s[4];
        let vm1 = &s[3];
        head.insert(
            g.to_string(),
            json!({
                "eps0_two_re": fstr(&v0.re), "eps0_two_im": fstr(&v0.im),
                "d_eps0_d_ln_s_at_fixed_born_two_re": fstr(&(vm1.re.clone() * Float::with_val(su.prec, -2))),
                "d_eps0_d_ln_s_at_fixed_born_two_im": fstr(&(vm1.im.clone() * Float::with_val(su.prec, -2))),
            }),
        );
    }
    let part = partition_json();
    json!({
        "schema": format!("{}/result/1", q36::SCHEMA_PREFIX),
        "event": ev.name, "input_route": ev.route,
        "input_route_meaning": if ev.route == "exact_chart" { "exact invariant chart read from the raw file (declared unit m_t; no momenta, handedness unknown)" } else { "five exact 4-momenta read from the raw file" },
        "mode": if diag { "diagnostic (per-graph series included)" } else { "production (grouped units only; no diagnostics)" },
        "provenance": {
            "raw_input": norm["raw_source"],
            "normalized_event_file_sha256": norm_sha,
            "event_binding_sha256": norm["event_binding_sha256"],
            "source_manifest": src,
            "coefficient_files_read": su.files_read,
            "coefficient_inputs": coefficient_provenance(),
            "reference_derived_inputs": "none (no comparator, error or reference value file is read on this path)",
            "registered_ids_sha256": IDS_SHA,
            "intended_partition_24_units_sha256": sha_hex(canonical(&part).as_bytes()),
            "groups_sha256": sha_hex(canonical(&groups_json()).as_bytes()),
            "conventions_sha256": sha_hex(canonical(&event::conventions()).as_bytes()),
        },
        "precision_bits": su.prec,
        "conventions": event::conventions(),
        "scales": norm["scales"],
        "order_caveats": order_caveats(),
        "exact_zero_provenance": zero_provenance(),
        "validation": val,
        "masses": {"mt_GeV_exact_used": format!("{}", ev.mt), "mh_GeV_exact_file": format!("{}", ev.mh), "mh2_GeV2_exact_used": format!("{}", ev.mh2)},
        "s_GeV2": fstr(&r.s),
        "born": {
            "overlap_exact_Q": [format!("{}", r.ov_exact[0]), format!("{}", r.ov_exact[1])],
            "overlap": [fstr(&r.ov[0]), fstr(&r.ov[1])],
            "born_sum": fstr(&(r.ov[0].clone() + &r.ov[1])),
            "diagnostic_matrix_route_max_rel": mtx,
            "trace_formula_terms": su.born.terms, "trace_formula_atom_sha256": su.born.atom_sha256
        },
        "headline_first_scale_raw": {"chart": first, "groups": head},
        "charts": charts,
        "registry": REG.iter().map(|r| json!({"name": r.1, "id": r.2, "label": r.0, "born_side": (["t","tbar"][r.3]), "unit": r.4})).collect::<Vec<_>>(),
        "grouped_units": {"count": N_GROUPED_UNITS, "partition": part, "kept_pruned": su.units.iter().map(|u| json!([u.key, u.kept, u.pruned])).collect::<Vec<_>>()},
        "event_stage_seconds": stages,
    })
}

fn born_check(su: &Setup, ev: &Event, r: &EventResult) -> Option<f64> {
    born_matrix(ev, su.prec).map(|m| {
        let mut x = 0f64;
        for k in 0..2 {
            x = x.max(rel(&m[k].re, &r.ov[k], &r.ov[k])).max((m[k].im.clone() / r.ov[k].clone()).to_f64().abs());
        }
        x
    })
}

/// evaluate an already validated event and build its output object (no second validation)
fn eval_event(su: &Setup, norm: &Value, sha: &str, ev: &Event, val: &Value, diag: bool, bcheck: bool, src: &Value, st: &mut BTreeMap<String, f64>) -> Value {
    let t = Instant::now();
    let r = evaluate(su, ev, &mus_of(ev), Mut::None, diag);
    st.insert("born_exact_and_grouped_charts".into(), t.elapsed().as_secs_f64());
    let mtx = if bcheck {
        let t = Instant::now();
        let m = born_check(su, ev, &r);
        st.insert("diagnostic_born_matrix_check".into(), t.elapsed().as_secs_f64());
        m
    } else {
        None
    };
    let t = Instant::now();
    let j = event_json(su, ev, norm, sha, val, &r, mtx, st, diag, src);
    st.insert("output_build".into(), t.elapsed().as_secs_f64());
    j
}
/// normalized event file -> strict read -> validate once -> evaluate -> output object
fn run_event(su: &Setup, path: &str, diag: bool, bcheck: bool, src: &Value) -> Result<(Value, BTreeMap<String, f64>), String> {
    let mut st = BTreeMap::new();
    let t = Instant::now();
    let (norm, ev, sha, val) = load_event(path)?;
    st.insert("read_strict_parse_validate".into(), t.elapsed().as_secs_f64());
    let j = eval_event(su, &norm, &sha, &ev, &val, diag, bcheck, src, &mut st);
    Ok((j, st))
}

/// explicit normalization declarations shared by `normalize`, `run` and the timing plan
fn norm_args_from(x: &Args) -> Result<event::NormArgs, String> {
    let chart = match x.v.get("--chart") {
        Some(v) if v.len() == 2 => Some((v[0].clone(), v[1].clone())),
        Some(_) => return Err(gerr("args", "--chart KEY UNIT_MT_DECIMAL")),
        None => None,
    };
    if chart.is_some() == x.v.contains_key("--momenta-key") {
        return Err(gerr("args", "exactly one of --chart KEY UNIT_MT or --momenta-key KEY is required"));
    }
    let mut scales = vec![];
    for s in x.v.get("--mu2").cloned().unwrap_or_default() {
        let (l, t) = s.rsplit_once(':').ok_or_else(|| gerr("scale", format!("--mu2 LABEL:TOKEN expected, got {s:?}")))?;
        scales.push((l.to_string(), t.to_string()));
    }
    Ok(event::NormArgs {
        name: x.one("--name")?, channel: x.one("--channel")?, units: x.one("--units")?,
        roles: x.one("--roles")?.split(',').map(|s| s.to_string()).collect(),
        mt_key: x.one("--mt-key")?, mh_key: x.one("--mh-key")?, momenta_key: x.one("--momenta-key").ok(), chart, scales,
    })
}
const NORM_FLAGS: [&str; 11] = ["--raw", "--name", "--channel", "--units", "--roles", "--mt-key", "--mh-key", "--momenta-key", "--chart", "--mu2", "--event-out"];
fn base_name(p: &str) -> String {
    std::path::Path::new(p).file_name().and_then(|s| s.to_str()).unwrap_or("raw").to_string()
}

fn cmd_normalize(a: &[String]) -> Result<(), String> {
    let x = parse_args(a, &NORM_FLAGS, &[])?;
    let raw = x.one("--raw")?;
    let b = read_bytes(&raw)?;
    let na = norm_args_from(&x)?;
    let (n, _, _) = event::normalize(&b, &base_name(&raw), &na)?;
    let h = write_excl(&x.one("--event-out")?, &n)?;
    println!("{}", json!({"written_sha256": h, "event_binding_sha256": n["event_binding_sha256"], "handedness": n["handedness"]}));
    Ok(())
}

/// production command: raw 5-momentum (or exact chart) file -> explicit normalization and exact
/// validation (once) -> normalized event written -> grouped evaluation -> result written. One event.
fn cmd_run(a: &[String]) -> Result<(), String> {
    let t0 = Instant::now();
    let (c0, p0) = (thread_cpu_s(), proc_cpu_s());
    let mut flags: Vec<&str> = NORM_FLAGS.to_vec();
    flags.extend(["--repo", "--prec", "--out"]);
    let x = parse_args(a, &flags, &[])?;
    let prec = x.prec()?;
    let repo = x.one("--repo")?;
    let raw = x.one("--raw")?;
    let (ev_out, out) = (x.one("--event-out")?, x.one("--out")?);
    let na = norm_args_from(&x)?;
    let src = src_manifest();
    let ts = Instant::now();
    let tc = thread_cpu_s();
    let su = setup(&repo, prec, false).map_err(map_setup_err)?;
    let setup_s = (ts.elapsed().as_secs_f64(), thread_cpu_s() - tc);
    let mut st = BTreeMap::new();
    let t = Instant::now();
    let b = read_bytes(&raw)?;
    st.insert("read_raw".into(), t.elapsed().as_secs_f64());
    let t = Instant::now();
    let (norm, ev, val) = event::normalize(&b, &base_name(&raw), &na)?;
    st.insert("normalize_and_exact_validation".into(), t.elapsed().as_secs_f64());
    let t = Instant::now();
    let nsha = write_excl(&ev_out, &norm)?;
    st.insert("write_normalized_event".into(), t.elapsed().as_secs_f64());
    let mut j = eval_event(&su, &norm, &nsha, &ev, &val, false, false, &src, &mut st);
    j["timing"] = json!({"setup_wall_s": setup_s.0, "setup_thread_cpu_s": setup_s.1, "setup_stage_seconds": su.stage_s, "event_stage_seconds": st,
        "process_wall_s_before_result_write": t0.elapsed().as_secs_f64(), "thread_cpu_s_before_result_write": thread_cpu_s() - c0, "peak_rss_kib": peak_rss_kib(), "clocks": clock_info(),
        "note": "wall/CPU before the final result write; the external harness measures the full process"});
    let h = write_excl(&out, &j)?;
    println!("{}", json!({"event": ev.name, "event_written_sha256": nsha, "event_binding_sha256": norm["event_binding_sha256"], "result_written_sha256": h,
        "wall_s": t0.elapsed().as_secs_f64(), "thread_cpu_s": thread_cpu_s() - c0, "process_cpu_s": proc_cpu_s() - p0, "peak_rss_kib": peak_rss_kib()}));
    Ok(())
}

fn cmd_eval(a: &[String]) -> Result<(), String> {
    let t0 = Instant::now();
    let (c0, p0) = (thread_cpu_s(), proc_cpu_s());
    let x = parse_args(a, &["--repo", "--prec", "--event", "--out"], &["--diag", "--born-check"])?;
    let inputs = x.one("--repo")?;
    let prec = x.prec()?;
    let evs = x.many("--event")?;
    let outs_p = x.many("--out")?;
    if evs.len() != outs_p.len() {
        return Err(gerr("args", "--event and --out counts differ"));
    }
    let src = src_manifest();
    let ts = Instant::now();
    let su = setup(&inputs, prec, x.flag("--diag")).map_err(map_setup_err)?;
    let setup_s = ts.elapsed().as_secs_f64();
    let mut outs = vec![];
    for (ev, out) in evs.iter().zip(outs_p.iter()) {
        let (mut j, st) = run_event(&su, ev, x.flag("--diag"), x.flag("--born-check"), &src)?;
        j["timing"] = json!({"setup_stage_seconds": su.stage_s, "setup_wall_s": setup_s, "event_stage_seconds": st,
            "process_wall_s_so_far": t0.elapsed().as_secs_f64(), "thread_cpu_s_so_far": thread_cpu_s() - c0, "process_cpu_s_so_far": proc_cpu_s() - p0,
            "peak_rss_kib": peak_rss_kib(), "clocks": clock_info()});
        let h = write_excl(out, &j)?;
        outs.push(json!([ev, out, h]));
    }
    println!("{}", json!({"outputs": outs, "wall_s": t0.elapsed().as_secs_f64(), "thread_cpu_s": thread_cpu_s() - c0, "process_cpu_s": proc_cpu_s() - p0, "peak_rss_kib": peak_rss_kib(), "source_manifest_sha256": src["manifest_sha256"]}));
    Ok(())
}
fn map_setup_err(e: String) -> String {
    if e.starts_with("GUARD[") {
        e
    } else if e.contains("pin mismatch") {
        gerr("pin", e)
    } else if e.contains("No such file") || e.contains("os error") {
        gerr("input", e)
    } else {
        e
    }
}

// ------------------------------------------------------------------ displaced events (generalized angles)
fn cmd_displace(a: &[String]) -> Result<(), String> {
    let x = parse_args(a, &["--event", "--out", "--name", "--sqrt-s-ratio", "--ph-ratio", "--h-dtheta", "--h-dphi", "--t-dtheta", "--t-dphi"], &[])?;
    let prec = 256;
    let (norm, ev, sha, _) = load_event(&x.one("--event")?)?;
    let p = ev.p.clone().ok_or_else(|| gerr("args", "displace needs a momenta-route event"))?;
    let z = Float::with_val(prec, 0);
    let f = |x: &Rational| z.from_rational(x);
    let rq = |k: &str| -> Result<Rational, String> { parse_q(&x.one(k)?).map_err(|e| gerr("args", format!("{k}: {e}"))) };
    let (rs_ratio, ph_ratio) = (rq("--sqrt-s-ratio")?, rq("--ph-ratio")?);
    let (hdt, hdp, tdt, tdp) = (f(&rq("--h-dtheta")?), f(&rq("--h-dphi")?), f(&rq("--t-dtheta")?), f(&rq("--t-dphi")?));
    let mt = f(&ev.mt);
    let mh = f(&ev.mh);
    let pf: Vec<[Float; 4]> = p.iter().map(|x| [f(&x[0]), f(&x[1]), f(&x[2]), f(&x[3])]).collect();
    for mu in 1..4 {
        if !(p[0][mu].clone() + &p[1][mu]).is_zero() {
            return Err(gerr("args", "source event is not in its CM frame"));
        }
    }
    let s = f(&s_of(&ev));
    let rs2 = s.clone().sqrt() * f(&rs_ratio);
    let n3 = |v: &[Float; 4]| (v[1].clone() * &v[1] + v[2].clone() * &v[2] + v[3].clone() * &v[3]).sqrt();
    // direction (theta, phi) shift: theta' = acos(n_z) + dtheta, phi' = atan2(n_y, n_x) + dphi
    let turn = |n: [Float; 3], dt: &Float, dp: &Float| -> [Float; 3] {
        let th = n[2].clone().acos() + dt;
        let ph = n[1].atan2(&n[0]) + dp;
        [th.sin() * ph.cos(), th.sin() * ph.sin(), th.cos()]
    };
    let ph = n3(&pf[4]);
    let ph2 = ph.clone() * f(&ph_ratio);
    let uh = turn([pf[4][1].clone() / ph.clone(), pf[4][2].clone() / ph.clone(), pf[4][3].clone() / ph.clone()], &hdt, &hdp);
    let eh2 = (ph2.clone() * &ph2 + mh.clone() * &mh).sqrt();
    let higgs = [eh2.clone(), uh[0].clone() * &ph2, uh[1].clone() * &ph2, uh[2].clone() * &ph2];
    let boost = |v: &[Float; 4], b: &[Float; 3]| -> [Float; 4] {
        let b2 = b[0].clone() * &b[0] + b[1].clone() * &b[1] + b[2].clone() * &b[2];
        let g = (z.one() - b2.clone()).sqrt().inv();
        let bp = b[0].clone() * &v[1] + b[1].clone() * &v[2] + b[2].clone() * &v[3];
        let e = g.clone() * (v[0].clone() + &bp);
        let k = if b2.is_zero() { z.clone() } else { (g.clone() - z.one()) * &bp / b2.clone() + g.clone() * &v[0] };
        [e, v[1].clone() + k.clone() * &b[0], v[2].clone() + k.clone() * &b[1], v[3].clone() + k * &b[2]]
    };
    let ptt: [Float; 4] = [pf[2][0].clone() + &pf[3][0], pf[2][1].clone() + &pf[3][1], pf[2][2].clone() + &pf[3][2], pf[2][3].clone() + &pf[3][3]];
    let btt = [ptt[1].clone() / ptt[0].clone(), ptt[2].clone() / ptt[0].clone(), ptt[3].clone() / ptt[0].clone()];
    let top_rest = boost(&pf[2], &[-btt[0].clone(), -btt[1].clone(), -btt[2].clone()]);
    let nt = n3(&top_rest);
    let ndir = turn([top_rest[1].clone() / nt.clone(), top_rest[2].clone() / nt.clone(), top_rest[3].clone() / nt.clone()], &tdt, &tdp);
    let ett2 = rs2.clone() - &eh2;
    let ptt2 = [ett2.clone(), -higgs[1].clone(), -higgs[2].clone(), -higgs[3].clone()];
    let mtt2 = (ett2.clone() * &ett2 - higgs[1].clone() * &higgs[1] - higgs[2].clone() * &higgs[2] - higgs[3].clone() * &higgs[3]).sqrt();
    if !(mtt2 > mt.clone() * z.from_i64(2)) {
        return Err(gerr("threshold", "displaced point below t tbar threshold"));
    }
    let pstar = (mtt2.clone() * &mtt2 / z.from_i64(4) - mt.clone() * &mt).sqrt();
    let half = mtt2.clone() / z.from_i64(2);
    let t_rest = [half.clone(), ndir[0].clone() * &pstar, ndir[1].clone() * &pstar, ndir[2].clone() * &pstar];
    let tb_rest = [half.clone(), -(ndir[0].clone() * &pstar), -(ndir[1].clone() * &pstar), -(ndir[2].clone() * &pstar)];
    let b2 = [ptt2[1].clone() / ptt2[0].clone(), ptt2[2].clone() / ptt2[0].clone(), ptt2[3].clone() / ptt2[0].clone()];
    let top = boost(&t_rest, &b2);
    let atop = boost(&tb_rest, &b2);
    let e = rs2.clone() / z.from_i64(2);
    let p1 = [e.clone(), z.clone(), z.clone(), e.clone()];
    let p2 = [e.clone(), z.clone(), z.clone(), -e.clone()];
    let fmt = |v: &[Float; 4]| v.iter().map(|x| format!("{:.39e}", x)).collect::<Vec<_>>();
    let out = json!({
        "name": x.one("--name")?,
        "recipe": format!("source CM frame; sqrt(s') = {} sqrt(s); Higgs |p_H'| = {} |p_H|, direction theta += {}, phi += {}; top direction in the t tbar rest frame theta += {}, phi += {}; t tbar recoil (pure boosts); masses unchanged; 256-bit Float, 40 significant digits",
            x.one("--sqrt-s-ratio")?, x.one("--ph-ratio")?, x.one("--h-dtheta")?, x.one("--h-dphi")?, x.one("--t-dtheta")?, x.one("--t-dphi")?),
        "source_normalized_event_sha256": sha, "source_event_binding_sha256": norm["event_binding_sha256"],
        "mt_GeV": format!("{}", ev.mt), "mh_GeV": format!("{}", ev.mh),
        "momenta_GeV": [fmt(&p1), fmt(&p2), fmt(&top), fmt(&atop), fmt(&higgs)],
        "generator": format!("{} displace (deterministic 256-bit MPFR; regenerate with the recorded command and compare bytes)", q36::SCHEMA_PREFIX),
    });
    let h = write_excl(&x.one("--out")?, &out)?;
    println!("{}", json!({"written_sha256": h}));
    Ok(())
}

// ------------------------------------------------------------------ negative-control mutations of event files
fn rebind(mut v: Value) -> Value {
    let b = event::binding(&v);
    v["event_binding_sha256"] = json!(b);
    v
}
fn qset(v: &mut Value, i: usize, mu: usize, x: Rational) {
    v["momenta_GeV"][i][mu] = json!(format!("{}", x));
}
fn qget(v: &Value, i: usize, mu: usize) -> Rational {
    parse_q(v["momenta_GeV"][i][mu].as_str().unwrap()).unwrap()
}
pub fn mutate(v: &Value, kind: &str) -> Result<(Value, bool), String> {
    // returns (mutated value, rebind?)
    let mut x = v.clone();
    let mom = !x["momenta_GeV"].is_null();
    let need = |b: bool| if b { Ok(()) } else { Err(gerr("args", format!("{kind} needs the momenta route"))) };
    match kind {
        "onshell_nonconserving" => {
            need(mom)?;
            let (px, py) = (qget(&x, 4, 1), qget(&x, 4, 2));
            qset(&mut x, 4, 1, px.clone() * &qq(3, 5) - &(py.clone() * &qq(4, 5)));
            qset(&mut x, 4, 2, px * &qq(4, 5) + &(py * &qq(3, 5)));
        }
        "negative_energy_top" => {
            need(mom)?;
            let e = qget(&x, 2, 0);
            qset(&mut x, 2, 0, -e);
        }
        "below_threshold" => {
            need(mom)?;
            for i in 0..2 {
                for mu in 0..4 {
                    let c = qget(&x, i, mu);
                    qset(&mut x, i, mu, c * &qq(1, 10));
                }
            }
        }
        "offshell_top" => {
            need(mom)?;
            let e = qget(&x, 2, 0);
            qset(&mut x, 2, 0, e * &qq(1001, 1000));
        }
        "massive_incoming_swap" => {
            need(mom)?;
            let a = x["momenta_GeV"][0].clone();
            x["momenta_GeV"][0] = x["momenta_GeV"][2].clone();
            x["momenta_GeV"][2] = a;
        }
        "nan_component" => {
            need(mom)?;
            x["momenta_GeV"][3][2] = json!("nan");
        }
        "four_momenta" => {
            need(mom)?;
            x["momenta_GeV"].as_array_mut().unwrap().pop();
        }
        "units_TeV" => x["units"] = json!("TeV"),
        "channel_gg" => x["channel"] = json!("gg->ttH"),
        "roles_swapped" => x["roles"] = json!(["q", "qbar", "tbar", "t", "H"]),
        "scale_missing" => x["scales"] = json!([]),
        "scale_inconsistent" => {
            let m = parse_q(x["scales"][0]["mu2_GeV2"].as_str().unwrap()).unwrap();
            x["scales"][0]["mu2_GeV2"] = json!(format!("{}", m * &q(2)));
        }
        "unknown_key" => x["extra"] = json!(1),
        "missing_key" => {
            x.as_object_mut().unwrap().remove("handedness");
        }
        "tamper_no_rebind" => {
            x["name"] = json!(format!("{}-tampered", x["name"].as_str().unwrap()));
            return Ok((x, false));
        }
        "handedness_claim_flipped" => {
            let s = x["handedness"]["levi_civita_det_p1p2p3p4_sign"].as_i64().ok_or_else(|| gerr("args", "needs signed handedness"))?;
            x["handedness"]["levi_civita_det_p1p2p3p4_sign"] = json!(-s);
        }
        "parity_image" => {
            need(mom)?;
            for i in 0..5 {
                let y = qget(&x, i, 2);
                qset(&mut x, i, 2, -y);
            }
            let s = x["handedness"]["levi_civita_det_p1p2p3p4_sign"].as_i64().unwrap_or(0);
            x["handedness"]["levi_civita_det_p1p2p3p4_sign"] = json!(-s);
        }
        "chart_unphysical" => {
            if x["chart"].is_null() {
                return Err(gerr("args", "chart_unphysical needs the chart route"));
            }
            x["chart"]["s_t13_t14_t23_t24"][1] = json!("5");
        }
        "chart_wrong_unit" => {
            if x["chart"].is_null() {
                return Err(gerr("args", "needs the chart route"));
            }
            x["chart"]["unit_mt_GeV"] = json!("0.1733");
        }
        _ => return Err(gerr("args", format!("unknown mutation {kind}"))),
    }
    Ok((x, true))
}
fn cmd_mutate(a: &[String]) -> Result<(), String> {
    let x = parse_args(a, &["--event", "--kind", "--out"], &[])?;
    let kind = x.one("--kind")?;
    let src = read_bytes(&x.one("--event")?)?;
    if kind == "duplicate_key_raw" {
        // duplicate the first top-level key textually (works for raw and normalized files)
        let s = String::from_utf8(src).map_err(|_| gerr("shape", "utf8"))?;
        let i = s.find('"').ok_or_else(|| gerr("shape", "no key"))?;
        let j = s[i + 1..].find('"').unwrap() + i + 1;
        let key = &s[i..=j];
        let out = format!("{}{}: \"dup\",\n  {}", &s[..i], key, &s[i..]);
        let h = write_excl_bytes(&x.one("--out")?, out.as_bytes())?;
        println!("{}", json!({"kind": kind, "written_sha256": h}));
        return Ok(());
    }
    let v = parse_strict(&src).map_err(|e| gerr("shape", e))?;
    let (m, rb) = mutate(&v, &kind)?;
    let m = if rb && m.get("event_binding_sha256").is_some() { rebind(m) } else { m };
    let h = write_excl(&x.one("--out")?, &m)?;
    println!("{}", json!({"kind": kind, "rebound": rb, "written_sha256": h}));
    Ok(())
}

// ------------------------------------------------------------------ physics checks and in-process mutations
fn total(r: &EventResult, chart: &str) -> Ser {
    r.charts[chart]["group:all36"].clone()
}

fn cmd_check(a: &[String]) -> Result<(), String> {
    let t0 = Instant::now();
    let x = parse_args(a, &["--repo", "--events", "--out"], &[])?;
    let inputs = x.one("--repo")?;
    let mut fr = vec![];
    let inp = load_inputs(&inputs, &mut fr).map_err(map_setup_err)?;
    let su = setup(&inputs, 256, true).map_err(map_setup_err)?;
    let su2 = setup(&inputs, 128, false).map_err(map_setup_err)?;
    let events = x.many("--events")?;
    let mut rep = serde_json::Map::new();
    let mut fails: Vec<String> = vec![];
    let put = |rep: &mut serde_json::Map<String, Value>, k: &str, v: Value, pass: bool, fails: &mut Vec<String>| {
        if !pass {
            fails.push(k.to_string());
        }
        rep.insert(k.to_string(), json!({"pass": pass, "detail": v}));
    };
    // C3: exact series vs independent numeric contour (direct complex Gamma), per unit
    {
        let prec = 256;
        let bern = bernoulli(200);
        let z = Float::with_val(prec, 0);
        let rho = qq(1, 8);
        let mm = 128usize;
        let mut worst = 0f64;
        let mut det = serde_json::Map::new();
        for u in &su.units {
            let mut c = vec![];
            let pts: Vec<Complex<Float>> = (0..mm)
                .map(|j| {
                    let ang = z.pi() * z.from_i64(2 * j as i64) / z.from_i64(mm as i64);
                    Complex::new(z.from_rational(&rho) * ang.cos(), z.from_rational(&rho) * ang.sin())
                })
                .collect();
            let vals: Vec<Complex<Float>> = pts.iter().map(|e| u.terms.iter().fold(cz(prec), |acc, t| acc + t.eval_c(e, prec, &bern))).collect();
            for o in LO..=HI {
                let mut acc = cz(prec);
                for (j, v) in vals.iter().enumerate() {
                    let ang = -(z.pi() * z.from_i64(2 * j as i64 * o as i64) / z.from_i64(mm as i64));
                    acc = acc + v.clone() * Complex::new(ang.cos(), ang.sin());
                }
                let r = z.from_rational(&rho);
                let pw = if o >= 0 { r.pow(o as u64) } else { r.pow((-o) as u64).inv() };
                c.push(acc / Complex::new(z.from_i64(mm as i64) * pw, z.clone()));
            }
            let mut sc = z.clone();
            for x in &u.num {
                if x.clone().norm() > sc {
                    sc = x.clone().norm();
                }
            }
            let mut m = 0f64;
            for (i, x) in u.num.iter().enumerate() {
                m = m.max(rel(&c[i].re, x, &sc)).max(if sc.is_zero() { c[i].im.to_f64().abs() } else { (c[i].im.clone() / sc.clone()).to_f64().abs() });
            }
            worst = worst.max(m);
            det.insert(u.key.clone(), json!(m));
        }
        put(&mut rep, "C3_exact_series_vs_numeric_contour", json!({"max_rel": worst, "per_unit": det, "rho": "1/8", "points": mm}), worst <= 1e-25, &mut fails);
    }
    // C5: two algebraic routes for the four incoming product terms (exact equality of series)
    {
        let mut det = serde_json::Map::new();
        let mut ok = true;
        for (u, mem) in [("vertex_A/t", "D094"), ("vertex_A/tbar", "D102"), ("vertex_NA/t", "D030"), ("vertex_NA/tbar", "D035")] {
            let a1 = su.units.iter().find(|x| x.key == u).unwrap();
            let b = build_unit(&inp, &su.sy, &su.cs, u, &[mem], 0, "ibp")?;
            let eq: Vec<bool> = a1.exact.iter().zip(b.exact.iter()).map(|(x, y)| (x.clone() - y).expand().is_zero()).collect();
            ok &= eq.iter().all(|x| *x);
            det.insert(u.to_string(), json!(eq));
        }
        put(&mut rep, "C5_closed_forms_vs_ibp_coefficients_exact", Value::Object(det), ok, &mut fails);
    }
    // C6: t/tbar partner identity (exact)
    {
        let mut ok = true;
        let mut det = vec![];
        for u in UNITS.iter().filter(|x| !x.is_empty()) {
            let a1 = su.units.iter().find(|x| x.key == format!("{u}/t")).unwrap();
            let b = su.units.iter().find(|x| x.key == format!("{u}/tbar")).unwrap();
            let eq = a1.exact.iter().zip(b.exact.iter()).all(|(x, y)| (x.clone() - y).expand().is_zero());
            ok &= eq;
            det.push(json!([u, eq]));
        }
        put(&mut rep, "C6_partner_identity_exact", json!(det), ok, &mut fails);
    }
    // C7: group 2 longitudinal parts cancel per colour set, nonzero per route
    {
        let mut ok = true;
        let mut det = serde_json::Map::new();
        for side in ["H next to t", "H next to tbar"] {
            for col in ["x_CF_TF", "y_CA_TF"] {
                let mut sp = RatFn::c(q(0));
                let mut su_ = RatFn::c(q(0));
                for (_, g) in inp.forms["graphs"].as_object().unwrap() {
                    if g["born_diagram"].as_str() != Some(side) {
                        continue;
                    }
                    let c = parse_q(g["phase_times_colour"][col].as_str().unwrap())?;
                    let kl = &g["K_L"]["alpha^0"];
                    for (cm, acc) in [("c_P", &mut sp), ("c_U", &mut su_)] {
                        let n = kl[cm]["num_eps_low_first"].as_array().unwrap();
                        if n.is_empty() {
                            continue;
                        }
                        let rf = RatFn::new(Poly(n.iter().map(|x| parse_q(x.as_str().unwrap()).unwrap()).collect()), Poly(kl[cm]["den_eps_low_first"].as_array().unwrap().iter().map(|x| parse_q(x.as_str().unwrap()).unwrap()).collect()));
                        *acc = acc.add(&rf.scale(&c));
                    }
                }
                let z = sp.is_zero() && su_.is_zero();
                ok &= z;
                det.insert(format!("{side}|{col}"), json!(z));
            }
        }
        let mut each = true;
        for (_, g) in inp.forms["graphs"].as_object().unwrap() {
            let kl = &g["K_L"]["alpha^0"];
            each &= !(kl["c_P"]["num_eps_low_first"].as_array().unwrap().is_empty() && kl["c_U"]["num_eps_low_first"].as_array().unwrap().is_empty());
        }
        det.insert("every_route_PiL_nonzero".into(), json!(each));
        put(&mut rep, "C7_PiL_cancels_per_colour_set_exact", Value::Object(det), ok && each, &mut fails);
    }
    // C7b: forms.json masters re-derived natively (nested bubbles)
    {
        let mut det = serde_json::Map::new();
        let mut ok = true;
        for m in ["P", "U"] {
            let nat = native_pol_master(m).canonical().unwrap();
            let mm = &inp.forms["masters"][m];
            let mut g = vec![];
            for (c, e) in mm["gamma_signature"].as_object().unwrap() {
                g.push((Lf::new(q(1), parse_q(c).unwrap()), e.as_i64().unwrap() as i32));
            }
            let fm = Term { coef: RatFn::new(Poly(mm["norm"]["num_eps_low_first"].as_array().unwrap().iter().map(|x| parse_q(x.as_str().unwrap()).unwrap()).collect()), Poly(mm["norm"]["den_eps_low_first"].as_array().unwrap().iter().map(|x| parse_q(x.as_str().unwrap()).unwrap()).collect())), gammas: g }.canonical().unwrap();
            let same_sig = format!("{:?}", nat.1.iter().map(|(k, v)| (k.clone(), v.1)).collect::<Vec<_>>()) == format!("{:?}", fm.1.iter().map(|(k, v)| (k.clone(), v.1)).collect::<Vec<_>>());
            let diff = nat.0.add(&fm.0.scale(&q(-1))).is_zero();
            let ratio_m1 = nat.0.add(&fm.0).is_zero();
            ok &= same_sig && diff;
            det.insert(m.into(), json!({"same_gamma_signature": same_sig, "rational_part_equal": diff, "equal_up_to_sign": ratio_m1}));
        }
        put(&mut rep, "C7b_group2_masters_native_nested_bubbles", Value::Object(det), ok, &mut fails);
    }
    // C8: exact zeros
    {
        let mut ok = true;
        let mut det = vec![];
        for u in &su.units {
            let z4 = u.exact[0].is_zero();
            ok &= z4;
            det.push(json!([u.key, z4, u.exact[1].is_zero()]));
        }
        let tad = su.units.iter().filter(|u| u.key.starts_with("pol_tadpole")).all(|u| u.exact.iter().all(|x| x.is_zero()));
        ok &= tad;
        put(&mut rep, "C8_exact_zeros_eps-4_all_units__eps-3_flag__tadpoles_identically_zero", json!({"units": det, "tadpoles_zero": tad}), ok, &mut fails);
    }
    // C12: exact Euclidean pole/series statements of the archived packages (invariant independent)
    {
        let sy = &su.sy;
        let conv = |s: &str| -> Atom { parse!(&s.replace("gE", "q36gE").replace("z", "q36z")) };
        let e = Atom::var(sy.eps);
        let mut det = serde_json::Map::new();
        let mut ok = true;
        // group 3 bare class K (raw): poles.json bare_two_loop_K class: eps^-2 5/4, eps^-1 23/24 + 4*z2 - 5/2*gE
        let mut cls = vec![];
        for u in ["dressed_ggg/t", "light_triangle/t"] {
            cls.push(su.units.iter().find(|x| x.key == u).unwrap());
        }
        // units carry colour prefactors already; poles.json "class" sums K of D096 D097 D032 D034 (same normalisation)
        let km2 = (cls[0].exact[2].clone() + &cls[1].exact[2]).expand();
        let km1 = (cls[0].exact[3].clone() + &cls[1].exact[3]).expand();
        let a2 = (km2.clone() - &conv("5/4")).expand().is_zero();
        let a1 = (km1.clone() - &conv("23/24 + 4*z2 - 5/2*gE")).expand().is_zero();
        ok &= a2 && a1;
        det.insert("G3_class_bare_K_eps-2_eps-1".into(), json!({"mine": [km2.to_string(), km1.to_string()], "equal": [a2, a1], "source": "benchmarks/qqbar-incoming-nonabelian/poles.json bare_two_loop_K class (pinned git blob)"}));
        // group 2: C_F T_F colour total per side, exp measure (x-weighted K_T), eps^-1 = -2, eps^0 = -55/3 + 16 z3
        let mut terms = vec![];
        for (_, g) in inp.forms["graphs"].as_object().unwrap() {
            if g["born_diagram"].as_str() != Some("H next to t") {
                continue;
            }
            let x = parse_q(g["phase_times_colour"]["x_CF_TF"].as_str().unwrap())?;
            if x.is_zero() {
                continue;
            }
            let su3 = parse_q(g["phase_times_colour"]["SU3"].as_str().unwrap())?;
            for t in graph_terms(&inp, g["id"].as_str().and_then(|id| REG.iter().find(|r| r.2 == id)).unwrap().1, "closed")? {
                terms.push(t.with_coef(&RatFn::c(x.clone() / &su3)));
            }
        }
        let red = reduce_terms(&terms);
        let (ex, _, _) = exact_series(sy, &red)?;
        // exp measure: multiply by e^{2 gE eps}
        let mut tot = Atom::num(0);
        for (i, o) in (LO..=HI).enumerate() {
            tot = tot + &(ex[i].clone() * &e.pow(Atom::num(o as i64)));
        }
        let ser = (tot * &(Atom::num(2) * &Atom::var(sy.ge) * &e).exp()).series(sy.eps, 0, 0).map_err(|x| format!("{x:?}"))?;
        let c1 = ser.coefficient(q(-1)).unwrap_or(Atom::num(0)).expand();
        let c0 = ser.coefficient(q(0)).unwrap_or(Atom::num(0)).expand();
        let b1 = (c1.clone() - &conv("-2")).expand().is_zero();
        let b0 = (c0.clone() - &conv("-55/3 + 16*z3")).expand().is_zero();
        ok &= b1 && b0;
        det.insert("G2_CF_TF_total_exp_eps-1_eps0".into(), json!({"mine": [c1.to_string(), c0.to_string()], "equal": [b1, b0], "source": "forms.json colour_totals_per_side CF_TF Pi_T_series exp alpha^0; also the classic 55/12 - 4 zeta3 two-loop vacuum-polarisation constant (recalled, not pinned)"}));
        put(&mut rep, "C12_exact_invariant_independent_statements", Value::Object(det), ok, &mut fails);
    }
    let mut evrep = serde_json::Map::new();
    for path in &events {
        let (v, ev, _, _) = load_event(path)?;
        let mut d = serde_json::Map::new();
        let mus = mus_of(&ev);
        let r = evaluate(&su, &ev, &mus, Mut::None, true);
        let r2 = evaluate(&su2, &ev, &mus, Mut::None, false);
        let first = format!("{}|raw", mus[0].0);
        let first_e = format!("{}|exp", mus[0].0);
        if let Some(m) = born_matrix(&ev, 256) {
            let mut c2 = 0f64;
            for k in 0..2 {
                c2 = c2.max(rel(&m[k].re, &r.ov[k], &r.ov[k])).max((m[k].im.clone() / r.ov[k].clone()).to_f64().abs());
            }
            d.insert("C2_born_trace_vs_matrix_max_rel".into(), json!(c2));
            if !(c2 <= 1e-60) {
                fails.push(format!("C2:{}", ev.name));
            }
        } else {
            d.insert("C2_born_trace_vs_matrix_max_rel".into(), json!("n/a (chart route has no momenta)"));
        }
        let mut c4 = 0f64;
        for (ck, tab) in &r2.charts {
            for (k, s) in tab {
                let s1 = &r.charts[ck][k];
                c4 = c4.max(ser_maxrel(s1, &s.iter().map(|c| Complex::new(Float::with_val(256, 0) + c.re.clone(), Float::with_val(256, 0) + c.im.clone())).collect()));
            }
        }
        d.insert("C4_prec256_vs_prec128_max_rel".into(), json!(c4));
        if !(c4 <= 1e-30) {
            fails.push(format!("C4:{}", ev.name));
        }
        // C9: scale law between every scale pair, exp/raw conversion, eps^-3 mu independence
        {
            let p = 256;
            let z = Float::with_val(p, 0);
            let mut c9 = 0f64;
            let mut e3 = 0f64;
            let t0s = total(&r, &first);
            let l0 = z.from_rational(&mus[0].1).log();
            for (lab, m2) in mus.iter().skip(1) {
                let t1 = total(&r, &format!("{lab}|raw"));
                let xx = (z.from_rational(m2).log() - l0.clone()) * z.from_i64(2);
                let mut conv = vec![];
                for n in 0..t0s.len() {
                    let mut acc = cz(p);
                    let mut fact = z.one();
                    for j in 0..=n {
                        if j > 0 {
                            fact = fact * z.from_i64(j as i64);
                        }
                        acc = acc + t0s[n - j].clone() * Complex::new(xx.clone().pow(j as u64) / fact.clone(), z.clone());
                    }
                    conv.push(acc);
                }
                c9 = c9.max(ser_maxrel(&t1, &conv));
                e3 = e3.max(rel(&t0s[1].re, &t1[1].re, &ser_scale(&t0s)));
            }
            let te = total(&r, &first_e);
            let g = su.cs.ge.clone() * z.from_i64(2);
            let mut conv2 = vec![];
            for n in 0..t0s.len() {
                let mut acc = cz(p);
                let mut fact = z.one();
                for j in 0..=n {
                    if j > 0 {
                        fact = fact * z.from_i64(j as i64);
                    }
                    acc = acc + t0s[n - j].clone() * Complex::new(g.clone().pow(j as u64) / fact.clone(), z.clone());
                }
                conv2.push(acc);
            }
            c9 = c9.max(ser_maxrel(&te, &conv2));
            d.insert("C9_scale_and_measure_laws_max_rel".into(), json!(c9));
            d.insert("C9_eps-3_mu_independence_rel".into(), json!(e3));
            if !(c9 <= 1e-60 && e3 <= 1e-60) {
                fails.push(format!("C9:{}", ev.name));
            }
        }
        {
            let tab = &r.charts[&first];
            let mut acc: Ser = (LO..=1).map(|_| cz(256)).collect();
            for rg in REG.iter() {
                acc = add_ser(&acc, &tab[&format!("graph:{}", rg.1)]);
            }
            let c11 = ser_maxrel(&tab["group:all36"], &acc);
            let lam = Float::with_val(256, 0).from_rational(&qq(3, 7));
            let u = &su.units[0];
            let mu2f = Float::with_val(256, 0).from_rational(&mus[0].1);
            let a1 = unit_series(&u.num, &(r.ov[u.side].clone() * &lam), &r.s, &mu2f, false, &su.cs, Mut::None);
            let b1: Ser = unit_series(&u.num, &r.ov[u.side], &r.s, &mu2f, false, &su.cs, Mut::None).into_iter().map(|c| c * Complex::new(lam.clone(), Float::with_val(256, 0))).collect();
            let lin = ser_maxrel(&b1, &a1);
            d.insert("C11_graphs_sum_to_grouped_total_max_rel".into(), json!(c11));
            d.insert("C11_linearity_in_born_overlap_max_rel".into(), json!(lin));
            if !(c11 <= 1e-60 && lin <= 1e-60) {
                fails.push(format!("C11:{}", ev.name));
            }
        }
        {
            let mut md = serde_json::Map::new();
            for (nm, mu) in [("M2_branch_minus_i0", Mut::Branch), ("M3_conjugation", Mut::Conj), ("M4_colour_sign_group2", Mut::ColourSignG2), ("M5_overall_sign", Mut::OverallSign), ("M6_scale_mu2_x2", Mut::Scale2), ("M7_order_shift", Mut::OrderShift), ("M9_born_side_swap_vertexA", Mut::BornSwapUnit), ("M10_exp_twice", Mut::ExpTwice)] {
                let rm = evaluate(&su, &ev, &mus, mu, false);
                let mut shift = 0f64;
                let mut sum_shift = 0f64;
                for ch in [first.as_str(), first_e.as_str()] {
                    if mu == Mut::BornSwapUnit {
                        shift = shift.max(ser_maxrel(&r.charts[ch]["unit:vertex_A/t"], &rm.charts[ch]["unit:vertex_A/t"]));
                        sum_shift = sum_shift.max(ser_maxrel(&total(&r, ch), &total(&rm, ch)));
                    } else {
                        shift = shift.max(ser_maxrel(&total(&r, ch), &total(&rm, ch)));
                    }
                }
                let det_ = shift > 1e-6;
                if !det_ {
                    fails.push(format!("{nm}:{}", ev.name));
                }
                md.insert(nm.into(), json!({"max_rel_shift": shift, "detected": det_, "sum_level_shift_info": sum_shift}));
            }
            d.insert("mutations".into(), Value::Object(md));
        }
        // M1 (in-process mirror of the CLI negative controls): each must be rejected with the expected guard
        {
            let mut md = serde_json::Map::new();
            let mut allok = true;
            let cases: Vec<(&str, &str)> = if v["momenta_GeV"].is_null() {
                vec![("chart_unphysical", "physical"), ("units_TeV", "units"), ("channel_gg", "channel"), ("roles_swapped", "roles"), ("scale_missing", "scale"), ("scale_inconsistent", "scale"), ("unknown_key", "unknownkey"), ("missing_key", "schema"), ("tamper_no_rebind", "binding")]
            } else {
                vec![("onshell_nonconserving", "conservation"), ("negative_energy_top", "energy"), ("below_threshold", "threshold"), ("offshell_top", "onshell"), ("massive_incoming_swap", "*"), ("nan_component", "shape"), ("four_momenta", "shape"),
                     ("units_TeV", "units"), ("channel_gg", "channel"), ("roles_swapped", "roles"), ("scale_missing", "scale"), ("scale_inconsistent", "scale"), ("unknown_key", "unknownkey"), ("missing_key", "schema"), ("tamper_no_rebind", "binding"), ("handedness_claim_flipped", "binding")]
            };
            for (k, want) in cases {
                let (m, rb) = mutate(&v, k)?;
                let m = if rb && m.get("event_binding_sha256").is_some() { rebind(m) } else { m };
                let b = serde_json::to_vec(&m).unwrap();
                let rj = event::read_normalized(&b).err();
                let ok = match &rj {
                    Some(e) => want == "*" || e.starts_with(&format!("GUARD[{want}]")),
                    None => false,
                };
                allok &= ok;
                md.insert(k.into(), json!({"expected_guard": want, "rejection": rj, "as_expected": ok}));
            }
            if !allok {
                fails.push(format!("M1:{}", ev.name));
            }
            d.insert("M1_negative_event_controls".into(), Value::Object(md));
        }
        // C10 parity image: same values, opposite handedness, different binding
        if !v["momenta_GeV"].is_null() {
            let (m, _) = mutate(&v, "parity_image")?;
            let m = rebind(m);
            let (vp, evp, _) = event::read_normalized(&serde_json::to_vec(&m).unwrap())?;
            let rp = evaluate(&su, &evp, &mus, Mut::None, false);
            let same = rp.ov_exact[0] == r.ov_exact[0] && rp.ov_exact[1] == r.ov_exact[1];
            let mut vals_equal = true;
            for (ck, tab) in &rp.charts {
                for (k, s) in tab {
                    let s0 = &r.charts[ck][k];
                    vals_equal &= s.iter().zip(s0.iter()).all(|(a, b)| a.re == b.re && a.im == b.im);
                }
            }
            let h0 = &v["handedness"]["levi_civita_det_p1p2p3p4_sign"];
            let h1 = &vp["handedness"]["levi_civita_det_p1p2p3p4_sign"];
            let flipped = h0.as_i64().map(|a| a != 0 && Some(-a) == h1.as_i64()).unwrap_or(false);
            let diffbind = vp["event_binding_sha256"] != v["event_binding_sha256"];
            d.insert("C10_parity_image".into(), json!({"exact_overlaps_identical": same, "all_values_bitwise_identical": vals_equal, "handedness": [h0, h1], "handedness_flipped": flipped, "binding_differs": diffbind}));
            if !(same && vals_equal && flipped && diffbind) {
                fails.push(format!("C10:{}", ev.name));
            }
        }
        evrep.insert(ev.name.clone(), Value::Object(d));
    }
    rep.insert("events".into(), Value::Object(evrep));
    {
        let base = ids_json();
        let mut md = serde_json::Map::new();
        let mut v1 = base.clone();
        v1[L2].as_object_mut().unwrap().remove("D086");
        let mut v2 = base.clone();
        v2[L2]["D999"] = json!("1df2413a8f3d1838e101463ea843a32b");
        let mut v3 = base.clone();
        v3[L1]["D000"] = json!("5f2aeb5d0d853f934f53e6ca4eacbec6");
        let mut allr = true;
        for (nm, vv) in [("drop_D086", v1), ("duplicate_id", v2), ("relabel_D000", v3)] {
            let h = sha_hex(compact(&vv).as_bytes());
            let det_ = h != IDS_SHA;
            allr &= det_;
            md.insert(nm.into(), json!({"hash": h, "detected": det_}));
        }
        // partition: every registered ID exactly once in the 24 units
        let part = partition_json();
        let mut all: Vec<String> = part.as_object().unwrap().values().flat_map(|v| v.as_array().unwrap().iter().map(|x| x.as_str().unwrap().to_string())).collect();
        let n = all.len();
        all.sort();
        all.dedup();
        let pok = n == 36 && all.len() == 36 && part.as_object().unwrap().len() == N_GROUPED_UNITS && su.units.len() == N_GROUPED_UNITS;
        md.insert("partition_24_units_each_id_once".into(), json!({"ok": pok, "units": part.as_object().unwrap().len(), "built_units": su.units.len()}));
        allr &= pok;
        if !allr {
            fails.push("M8".into());
        }
        rep.insert("M8_identity_omission_partition".into(), Value::Object(md));
    }
    rep.insert("kernel_files_read".into(), json!(su.files_read));
    let out = json!({"schema": format!("{}/checks/1", q36::SCHEMA_PREFIX), "source_manifest": src_manifest(), "failed": fails, "checks": rep, "wall_s": t0.elapsed().as_secs_f64(), "thread_cpu_s": thread_cpu_s(), "peak_rss_kib": peak_rss_kib()});
    let h = write_excl(&x.one("--out")?, &out)?;
    println!("{}", json!({"failed": out["failed"], "sha256": h}));
    if !fails.is_empty() {
        return Err(gerr("verify", format!("check: {} failed item(s) {:?} (output written)", fails.len(), fails)));
    }
    Ok(())
}

// ------------------------------------------------------------------ timing (frozen executable)
fn med(v: &mut Vec<f64>) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    if n == 0 {
        return f64::NAN;
    }
    if n % 2 == 1 { v[n / 2] } else { 0.5 * (v[n / 2 - 1] + v[n / 2]) }
}
fn stats(v: &[f64]) -> Value {
    let mut w = v.to_vec();
    let mn = w.iter().cloned().fold(f64::INFINITY, f64::min);
    let mx = w.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    json!({"n": v.len(), "median": med(&mut w), "min": mn, "max": mx})
}
/// physics fingerprint of a result object: everything except timing/stage fields
fn physics_fingerprint(j: &Value) -> String {
    let mut x = j.clone();
    if let Some(o) = x.as_object_mut() {
        o.remove("timing");
        o.remove("event_stage_seconds");
    }
    sha_hex(canonical(&x).as_bytes())
}
/// warm in-process timing of the production path. The plan lists cases with exactly the CLI
/// normalization arguments of `run`. Setup once; then rounds 0..=R with the case order rotated each
/// round; every repetition starts from the raw file on disk (read, normalize + exact validation,
/// write normalized event, grouped evaluation, build, serialize, O_EXCL write of a fresh result) and
/// every output is compared with round 0 of its case. Round 0 is reported separately (first touch);
/// medians use rounds 1..=R. The diagnostic Born-matrix check is timed in a separate loop.
fn cmd_time(a: &[String]) -> Result<(), String> {
    let t0 = Instant::now();
    let (c0, p0) = (thread_cpu_s(), proc_cpu_s());
    let x = parse_args(a, &["--repo", "--prec", "--plan", "--rounds", "--outdir", "--out"], &[])?;
    let repo = x.one("--repo")?;
    let prec = x.prec()?;
    let rounds: usize = x.one("--rounds")?.parse().map_err(|_| gerr("args", "--rounds"))?;
    if rounds < 1 {
        return Err(gerr("args", "--rounds >= 1"));
    }
    let outdir = x.one("--outdir")?;
    let (plan, plan_sha) = read_json(&x.one("--plan")?)?;
    if plan["schema"] != json!(format!("{}/timing-plan/1", q36::SCHEMA_PREFIX)) {
        return Err(gerr("schema", "timing plan schema"));
    }
    let mut cases = vec![];
    for c in plan["cases"].as_array().ok_or_else(|| gerr("schema", "plan cases"))? {
        let mut argv: Vec<String> = vec!["q36".into(), "run".into()];
        for t in c.as_array().ok_or_else(|| gerr("schema", "plan case must be an argv list"))? {
            argv.push(t.as_str().ok_or_else(|| gerr("schema", "argv token"))?.to_string());
        }
        let cx = parse_args(&argv, &NORM_FLAGS[..10], &[])?;
        let na = norm_args_from(&cx)?;
        // plan paths are relative to the repository root (--repo), independent of the working directory
        let raw0 = cx.one("--raw")?;
        let raw = if std::path::Path::new(&raw0).is_absolute() { raw0 } else { std::path::Path::new(&repo).join(&raw0).to_string_lossy().to_string() };
        cases.push((na, raw, argv[2..].to_vec()));
    }
    let n = cases.len();
    let src = src_manifest();
    let ts = Instant::now();
    let tc = thread_cpu_s();
    let su = setup(&repo, prec, false).map_err(map_setup_err)?;
    let setup = json!({"wall_s": ts.elapsed().as_secs_f64(), "thread_cpu_s": thread_cpu_s() - tc, "stages": su.stage_s});
    let keys = ["e2e", "read_raw", "normalize_validate", "write_event", "core_grouped_eval", "output_build", "serialize_write_result"];
    let mut wall: Vec<BTreeMap<&str, Vec<f64>>> = (0..n).map(|_| keys.iter().map(|k| (*k, vec![])).collect()).collect();
    let mut cpu: Vec<BTreeMap<&str, Vec<f64>>> = wall.clone();
    let mut first: Vec<Value> = vec![Value::Null; n];
    let mut fp0: Vec<Option<(String, String)>> = vec![None; n];
    let mut mismatches = vec![];
    let mut order_log = vec![];
    let mut evs: Vec<Option<Event>> = (0..n).map(|_| None).collect();
    for r in 0..=rounds {
        let mut ord = vec![];
        for k in 0..n {
            let ci = (r + k) % n;
            ord.push(ci);
            let (na, raw, _) = &cases[ci];
            let mut sw = BTreeMap::new();
            let mut sc = BTreeMap::new();
            let (tw, tcpu) = (Instant::now(), thread_cpu_s());
            let lap = |name: &'static str, w: &mut Instant, c: &mut f64, sw: &mut BTreeMap<&str, f64>, sc: &mut BTreeMap<&str, f64>| {
                let cn = thread_cpu_s();
                sw.insert(name, w.elapsed().as_secs_f64());
                sc.insert(name, cn - *c);
                *w = Instant::now();
                *c = thread_cpu_s();
            };
            let (mut w, mut c) = (Instant::now(), thread_cpu_s());
            let b = read_bytes(raw)?;
            lap("read_raw", &mut w, &mut c, &mut sw, &mut sc);
            let (norm, ev, val) = event::normalize(&b, &base_name(raw), na)?;
            lap("normalize_validate", &mut w, &mut c, &mut sw, &mut sc);
            let nm = ev.name.clone();
            let nsha = write_excl(&format!("{outdir}/{nm}-r{r}.event.json"), &norm)?;
            lap("write_event", &mut w, &mut c, &mut sw, &mut sc);
            let res = evaluate(&su, &ev, &mus_of(&ev), Mut::None, false);
            lap("core_grouped_eval", &mut w, &mut c, &mut sw, &mut sc);
            let st: BTreeMap<String, f64> = BTreeMap::new();
            let j = event_json(&su, &ev, &norm, &nsha, &val, &res, None, &st, false, &src);
            lap("output_build", &mut w, &mut c, &mut sw, &mut sc);
            let sbytes = serde_json::to_string_pretty(&j).unwrap() + "\n";
            write_excl_bytes(&format!("{outdir}/{nm}-r{r}.json"), sbytes.as_bytes())?;
            lap("serialize_write_result", &mut w, &mut c, &mut sw, &mut sc);
            sw.insert("e2e", tw.elapsed().as_secs_f64());
            sc.insert("e2e", thread_cpu_s() - tcpu);
            let fp = (nsha.clone(), physics_fingerprint(&j));
            match &fp0[ci] {
                None => fp0[ci] = Some(fp),
                Some(f) => {
                    if *f != fp {
                        mismatches.push(json!({"case": nm, "round": r}));
                    }
                }
            }
            if r == 0 {
                first[ci] = json!({"wall_s": sw, "thread_cpu_s": sc});
                evs[ci] = Some(ev);
            } else {
                for k in keys {
                    wall[ci].get_mut(k).unwrap().push(sw[k]);
                    cpu[ci].get_mut(k).unwrap().push(sc[k]);
                }
            }
        }
        order_log.push(json!(ord));
    }
    // diagnostics, separately: Born trace vs Dirac-matrix route (momenta route only)
    let mut diag = serde_json::Map::new();
    for ci in 0..n {
        let ev = evs[ci].as_ref().unwrap();
        let res = evaluate(&su, ev, &mus_of(ev), Mut::None, false);
        let (mut bw, mut bc, mut worst) = (vec![], vec![], 0f64);
        for _ in 0..rounds {
            let (t, c) = (Instant::now(), thread_cpu_s());
            match born_check(&su, ev, &res) {
                Some(m) => worst = worst.max(m),
                None => break,
            }
            bw.push(t.elapsed().as_secs_f64());
            bc.push(thread_cpu_s() - c);
        }
        diag.insert(ev.name.clone(), json!({"born_matrix_check_wall_s": stats(&bw), "born_matrix_check_thread_cpu_s": stats(&bc), "max_rel": if bw.is_empty() { Value::Null } else { json!(worst) }}));
    }
    let (mut cpu_gt_wall, mut cpu_gt_wall_max) = (0usize, 0f64);
    for ci in 0..n {
        for (w, c) in wall[ci]["e2e"].iter().zip(cpu[ci]["e2e"].iter()) {
            if c > w {
                cpu_gt_wall += 1;
                cpu_gt_wall_max = cpu_gt_wall_max.max(c - w);
            }
        }
    }
    let mut per = serde_json::Map::new();
    for ci in 0..n {
        let nm = evs[ci].as_ref().unwrap().name.clone();
        let w: serde_json::Map<String, Value> = keys.iter().map(|k| (k.to_string(), stats(&wall[ci][k]))).collect();
        let c: serde_json::Map<String, Value> = keys.iter().map(|k| (k.to_string(), stats(&cpu[ci][k]))).collect();
        per.insert(nm, json!({"argv": cases[ci].2, "first_round0": first[ci], "rounds_1_to_R": {"wall_s": w, "thread_cpu_s": c},
            "raw_s": {"wall": wall[ci].iter().map(|(k, v)| (k.to_string(), json!(v))).collect::<serde_json::Map<String, Value>>(), "cpu": cpu[ci].iter().map(|(k, v)| (k.to_string(), json!(v))).collect::<serde_json::Map<String, Value>>()},
            "fingerprint_round0": {"normalized_event_sha256": fp0[ci].as_ref().unwrap().0, "physics_sha256": fp0[ci].as_ref().unwrap().1}}));
    }
    let out = json!({
        "schema": format!("{}/timing/1", q36::SCHEMA_PREFIX), "source_manifest": src, "plan_sha256": plan_sha,
        "definition": "setup once (pinned coefficient files, identity gate, constants, Born trace derivation, 24 grouped reductions + exact series). Per repetition, from the raw file on disk: read, normalize + exact validation (once), O_EXCL write of the normalized event, grouped evaluation (exact Born overlaps + all charts), output build, pretty serialize + O_EXCL write of a fresh result. Round 0 = first touch (reported separately); rounds 1..R have the case order rotated each round. Every output's physics fingerprint and normalized-event sha256 are compared with round 0 of its case. Thread CPU of the single math thread. Diagnostics timed separately.",
        "clocks": clock_info(),
        "instrumentation": "per repetition 16 clock reads (8 wall + 8 thread CPU) lie inside the e2e window; each CPU-clock read is one clock_gettime call (order 0.1-1 us), i.e. < 0.1% of e2e",
        "cpu_exceeds_wall_runs": cpu_gt_wall, "cpu_exceeds_wall_max_excess_s": cpu_gt_wall_max,
        "precision_bits": prec, "rounds": rounds, "case_order_per_round": order_log, "setup": setup, "cases": per,
        "outputs_compared": n * (rounds + 1), "output_mismatches": mismatches, "diagnostics_separate": diag,
        "process_wall_s": t0.elapsed().as_secs_f64(), "thread_cpu_s": thread_cpu_s() - c0, "process_cpu_s": proc_cpu_s() - p0, "peak_rss_kib": peak_rss_kib()
    });
    let h = write_excl(&x.one("--out")?, &out)?;
    println!("{}", json!({"sha256": h, "process_wall_s": t0.elapsed().as_secs_f64(), "outputs_compared": out["outputs_compared"], "mismatches": out["output_mismatches"].as_array().unwrap().len()}));
    if !mismatches.is_empty() {
        return Err(gerr("verify", format!("time: {} output mismatch(es) (output written)", mismatches.len())));
    }
    Ok(())
}

// ------------------------------------------------------------------ old vs new row hashes
fn cmd_regress(a: &[String]) -> Result<(), String> {
    let x = parse_args(a, &["--old", "--new", "--out"], &[])?;
    let (o, oh) = read_json(&x.one("--old")?)?;
    let (n, nh) = read_json(&x.one("--new")?)?;
    let mut rows = vec![];
    let (mut eq, mut ne, mut missing) = (0usize, 0usize, 0usize);
    let oc = o["charts"].as_object().ok_or_else(|| gerr("shape", "old charts"))?;
    for (ck, tab) in oc {
        for (k, va) in tab.as_object().unwrap() {
            let vb = &n["charts"][ck][k];
            let rh = |v: &Value| sha_hex(canonical(&json!({"chart": ck, "key": k, "two_re": v["two_re"], "two_im": v["two_im"], "exact_zero_re": v["exact_zero_re"], "exact_zero_im": v["exact_zero_im"]})).as_bytes());
            if vb.is_null() {
                missing += 1;
                rows.push(json!({"chart": ck, "key": k, "status": "missing_in_new"}));
                continue;
            }
            let (ha, hb) = (rh(va), rh(vb));
            if ha == hb { eq += 1 } else { ne += 1 }
            rows.push(json!({"chart": ck, "key": k, "old_row_sha256": ha, "new_row_sha256": hb, "equal": ha == hb}));
        }
    }
    let new_only: Vec<String> = n["charts"].as_object().unwrap().keys().filter(|k| !oc.contains_key(*k)).cloned().collect();
    let born_equal = o["born"]["overlap_exact_Q"] == n["born"]["overlap_exact_Q"];
    let binding_equal = !o["provenance"]["event_binding_sha256"].is_null() && o["provenance"]["event_binding_sha256"] == n["provenance"]["event_binding_sha256"];
    let j = json!({"schema": format!("{}/regress/1", q36::SCHEMA_PREFIX), "old_sha256": oh, "new_sha256": nh, "rows_equal": eq, "rows_differ": ne, "rows_missing_in_new": missing,
        "new_only_charts": new_only, "born_overlap_exact_equal": born_equal, "event_binding_equal": binding_equal,
        "old_conventions": o["conventions"], "new_conventions": n["conventions"], "rows": rows});
    let h = write_excl(&x.one("--out")?, &j)?;
    println!("{}", json!({"sha256": h, "equal": eq, "differ": ne, "missing": missing, "born_equal": born_equal, "binding_equal": binding_equal, "new_only_charts": j["new_only_charts"]}));
    if ne > 0 || missing > 0 || eq == 0 || !born_equal || !binding_equal || !j["new_only_charts"].as_array().unwrap().is_empty() {
        return Err(gerr("verify", format!("regress: {ne} differing, {missing} missing row(s), born_equal={born_equal}, binding_equal={binding_equal} (output written)")));
    }
    Ok(())
}

// ------------------------------------------------------------------ C1 public comparisons (block-max + own-order)
fn ff(p: u32, x: f64) -> Float {
    Float::with_val(p, x)
}
fn fl(v: &Value) -> f64 {
    match v {
        Value::String(s) => s.parse().unwrap_or(f64::NAN),
        _ => v.as_f64().unwrap_or(f64::NAN),
    }
}
fn pub_ser(v: &Value, kre: &str, kim: &str) -> Option<(Vec<f64>, Vec<f64>)> {
    let re: Vec<f64> = v.get(kre)?.as_array()?.iter().map(|x| x.as_f64().unwrap_or(f64::NAN)).collect();
    let im: Vec<f64> = v.get(kim)?.as_array()?.iter().map(|x| x.as_f64().unwrap_or(f64::NAN)).collect();
    if re.len() != 6 || im.len() != 6 {
        return None;
    }
    Some((re, im))
}
/// a summand: series key and exact rational weight (colour projections use weights != 1)
type Wk = (String, Rational);
fn sum_w(tab: &BTreeMap<String, Ser>, keys: &[Wk], p: u32) -> Option<Ser> {
    let mut acc: Ser = (LO..=1).map(|_| cz(p)).collect();
    let z = Float::with_val(p, 0);
    for (k, w) in keys {
        let s = tab.get(k)?;
        let wf = Complex::new(z.from_rational(w), z.clone());
        acc = acc.iter().zip(s.iter()).map(|(a, b)| a.clone() + b.clone() * &wf).collect();
    }
    Some(acc)
}
/// member graphs (with weights) of a key, for cancellation factors
fn graphs_of(key: &str, w: &Rational) -> Vec<(String, Rational)> {
    if let Some(n) = key.strip_prefix("graph:") {
        return vec![(n.to_string(), w.clone())];
    }
    let units: Vec<String> = if let Some(u) = key.strip_prefix("sub:") {
        vec![u.to_string()]
    } else if let Some(g) = key.strip_prefix("group:") {
        groups().into_iter().find(|x| x.0 == g).map(|x| x.1.iter().map(|s| s.to_string()).collect()).unwrap_or_default()
    } else if let Some(us) = key.strip_prefix("unit:") {
        let (u, side) = us.split_once('/').unwrap();
        let sd = if side == "t" { 0 } else { 1 };
        return REG.iter().filter(|r| r.4 == u && r.3 == sd).map(|r| (r.1.to_string(), w.clone())).collect();
    } else {
        vec![]
    };
    REG.iter().filter(|r| units.iter().any(|u| u == r.4)).map(|r| (r.1.to_string(), w.clone())).collect()
}
const NEAR_ZERO: f64 = 1e-13;
const OWN_THRESHOLD: f64 = 1e-12;
fn cmp_row(kind: &str, label: &str, keys: &[Wk], ours: &Ser, tab: &BTreeMap<String, Ser>, re: &[f64], im: &[f64], zre: Option<&Vec<bool>>, zim: Option<&Vec<bool>>) -> Value {
    let p = ours[0].re.prec();
    let z = Float::with_val(p, 0);
    let mut m = z.clone();
    for o in 0..5 {
        for x in [re[o], im[o]] {
            let a = ff(p, x.abs());
            if a > m {
                m = a;
            }
        }
    }
    let mut d = 0f64;
    let mut per = vec![];
    let mut zeros = vec![];
    let mut own = vec![];
    let mut own_max = 0f64;
    let mut own_e1 = 0f64;
    let mut investigate = vec![];
    // member graphs for cancellation factors
    let mut mem: Vec<(String, Rational)> = vec![];
    for (k, w) in keys {
        mem.extend(graphs_of(k, w));
    }
    for o in 0..6 {
        let (tr, ti) = (ff(p, re[o]), ff(p, im[o]));
        let dr = rel(&ours[o].re, &tr, &m);
        let di = rel(&ours[o].im, &ti, &m);
        if o < 5 {
            d = d.max(dr).max(di);
        }
        per.push(json!([dr, di]));
        let mut po = vec![];
        for (part, ov, pv, isre) in [("2Re", &ours[o].re, re[o], true), ("2Im", &ours[o].im, im[o], false)] {
            let absd = (ov.clone() - ff(p, pv)).to_f64().abs();
            let blk = if m.is_zero() { f64::NAN } else { absd / m.to_f64() };
            let nz = m.is_zero() || pv.abs() <= NEAR_ZERO * m.to_f64();
            let ro = if nz { None } else { Some(absd / pv.abs()) };
            if let Some(r) = ro {
                if o < 5 { own_max = own_max.max(r) } else { own_e1 = own_e1.max(r) }
                if r > OWN_THRESHOLD {
                    // cancellation factor sum_g |w x graph| / |total| at this order and part, from our own per-graph values
                    let mut sabs = 0f64;
                    for (g, w) in &mem {
                        if let Some(s) = tab.get(&format!("graph:{g}")) {
                            let x = if isre { s[o].re.clone() } else { s[o].im.clone() };
                            sabs += (x * z.from_rational(w)).to_f64().abs();
                        }
                    }
                    let fac = sabs / ov.to_f64().abs();
                    let floor = 4.0 * 2f64.powi(-53) * 10.0 * fac;
                    investigate.push(json!({"order": o as i32 + LO, "part": part, "rel_own": r, "abs": absd, "published": pv, "cancellation_factor_sum_abs_members_over_abs_total": fac,
                        "binary64_explanation_bound_4x2^-53x10xfactor": floor, "explained_by_published_binary64_cancellation": r <= floor, "n_member_graphs": mem.len()}));
                }
            }
            po.push(json!({"part": part, "abs": absd, "abs_over_block": blk, "near_zero": nz, "rel_own": ro}));
        }
        own.push(json!({"order": o as i32 + LO, "parts": po}));
        for (c, ov, theirs, flag) in [("2Re", &ours[o].re, re[o], zre.map(|f| f[o])), ("2Im", &ours[o].im, im[o], zim.map(|f| f[o]))] {
            let our0 = ov.is_zero();
            let wp = Float::with_val(p, 2f64.powi(-((p.min(1000) as i32) - 32)));
            let our0_wp = our0 || ov.clone().norm() <= m.clone() * wp;
            let noise = ff(p, theirs.abs()) <= m.clone() * ff(p, 1e-13);
            if our0 || our0_wp || flag == Some(true) {
                // strict classification exactly as before (only rows that are exact zero on either side)
                let strict = if our0 || flag == Some(true) { json!(our0 == flag.unwrap_or(noise)) } else { Value::Null };
                zeros.push(json!({"order": o as i32 + LO, "part": c, "ours_exact_zero": our0, "ours_abs": ov.clone().norm().to_f64(), "ours_zero_at_working_precision": our0_wp,
                    "published_exact_zero_flag": flag, "published_value": theirs, "agree": strict, "agree_at_working_precision": our0_wp == flag.unwrap_or(noise)}));
            }
        }
    }
    let e1scale = if m.is_zero() { ff(p, re[5].abs().max(im[5].abs())) } else { m.clone() };
    let e1 = rel(&ours[5].re, &ff(p, re[5]), &e1scale).max(rel(&ours[5].im, &ff(p, im[5]), &e1scale));
    let status = if m.is_zero() {
        if ours.iter().take(5).all(|c| c.re.is_zero() && c.im.is_zero()) { "pass_exact_zero_block" } else { "FAIL_nonzero_vs_zero_block" }
    } else if d <= 1e-12 {
        "pass"
    } else if d > 1e-10 {
        "FAIL"
    } else {
        "between_thresholds"
    };
    json!({"kind": kind, "published": label, "ours": keys.iter().map(|(k, w)| json!([k, format!("{}", w)])).collect::<Vec<_>>(), "block_max_abs_published": m.to_f64(), "max_rel_eps_m4_to_0": d,
        "eps1_rel_block": e1, "per_order_rel_block_2Re_2Im": per, "own_order": own, "max_rel_own_eps_m4_to_0": own_max, "max_rel_own_eps1": own_e1,
        "own_order_above_1e-12": investigate, "zero_classification": zeros, "status": status, "zeros_agree": zeros.iter().all(|x| x["agree"] != json!(false)),
        "zeros_agree_at_working_precision": zeros.iter().all(|x| x["agree_at_working_precision"] == json!(true))})
}

fn q36_compare(a: &[String]) -> Result<(), String> {
    let t0 = Instant::now();
    let (c0, p0) = (thread_cpu_s(), proc_cpu_s());
    let x = parse_args(a, &["--repo", "--archived", "--authors1tev", "--prec", "--out"], &[])?;
    let inputs = x.one("--repo")?;
    let out = x.one("--out")?;
    let prec = x.prec()?;
    // published comparator results, read from the same repository by public relative paths (compare only;
    // never on the production path)
    let cp = |f: &str| std::path::Path::new(&inputs).join(f).to_string_lossy().to_string();
    let (br, brh) = read_json(&cp("benchmarks/qqbar-bridge-partners/results.json"))?;
    let (po, poh) = read_json(&cp("benchmarks/qqbar-light-gluon-polarization14/results.json"))?;
    let (na, nah) = read_json(&cp("benchmarks/qqbar-incoming-nonabelian/results.json"))?;
    let mut fr = vec![];
    let inp = load_inputs(&inputs, &mut fr).map_err(map_setup_err)?;
    let su = setup(&inputs, prec, true).map_err(map_setup_err)?;
    let id_of: BTreeMap<&str, &str> = REG.iter().map(|r| (r.2, r.1)).collect();
    let one = q(1);
    let g = |n: &str| (format!("graph:{n}"), q(1));
    let ks = |v: &[&str]| v.iter().map(|x| (x.to_string(), q(1))).collect::<Vec<Wk>>();
    // exact colour projection weights from forms.json: CF_TF part = x C_F T_F / SU3, CA_TF part = y C_A T_F / SU3
    let colw = |n: &str, which: &str| -> Result<Rational, String> {
        let gr = &inp.forms["graphs"][n];
        let su3 = parse_q(gr["phase_times_colour"]["SU3"].as_str().ok_or("SU3")?)?;
        let (c, k) = if which == "CF_TF" { (qq(4, 3) * &qq(1, 2), "x_CF_TF") } else { (q(3) * &qq(1, 2), "y_CA_TF") };
        let xy = parse_q(gr["phase_times_colour"][k].as_str().ok_or("colour")?)?;
        Ok(xy * &c / &su3)
    };
    // pinned membership: polarization14 subset_members (results.json); incoming-nonabelian orientations (analyse.py:40 @2715ff41)
    let members = po["subset_members"].clone();
    let frag_keys = |m: &str| -> Result<Vec<Wk>, String> {
        let (n, which) = m.split_once(':').ok_or("member")?;
        Ok(match which {
            "full" => vec![(format!("graph:{n}"), q(1))],
            "zero" => vec![(format!("graph:{n}"), q(1))],
            "CF_TF" | "CA_TF" => vec![(format!("graph:{n}"), colw(n, which)?)],
            _ => return Err(format!("member kind {which}")),
        })
    };
    let mut rows = vec![];
    let mut unmapped = vec![];
    let mut borns = vec![];
    let mut evinfo = BTreeMap::new();
    for (evn, flag) in [("archived", "--archived"), ("authors1tev", "--authors1tev")] {
        let (norm, ev, sha, val) = load_event(&x.one(flag)?)?;
        let labels: Vec<&str> = ev.scales.iter().map(|s| s.0.as_str()).collect();
        for need in ["mu=mt", "mu2=1GeV2"] {
            if !labels.contains(&need) {
                return Err(gerr("scale", format!("{evn}: normalized event lacks scale label {need}")));
            }
        }
        let r = evaluate(&su, &ev, &mus_of(&ev), Mut::None, true);
        evinfo.insert(evn.to_string(), json!({"normalized_event_sha256": sha, "event_binding_sha256": norm["event_binding_sha256"], "raw": norm["raw_source"], "scales": norm["scales"], "validation": val}));
        let pc = &po["charts"][format!("{evn}|mu=mt|raw")];
        let mut ex = vec![];
        for k in 0..2 {
            let s = pc["born_overlaps_exact"][k].as_str().ok_or("born_overlaps_exact")?;
            ex.push(parse_q(s)? == r.ov_exact[k]);
        }
        let bv = &br["values"][format!("{evn}|mu=mt")];
        let tot = r.ov[0].clone() + &r.ov[1];
        let bsum = ff(prec, bv["born_colour_summed_GeV-2"].as_f64().unwrap_or(f64::NAN));
        borns.push(json!({"event": evn, "exact_rational_equal_polarization14_per_diagram": ex, "bridge_colour_summed_rel": rel(&tot, &bsum, &bsum),
            "bridge_per_diagram_native_rel": (0..2).map(|k| { let x = ff(prec, fl(&bv["born_overlap_per_diagram_native"][k][0])); rel(&r.ov[k], &x, &x) }).collect::<Vec<_>>()}));
        for (scale_ours, scale_br, scale_po) in [("mu=mt", "mu=mt", "mu=mt"), ("mu2=1GeV2", "mu2=1GeV2", "mu2=1")] {
            for meas in ["raw", "exp"] {
                let tab = &r.charts[&format!("{scale_ours}|{meas}")];
                let ctx = format!("{evn}|{scale_ours}|{meas}");
                let push = |kind: &str, src: &str, label: String, keys: Vec<Wk>, pv: &Value, kre: &str, kim: &str, indep: &str, rows: &mut Vec<Value>, unmapped: &mut Vec<Value>| match (pub_ser(pv, kre, kim), sum_w(tab, &keys, prec)) {
                    (Some((re, im)), Some(o)) => {
                        let zr: Option<Vec<bool>> = pv.get("exact_zero_re").and_then(|x| x.as_array()).map(|a| a.iter().map(|b| b.as_bool().unwrap_or(false)).collect());
                        let zi: Option<Vec<bool>> = pv.get("exact_zero_im").and_then(|x| x.as_array()).map(|a| a.iter().map(|b| b.as_bool().unwrap_or(false)).collect());
                        let mut row = cmp_row(kind, &label, &keys, &o, tab, &re, &im, zr.as_ref(), zi.as_ref());
                        row["source"] = json!(src);
                        row["context"] = json!(ctx);
                        row["independence"] = json!(indep);
                        rows.push(row);
                    }
                    _ => unmapped.push(json!({"source": src, "context": ctx, "published": label, "reason": "missing published series or our key"})),
                };
                let bm = &br["values"][format!("{evn}|{scale_br}")][meas];
                if let Some(gr) = bm["graphs"].as_object() {
                    for (id, pv) in gr {
                        let n = id_of.get(id.as_str()).ok_or(format!("unregistered id {id}"))?;
                        push("individual_graph", "bridge-partners", format!("graphs/{id}"), vec![g(n)], pv, "2Re", "2Im", "primary_graph", &mut rows, &mut unmapped);
                    }
                }
                for (sel, keys) in [("incoming_vertex_abelian", ks(&["sub:vertex_A"])), ("incoming_vertex_nonabelian", ks(&["sub:vertex_NA"])), ("incoming_vertex_total", ks(&["group:G1b_incoming_products4"])),
                    ("gluon_bubble", ks(&["sub:gluon_bubble"])), ("ghost_bubble", ks(&["sub:ghost_bubble"])), ("gluon_plus_ghost_bubbles", ks(&["group:G1a_bubble_chains8"])), ("all_12", ks(&["group:G1_bridge12"]))] {
                    push("pooled", "bridge-partners", format!("selections/{sel}/central"), keys, &bm["selections"][sel]["central"], "2Re", "2Im", "linear_combination_of_compared_graphs", &mut rows, &mut unmapped);
                }
                push("pooled_total", "bridge-partners", "total/central".into(), ks(&["group:G1_bridge12"]), &bm["total"]["central"], "2Re", "2Im", "duplicate_of_selections/all_12", &mut rows, &mut unmapped);
                let pc = &po["charts"][format!("{evn}|{scale_po}|{meas}")];
                if let Some(frm) = pc["fragments"].as_object() {
                    for (fk, pv) in frm {
                        let keys = frag_keys(fk)?;
                        let (kind, indep) = if fk.ends_with(":full") { ("individual_graph", if fk.starts_with("D086") || fk.starts_with("D087") { "hardcoded_zero" } else { "primary_graph" }) } else { ("colour_fragment", "exact_colour_projection_of_compared_graph") };
                        push(kind, "polarization14", format!("fragments/{fk}"), keys, pv, "two_re", "two_im", indep, &mut rows, &mut unmapped);
                    }
                }
                let sm = members.as_object().ok_or("subset_members")?;
                for (sub, mm) in sm {
                    let mut keys = vec![];
                    for m in mm.as_array().ok_or("members")? {
                        keys.extend(frag_keys(m.as_str().ok_or("member")?)?);
                    }
                    let colour = mm.as_array().unwrap().iter().any(|m| m.as_str().map(|s| s.ends_with("_TF")).unwrap_or(false));
                    let indep = if sub.contains("tadpole") { "hardcoded_zero" } else if colour { "colour_projected_linear_combination" } else { "linear_combination_of_compared_graphs" };
                    push(if colour { "colour_pooled" } else { "pooled" }, "polarization14", format!("subsets/{sub}"), keys, &pc["subsets"][sub], "two_re", "two_im", indep, &mut rows, &mut unmapped);
                }
                let nm = &na["values"][format!("{evn}|{scale_br}")][meas];
                if let Some(gr) = nm["graphs"].as_object() {
                    for (n, pv) in gr {
                        if pv["id"].as_str() != REG.iter().find(|r| r.1 == n).map(|r| r.2) {
                            return Err(format!("stable id mismatch for {n}"));
                        }
                        let indep = if ["D030", "D035", "D094", "D102"].contains(&n.as_str()) { "cross_package_recheck_of_bridge_graph" } else { "primary_graph" };
                        push("individual_graph", "incoming-nonabelian", format!("graphs/{n}"), vec![g(n)], pv, "2Re", "2Im", indep, &mut rows, &mut unmapped);
                    }
                }
                for (grp, keys, indep) in [("class", ks(&["group:G3_incoming_class8"]), "linear_combination_of_compared_graphs"), ("dressed_ggg", ks(&["sub:dressed_ggg"]), "linear_combination_of_compared_graphs"), ("light_triangle", ks(&["sub:light_triangle"]), "linear_combination_of_compared_graphs"),
                    ("born_H_next_to_t", ks(&["unit:dressed_ggg/t", "unit:light_triangle/t"]), "linear_combination_of_compared_graphs"), ("born_H_next_to_tbar", ks(&["unit:dressed_ggg/tbar", "unit:light_triangle/tbar"]), "linear_combination_of_compared_graphs"),
                    ("control_D098_D106_abelian_dressed", ks(&["sub:control_D098_D106"]), "linear_combination_of_compared_graphs"), ("calibration_D030_D035", ks(&["sub:vertex_NA"]), "cross_package_recheck_of_bridge_graph"), ("calibration_D094_D102", ks(&["sub:vertex_A"]), "cross_package_recheck_of_bridge_graph"),
                    ("triangle_orientation_A", vec![("graph:D096".to_string(), one.clone()), ("graph:D104".to_string(), one.clone())], "membership_from_pinned_analyse.py:40"),
                    ("triangle_orientation_B", vec![("graph:D097".to_string(), one.clone()), ("graph:D105".to_string(), one.clone())], "membership_from_pinned_analyse.py:40")] {
                    push("pooled", "incoming-nonabelian", format!("groups/{grp}"), keys, &nm["groups"][grp], "2Re", "2Im", indep, &mut rows, &mut unmapped);
                }
                for k in nm.as_object().map(|o| o.keys().cloned().collect::<Vec<_>>()).unwrap_or_default() {
                    if k.starts_with("five_flavour") {
                        unmapped.push(json!({"source": "incoming-nonabelian", "context": ctx, "published": k, "reason": "five-flavour block: out of the per-unit n_l scope (not compared)"}));
                    }
                }
            }
        }
    }
    let worst = rows.iter().map(|r| r["max_rel_eps_m4_to_0"].as_f64().unwrap()).fold(0f64, f64::max);
    let worst_e1 = rows.iter().map(|r| r["eps1_rel_block"].as_f64().unwrap()).fold(0f64, f64::max);
    let mut counts: BTreeMap<String, usize> = BTreeMap::new();
    let mut indep: BTreeMap<String, usize> = BTreeMap::new();
    for r in &rows {
        *counts.entry(format!("{}|{}|{}", r["source"].as_str().unwrap(), r["kind"].as_str().unwrap(), r["status"].as_str().unwrap())).or_default() += 1;
        *indep.entry(r["independence"].as_str().unwrap().to_string()).or_default() += 1;
    }
    // per-order summary over all rows, both anchors, own-order and block metrics, near-zero separated
    let mut per_order = serde_json::Map::new();
    for o in 0..6usize {
        let (mut own, mut blk, mut nz_abs_blk, mut n_own, mut n_nz) = (0f64, 0f64, 0f64, 0usize, 0usize);
        let mut worst_row = Value::Null;
        for r in &rows {
            for p in r["own_order"][o]["parts"].as_array().unwrap() {
                let ab = p["abs_over_block"].as_f64().unwrap_or(0.0);
                blk = blk.max(ab);
                if p["near_zero"].as_bool().unwrap() {
                    n_nz += 1;
                    nz_abs_blk = nz_abs_blk.max(ab);
                } else {
                    n_own += 1;
                    let v = p["rel_own"].as_f64().unwrap();
                    if v > own {
                        own = v;
                        worst_row = json!([r["context"], r["source"], r["published"], p["part"]]);
                    }
                }
            }
        }
        per_order.insert(format!("{}", o as i32 + LO), json!({"max_rel_own": own, "worst_own_row": worst_row, "max_abs_over_block": blk, "near_zero_entries": n_nz, "near_zero_max_abs_over_block": nz_abs_blk, "own_entries": n_own,
            "threshold_rel_own": if o < 5 { json!(OWN_THRESHOLD) } else { json!("none (eps^1 unthresholded)") }, "near_zero_definition": "|published| <= 1e-13 x block max"}));
    }
    let investigations: Vec<Value> = rows.iter().flat_map(|r| r["own_order_above_1e-12"].as_array().unwrap().iter().map(move |i| json!({"row": [r["context"], r["source"], r["published"]], "detail": i}))).collect();
    let unexplained = investigations.iter().filter(|i| i["detail"]["order"].as_i64().unwrap() <= 0 && i["detail"]["explained_by_published_binary64_cancellation"] != json!(true)).count();
    let j = json!({"schema": format!("{}/compare/1", q36::SCHEMA_PREFIX), "source_manifest": src_manifest(),
        "check": "C1 frozen block-max (pass <= 1e-12, FAIL > 1e-10) plus own-order |d|/|pub| (near zero: |pub| <= 1e-13 x block max, abs and abs/block reported)",
        "comparators_sha256": {"qqbar-bridge-partners/results.json": brh, "qqbar-light-gluon-polarization14/results.json": poh, "qqbar-incoming-nonabelian/results.json": nah},
        "independence_note": "all rows share coefficient provenance with the reference producers (forms.json, coeffs.json, ported analytic forms): re-evaluation consistency, NOT independent verification; pooled, duplicate, cross-package and colour-projection rows are correlated with the primary graph rows",
        "events": evinfo, "born": borns, "n_rows": rows.len(), "counts": counts, "independence_counts": indep,
        "worst_block_max_rel_eps_m4_to_0": worst, "worst_eps1_rel_block": worst_e1, "per_order_summary": per_order,
        "own_order_investigations": investigations, "own_order_unexplained_eps_le_0": unexplained,
        "all_zero_classifications_agree": rows.iter().all(|r| r["zeros_agree"] == json!(true)),
        "zero_classification_disagreements_strict": rows.iter().filter(|r| r["zeros_agree"] != json!(true)).map(|r| json!([r["context"], r["source"], r["published"]])).collect::<Vec<_>>(),
        "all_zero_classifications_agree_at_working_precision": rows.iter().all(|r| r["zeros_agree_at_working_precision"] == json!(true)),
        "working_precision_zero_definition": format!("|ours| <= 2^-({prec}-32) x block max (colour-projected sums are formed in {prec}-bit Float, not symbolically)"),
        "not_compared": unmapped, "rows": rows,
        "timing": {"wall_s": t0.elapsed().as_secs_f64(), "thread_cpu_s": thread_cpu_s() - c0, "process_cpu_s": proc_cpu_s() - p0, "peak_rss_kib": peak_rss_kib()}});
    let h = write_excl(&out, &j)?;
    let bad_rows: Vec<Value> = rows.iter().filter(|r| !["pass", "pass_exact_zero_block"].contains(&r["status"].as_str().unwrap_or(""))).map(|r| json!([r["context"], r["source"], r["published"], r["status"]])).collect();
    let wp_ok = j["all_zero_classifications_agree_at_working_precision"] == json!(true);
    println!("{}", json!({"sha256": h, "n_rows": j["n_rows"], "rows_not_passing": bad_rows.len(), "strict_zero_disagreements": j["zero_classification_disagreements_strict"].as_array().unwrap().len(), "zeros_agree_at_working_precision": wp_ok, "worst_block": worst, "worst_eps1_block": worst_e1, "unexplained": unexplained, "n_investigations": j["own_order_investigations"].as_array().unwrap().len(), "zeros_agree": j["all_zero_classifications_agree"], "independence": j["independence_counts"]}));
    if !bad_rows.is_empty() || unexplained > 0 || !wp_ok {
        return Err(gerr("verify", format!("compare: {} row(s) not passing {:?}, {unexplained} unexplained own-order miss(es), working-precision zeros agree={wp_ok} (output written)", bad_rows.len(), bad_rows.iter().take(5).collect::<Vec<_>>())));
    }
    Ok(())
}


fn main() {
    let a: Vec<String> = std::env::args().collect();
    let r = match a.get(1).map(|s| s.as_str()) {
        Some("normalize") => cmd_normalize(&a),
        Some("run") => cmd_run(&a),
        Some("eval") => cmd_eval(&a),
        Some("displace") => cmd_displace(&a),
        Some("mutate") => cmd_mutate(&a),
        Some("check") => cmd_check(&a),
        Some("time") => cmd_time(&a),
        Some("compare") => q36_compare(&a),
        Some("regress") => cmd_regress(&a),
        _ => Err(gerr("args", "usage: q36 run|normalize|eval|displace|mutate|check|time|compare|regress ...")),
    };
    if let Err(e) = r {
        eprintln!("ERROR: {e}");
        std::process::exit(event::exit_code(&e));
    }
}
