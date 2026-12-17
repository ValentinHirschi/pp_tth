//! Controls, per-piece evidence and timing for crossline8 (not part of the contract output).
//!   crossline8-check boxes N                   < event  maximal scalar boxes vs analytic (on shell, off shell, +i0)
//!   crossline8-check report N NERR [K RHO] [conj] < event  full evaluation at custom settings with per-piece evidence
//!   crossline8-check single N [K RHO] [conj]      < event  one setting only (errors null, G5 and Z skipped)
//!   crossline8-check production [conj]         < event  production settings with per-piece evidence
//!   `conj` selects the +i0 wrong-branch control (never physical; method and issues say so). Arguments are parsed
//!   strictly: any malformed, partial or extra argument is a usage error (64), never a silent fallback.
//!   crossline8-check sequence FILE...                   one process: setup once, then production evaluate+to_json
//!                                                       per file; wall/CPU/RSS/affinity per step; repeat parity
//!   crossline8-check spawn BIN FILE OUT                 cold isolated CLI run of BIN < FILE, stdout -> OUT, child usage
//! Exit codes: 0 ok, 1 runtime failure / failed parity / affinity change / unsupported measurement, 2 invalid input,
//! 64 usage.
use crossline8::{json::esc, sys, Report};
use std::io::Read;
use std::time::Instant;

fn stdin() -> Result<String, String> {
    let mut s = String::new();
    std::io::stdin().read_to_string(&mut s).map_err(|e| format!("cannot read stdin: {e}"))?;
    Ok(s)
}

fn lau_json(l: &[(i32, crossline8::cx::C)]) -> String {
    let v: Vec<String> = l.iter().map(|(n, z)| format!("\"{n}\":[\"{:e}\",\"{:e}\"]", z.re, z.im)).collect();
    format!("{{{}}}", v.join(","))
}

pub fn report_json(r: &Report) -> String {
    let mut pc = vec![];
    for (set, m) in &r.pieces {
        for (lab, l) in m {
            let tail = r.tails.get(set).and_then(|m| m.get(lab)).map(|t| format!("\"{t:e}\"")).unwrap_or("null".into());
            let floor = r.floors.get(set).and_then(|m| m.get(lab)).map(|v| format!("[{}]", v.iter().map(|x| format!("\"{x:e}\"")).collect::<Vec<_>>().join(","))).unwrap_or("null".into());
            pc.push(format!("{}:{{\"laurent\":{},\"tail\":{tail},\"rounding_floor_64u_eps-4..2\":{floor}}}", esc(&format!("{set}|{lab}")), lau_json(l)));
        }
    }
    let mut pg = vec![];
    for (set, m) in &r.per_graph {
        for (g, l) in m {
            pg.push(format!("{}:{}", esc(&format!("{set}|{g}")), lau_json(l)));
        }
    }
    let ch: Vec<String> = r.per_graph_chart.iter().map(|(g, v)| format!("{}:[{}]", esc(g), v.iter().map(|z| format!("[\"{:e}\",\"{:e}\"]", z.re, z.im)).collect::<Vec<_>>().join(","))).collect();
    let col: Vec<String> = r.colours.iter().map(|(g, c)| format!("{}:\"{c:e}\"", esc(g))).collect();
    let ck: Vec<String> = r.checks.iter().map(|c| format!("{{\"name\":{},\"value\":\"{:e}\",\"threshold\":\"{:e}\",\"pass\":{}}}", esc(&c.name), c.value, c.threshold, c.pass)).collect();
    let ep: Vec<String> = r
        .err_parts
        .iter()
        .map(|p| format!("{{\"two_setting\":[\"{:e}\",\"{:e}\"],\"extraction_tail\":[\"{:e}\",\"{:e}\"],\"cancellation_64u\":[\"{:e}\",\"{:e}\"],\"value_64u\":[\"{:e}\",\"{:e}\"]}}", p[0].0, p[0].1, p[1].0, p[1].1, p[2].0, p[2].1, p[3].0, p[3].1))
        .collect();
    let dg: Vec<String> = r.diagnostics.iter().map(|(k, v)| format!("{}:{}", esc(k), esc(v))).collect();
    format!(
        "{{\"contract\":{},\"checks\":[{}],\"err_parts_eps-4..0\":[{}],\"per_graph_chart_colour_applied_eps-4..0\":{{{}}},\"colours\":{{{}}},\"per_graph_total_raw_mu2_1_colour_stripped\":{{{}}},\"pieces_raw_mu2_1_colour_stripped\":{{{}}},\"diagnostics\":{{{}}}}}",
        crossline8::to_json(r),
        ck.join(","),
        ep.join(","),
        ch.join(","),
        col.join(","),
        pg.join(","),
        pc.join(","),
        dg.join(",")
    )
}

const USAGE: &str = "usage: crossline8-check boxes N [series] | report N NERR [K RHO] [circle] [conj] | single N [K RHO] [circle] [conj] | production [circle] [conj] | sequence FILE... | spawn BIN FILE OUT";

/// Strict parser for the evaluation modes. Physical -i0 unless the trailing literal `conj` is given.
fn parse_eval_args(a: &[String]) -> Result<crossline8::Options, String> {
    let mode = a[1].as_str();
    let mut rest: Vec<&str> = a[2..].iter().map(|s| s.as_str()).collect();
    let conj = rest.last() == Some(&"conj");
    if conj {
        rest.pop();
    }
    let circ = rest.last() == Some(&"circle");
    if circ {
        rest.pop();
    }
    if rest.iter().any(|x| *x == "conj" || *x == "circle") {
        return Err(format!("conj must be the last argument, circle just before it; {USAGE}"));
    }
    let usize_arg = |x: &str, what: &str| -> Result<usize, String> {
        if x.is_empty() || !x.bytes().all(|b| b.is_ascii_digit()) {
            return Err(format!("malformed {what} {x:?}; {USAGE}"));
        }
        x.parse::<usize>().map_err(|_| format!("malformed {what} {x:?}; {USAGE}"))
    };
    let f64_arg = |x: &str, what: &str| -> Result<f64, String> {
        match x.parse::<f64>() {
            Ok(v) if v.is_finite() => Ok(v),
            _ => Err(format!("malformed {what} {x:?}; {USAGE}")),
        }
    };
    let mut opt = match mode {
        "production" => {
            if !rest.is_empty() {
                return Err(format!("production takes no settings; {USAGE}"));
            }
            crossline8::Options::production()
        }
        "report" => {
            if !(rest.len() == 2 || rest.len() == 4) {
                return Err(format!("report needs N NERR [K RHO]; {USAGE}"));
            }
            let mut o = crossline8::Options::reduced(usize_arg(rest[0], "N")?, usize_arg(rest[1], "NERR")?);
            if rest.len() == 4 {
                let (k, r) = (usize_arg(rest[2], "K")?, f64_arg(rest[3], "RHO")?);
                for s in o.settings.iter_mut() {
                    s.k = k;
                    s.rho = r;
                }
            }
            o
        }
        "single" => {
            if !(rest.len() == 1 || rest.len() == 3) {
                return Err(format!("single needs N [K RHO]; {USAGE}"));
            }
            let mut st = crossline8::Setting { n: usize_arg(rest[0], "N")?, ..crossline8::C_SET };
            if rest.len() == 3 {
                st.k = usize_arg(rest[1], "K")?;
                st.rho = f64_arg(rest[2], "RHO")?;
            }
            crossline8::Options { settings: vec![st], conj_i0: false }
        }
        _ => return Err(USAGE.into()),
    };
    opt.conj_i0 = conj;
    if circ {
        for s in opt.settings.iter_mut() {
            s.engine = crossline8::Engine::Circle;
        }
    }
    opt.validate()?;
    Ok(opt)
}

fn code_of(e: &str) -> i32 {
    if e.starts_with("invalid input") { 2 } else { 1 }
}

fn usage_json(u: &sys::Usage) -> String {
    format!("{{\"cpu_s\":{:.6},\"user_s\":{:.6},\"sys_s\":{:.6},\"maxrss_kib\":{}}}", u.cpu_s, u.user_s, u.sys_s, u.maxrss_kib)
}

fn run(a: &[String]) -> Result<i32, (String, i32)> {
    let e1 = |e: String| (e, 1);
    match a.get(1).map(|s| s.as_str()) {
        Some("boxes") => {
            let n: usize = a.get(2).filter(|x| !x.is_empty() && x.bytes().all(|b| b.is_ascii_digit())).and_then(|x| x.parse().ok()).ok_or((USAGE.to_string(), 64))?;
            if !(2..=512).contains(&n) {
                return Err(("N outside 2..=512".into(), 64));
            }
            let engine = match (a.get(3).map(|s| s.as_str()), a.len()) {
                (None, 3) => crossline8::Engine::Circle,
                (Some("series"), 4) => crossline8::Engine::Series,
                _ => return Err((USAGE.into(), 64)),
            };
            let inp = stdin().map_err(e1)?;
            let s = crossline8::check::scalar_box_check_with(&inp, n, (1, 1000), engine).map_err(|e| {
                let c = code_of(&e);
                (e, c)
            })?;
            println!("{s}");
            Ok(0)
        }
        Some("report") | Some("production") | Some("single") => {
            let opt = parse_eval_args(a).map_err(|e| (e, 64))?;
            let inp = stdin().map_err(e1)?;
            let t0 = Instant::now();
            let u0 = sys::self_usage().map_err(e1)?;
            let r = crossline8::evaluate_with(&inp, &opt).map_err(|e| {
                let c = code_of(&e);
                (e, c)
            })?;
            let s = report_json(&r);
            let u1 = sys::self_usage().map_err(e1)?;
            println!("{s}");
            eprintln!("wall_s {:.3} cpu_s {:.3} ru_maxrss_kib {} vmhwm_kib {}", t0.elapsed().as_secs_f64(), u1.cpu_s - u0.cpu_s, u1.maxrss_kib, sys::vmhwm_kib().unwrap_or(-1));
            Ok(0)
        }
        Some("sequence") => {
            let files = &a[2..];
            if files.is_empty() {
                return Err(("usage: sequence FILE...".into(), 64));
            }
            let t0 = Instant::now();
            let u0 = sys::self_usage().map_err(e1)?;
            let aff0 = sys::affinity().map_err(e1)?;
            let mut inputs = vec![];
            for f in files {
                inputs.push(std::fs::read_to_string(f).map_err(|e| (format!("read {f}: {e}"), 1))?);
            }
            let tr = Instant::now();
            let ur = sys::self_usage().map_err(e1)?;
            let ok_setup = crossline8::setup().map(|_| ()).map_err(|e| e.to_string());
            let ws = tr.elapsed().as_secs_f64();
            let us = sys::self_usage().map_err(e1)?;
            let mut rows = vec![format!("{{\"step\":\"read_inputs\",\"wall_s\":{:.6},\"cpu_s\":{:.6}}}", (tr - t0).as_secs_f64(), ur.cpu_s - u0.cpu_s)];
            rows.push(format!("{{\"step\":\"setup\",\"ok\":{},\"wall_s\":{ws:.6},\"cpu_s\":{:.6}}}", ok_setup.is_ok(), us.cpu_s - ur.cpu_s));
            let mut fail = ok_setup.err();
            let mut outs: Vec<(String, String, Option<String>)> = vec![];
            let mut parity = vec![];
            for (f, inp) in files.iter().zip(&inputs) {
                if fail.is_some() {
                    break;
                }
                let aff_b = sys::affinity().map_err(e1)?;
                let t1 = Instant::now();
                let c1 = sys::self_usage().map_err(e1)?;
                let r = crossline8::evaluate_with(inp, &crossline8::Options::production());
                let contract = r.as_ref().map(crossline8::to_json);
                let w = t1.elapsed().as_secs_f64();
                let c2 = sys::self_usage().map_err(e1)?;
                let aff_a = sys::affinity().map_err(e1)?;
                let sha = crossline8::exact::sha_hex(inp.as_bytes());
                let csha = contract.as_ref().map(|c| crossline8::exact::sha_hex(c.as_bytes())).unwrap_or_default();
                rows.push(format!(
                    "{{\"step\":\"evaluate_to_json\",\"file\":{},\"event_sha256\":\"{sha}\",\"ok\":{},\"contract_sha256\":\"{csha}\",\"wall_s\":{w:.6},\"cpu_s\":{:.6},\"ru_maxrss_kib_after\":{},\"vmhwm_kib_after\":{},\"affinity_before\":{:?},\"affinity_after\":{:?},\"wall_from_process_start_s\":{:.6}}}",
                    esc(f),
                    contract.is_ok(),
                    c2.cpu_s - c1.cpu_s,
                    c2.maxrss_kib,
                    sys::vmhwm_kib().unwrap_or(-1),
                    aff_b,
                    aff_a,
                    t0.elapsed().as_secs_f64()
                ));
                if aff_b != aff0 || aff_a != aff0 {
                    fail = Some(format!("affinity changed during {f}"));
                }
                match (&r, contract) {
                    (Ok(rep), Ok(c)) => {
                        if let Some(prev) = outs.iter().find(|o| o.0 == sha) {
                            let same = prev.1 == c;
                            parity.push(format!("{{\"event_sha256\":\"{sha}\",\"contract_bytes_identical\":{same}}}"));
                            if !same {
                                fail = Some(format!("repeat parity failed for {f}"));
                            }
                        }
                        outs.push((sha, c, Some(report_json(rep))));
                    }
                    (Err(e), _) | (_, Err(e)) => {
                        fail = Some(format!("{f}: {e}"));
                    }
                }
            }
            let uend = sys::self_usage().map_err(e1)?;
            let res: Vec<String> = outs.iter().enumerate().map(|(i, o)| format!("{{\"index\":{i},\"event_sha256\":\"{}\",\"report\":{}}}", o.0, o.2.clone().unwrap_or_default())).collect();
            println!(
                "{{\"affinity\":{:?},\"steps\":[{}],\"repeat_parity\":[{}],\"total_wall_s\":{:.6},\"total_self\":{},\"vmhwm_kib\":{},\"failure\":{},\"results\":[{}]}}",
                aff0,
                rows.join(","),
                parity.join(","),
                t0.elapsed().as_secs_f64(),
                usage_json(&uend),
                sys::vmhwm_kib().unwrap_or(-1),
                fail.as_ref().map(|e| esc(e)).unwrap_or("null".into()),
                res.join(",")
            );
            match fail {
                Some(e) => Err((e, 1)),
                None => Ok(0),
            }
        }
        Some("spawn") => {
            let (bin, file, out) = match (a.get(2), a.get(3), a.get(4)) {
                (Some(b), Some(f), Some(o)) => (b, f, o),
                _ => return Err(("usage: spawn BIN FILE OUT".into(), 64)),
            };
            let aff = sys::affinity().map_err(e1)?;
            let c0 = sys::children_usage().map_err(e1)?;
            let fin = std::fs::File::open(file).map_err(|e| (format!("open {file}: {e}"), 1))?;
            let t0 = Instant::now();
            let o = std::process::Command::new(bin).stdin(fin).stderr(std::process::Stdio::inherit()).output().map_err(|e| (format!("spawn: {e}"), 1))?;
            let w = t0.elapsed().as_secs_f64();
            let c1 = sys::children_usage().map_err(e1)?;
            std::fs::write(out, &o.stdout).map_err(|e| (format!("write {out}: {e}"), 1))?;
            let code = o.status.code().unwrap_or(-1);
            println!(
                "{{\"step\":\"cold_isolated_cli\",\"file\":{},\"exit\":{code},\"wall_s\":{w:.6},\"child_cpu_s\":{:.6},\"child_user_s\":{:.6},\"child_sys_s\":{:.6},\"child_ru_maxrss_kib\":{},\"affinity_inherited\":{:?},\"stdout_sha256\":\"{}\",\"stdout_bytes\":{}}}",
                esc(file),
                c1.cpu_s - c0.cpu_s,
                c1.user_s - c0.user_s,
                c1.sys_s - c0.sys_s,
                c1.maxrss_kib,
                aff,
                crossline8::exact::sha_hex(&o.stdout),
                o.stdout.len()
            );
            if code != 0 { Err((format!("child exit {code}"), 1)) } else { Ok(0) }
        }
        _ => Err((USAGE.into(), 64)),
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    match run(&a) {
        Ok(c) => std::process::exit(c),
        Err((e, c)) => {
            eprintln!("error: {e}");
            std::process::exit(c);
        }
    }
}
