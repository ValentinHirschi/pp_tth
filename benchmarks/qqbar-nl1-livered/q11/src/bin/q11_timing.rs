//! one-core timing, controls, validation and comparison driver (one math thread; the caller only waits).
//!   q11-timing run [--schedule prod|ind|hr] <event>...   setup once, then each event as a fresh changed event
//!   q11-timing controls <A> <X> <O>      A, A repeat (bitwise), p1<->p2 exchanged X, orientation-flipped O
//!   q11-timing validate <event> [nq]     separately callable validation route (circle, Ward + drop mutants, E, spin)
//!   q11-timing witness <event>...        structural eps^-4, eps^-3 zero witness and falsifier
//!   q11-timing truth <event> [nq]        scalar-bubble truth control and mutants
//!   q11-timing pick <candidates-file>    first line accepted by check_input
//!   q11-timing identity|mutants <event>...   identity gate alone / identity mutation self-test
//!   q11-timing compare [--allow-repeats] <run1.json> <run2.json>   per word and per role |run1 - run2| / u(run1)
//!   q11-timing reference [--event <event>] <fixture.json|-> <run.json> [<alt-run.json>]   per member and group vs a
//!                                        reference fixture bound to one trusted event (else conditional, exit 3)
//!   q11-timing xcmp [--conditional] <run> i j          orientation pair: difference against 3 (u_i + u_j)
//!   q11-timing cont [--conditional] <run> c p3 m3 p4 m4   continuity from symmetric single-invariant shifts
//!
//! Records (sr27-BB): a run/controls record is `"ok": true` only if the evaluation succeeded and every implemented
//! gate passed (`hepkit_q11::gate_verdict`). Failed records carry no `line`; their numbers appear only under
//! `failed_raw_diagnostics`. Every record carries the exact `input` line. Consumers (compare, reference, xcmp, cont)
//! accept only ok records that also pass the strict gate verdict (so historical `ok: true` rows with a failed or
//! missing gate are rejected), reject nonfinite values, nonfinite or negative uncertainties, malformed or duplicate
//! orders and repeated events (unless `--allow-repeats`), report unmatched events on both sides, and never report a
//! pass for a zero uncertainty with a nonzero difference. xcmp and cont verify the intended event relation exactly
//! from the recorded input lines; without that evidence they refuse, or with `--conditional` print the arithmetic
//! labelled `conditional_arithmetic_only` with `pass` null.
//!
//! sr27-checked-BB: every JSON input is parsed strictly (duplicate object keys are input errors). A usable record also
//! needs a canonical lowercase 64-hex `event_sha256`, a string `input` if one is present (admissible and hashing to the
//! digest; legacy rows without input stay usable but cannot verify relations), and a `line` that parses strictly and
//! agrees with the digest and the diag group coefficients/uncertainties at orders -4..0. Consumed series are validated
//! for every usable row before repeats are suppressed. All derived arithmetic (differences, hypot, sums, accumulations,
//! alternate deltas, scaled thresholds and both ratio operands) must be finite, else input error exit 2 with empty
//! stdout; a null ratio (zero uncertainty, nonzero difference) arises only from finite operands. `all_ok` and exit 0
//! mean completion with every record usable and every relation verified, not a numerical pass: read `pass`,
//! `pass_3u`, `u_a_covers_difference` and the ratios.
//!
//! Exit codes: 0 completed; 3 completed with output on stdout but at least one record failed, an input row was
//! rejected, a match is missing or a relation could not be verified (never a successful comparison); 2 usage or
//! input errors (no stdout); 1 runtime failure (no stdout). Coverage misses (ratio > 1) are results, exit 0.
use serde_json::{Value, json};
use std::time::Instant;

/// read a whole input file (or stdin for "-") with an explicit byte cap; longer inputs are errors, not truncated
fn rd_cap(p: &str, cap: usize) -> Result<String, String> {
    use std::io::Read;
    let mut b = Vec::new();
    let r = if p == "-" {
        std::io::stdin().take(cap as u64 + 1).read_to_end(&mut b)
    } else {
        std::fs::File::open(p).and_then(|f| f.take(cap as u64 + 1).read_to_end(&mut b))
    };
    r.map_err(|e| format!("cannot read {p}: {e}"))?;
    if b.len() > cap {
        return Err(format!("{p}: longer than {cap} bytes"));
    }
    String::from_utf8(b).map_err(|_| format!("{p}: not UTF-8"))
}
/// event file: at most MAX_INPUT_BYTES (+1 so that the library reports over-long inputs itself)
fn rd(p: &str) -> Result<String, String> {
    rd_cap(p, hepkit_q11::MAX_INPUT_BYTES + 1)
}
const JSON_CAP: usize = 256 << 20;
/// duplicate object keys (compared after unescaping) in text that already parsed as JSON
fn dup_keys(s: &str) -> Result<(), String> {
    let b = s.as_bytes();
    // (is_object, expecting_key, keys)
    let mut stack: Vec<(bool, bool, std::collections::BTreeSet<String>)> = vec![];
    let mut i = 0;
    while i < b.len() {
        match b[i] {
            b'"' => {
                let st = i;
                i += 1;
                while i < b.len() && b[i] != b'"' {
                    if b[i] == b'\\' {
                        i += 1;
                    }
                    i += 1;
                }
                if i >= b.len() {
                    return Err("unterminated string".into());
                }
                if let Some(top) = stack.last_mut() {
                    if top.0 && top.1 {
                        let k: String = serde_json::from_str(&s[st..=i]).map_err(|e| format!("key: {e}"))?;
                        if !top.2.insert(k.clone()) {
                            return Err(format!("duplicate JSON key {k:?}"));
                        }
                        top.1 = false;
                    }
                }
            }
            b'{' => stack.push((true, true, Default::default())),
            b'[' => stack.push((false, false, Default::default())),
            b'}' | b']' => {
                stack.pop();
            }
            b',' => {
                if let Some(top) = stack.last_mut() {
                    if top.0 {
                        top.1 = true;
                    }
                }
            }
            _ => {}
        }
        i += 1;
    }
    Ok(())
}
/// strict JSON text: syntax, then no duplicate keys at any depth
fn strict(s: &str) -> Result<Value, String> {
    let v = serde_json::from_str(s).map_err(|e| e.to_string())?;
    dup_keys(s)?;
    Ok(v)
}
fn rj(p: &str) -> Result<Value, String> {
    strict(&rd_cap(p, JSON_CAP)?).map_err(|e| format!("{p}: {e}"))
}
fn sha_hex(s: &str) -> String {
    use sha2::Digest;
    sha2::Sha256::digest(s.as_bytes()).iter().map(|x| format!("{:02x}", x)).collect()
}
fn is_sha(s: &str) -> bool {
    s.len() == 64 && s.bytes().all(|c| c.is_ascii_digit() || (b'a'..=b'f').contains(&c))
}
/// contract coefficient formatting (same as the library): 16 significant decimals, -0 printed as 0
fn dec(x: f64) -> String {
    format!("{:.16e}", if x == 0.0 { 0.0 } else { x })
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
/// finite number (decimal string or JSON number); nonfinite strings such as "inf" or "NaN" are rejected
fn num(v: &Value) -> Result<f64, String> {
    let x = match v {
        Value::String(s) => s.parse::<f64>().map_err(|e| format!("{s}: {e}"))?,
        Value::Number(n) => n.as_f64().ok_or_else(|| "number".to_string())?,
        _ => return Err(format!("not a number: {v}")),
    };
    if !x.is_finite() {
        return Err(format!("nonfinite value {v}"));
    }
    Ok(x)
}
/// uncertainty: finite and >= 0
fn unc(v: &Value) -> Result<f64, String> {
    let x = num(v)?;
    if x < 0.0 {
        return Err(format!("negative uncertainty {v}"));
    }
    Ok(x)
}
fn cplx(v: &Value) -> Result<(f64, f64), String> {
    let a = v.as_array().ok_or_else(|| format!("not a complex pair: {v}"))?;
    if a.len() != 2 {
        return Err(format!("not a complex pair: {v}"));
    }
    Ok((num(&a[0])?, num(&a[1])?))
}
/// finite derived arithmetic or an error
fn fin(x: f64, what: &str) -> Result<f64, String> {
    if x.is_finite() { Ok(x) } else { Err(format!("nonfinite derived value ({what})")) }
}
/// finite sum
fn add(a: f64, b: f64, what: &str) -> Result<f64, String> {
    fin(a + b, what)
}
/// d / u as a coverage ratio: both operands must be finite first; None only if u == 0 and d != 0 (uncovered)
fn ratio(d: f64, u: f64) -> Result<Option<f64>, String> {
    let d = fin(d, "ratio numerator")?;
    let u = fin(u, "ratio denominator")?;
    if u == 0.0 {
        return Ok(if d == 0.0 { Some(0.0) } else { None });
    }
    fin(d / u, "ratio").map(Some)
}
fn covered(r: Option<f64>) -> bool {
    r.is_some_and(|x| x <= 1.0)
}
/// orders array: consecutive strictly increasing integers lo..=hi, nothing else
fn orders(d: &Value, key: &str, lo: i64, hi: i64) -> Result<Vec<i64>, String> {
    let a = d[key].as_array().ok_or_else(|| format!("missing {key}"))?;
    let v: Vec<i64> = a.iter().map(|x| x.as_i64().ok_or_else(|| format!("{key}: non-integer order"))).collect::<Result<_, _>>()?;
    if v != (lo..=hi).collect::<Vec<_>>() {
        return Err(format!("{key}: malformed orders {v:?}, expected {lo}..={hi}"));
    }
    Ok(v)
}
fn cseries(d: &Value, key: &str, n: usize) -> Result<Vec<(f64, f64)>, String> {
    let a = d[key].as_array().ok_or_else(|| format!("missing {key}"))?;
    if a.len() != n {
        return Err(format!("{key}: length {} != {n}", a.len()));
    }
    a.iter().map(cplx).collect()
}
fn useries(d: &Value, key: &str, n: usize) -> Result<Vec<f64>, String> {
    let a = d.get(key).and_then(|x| x.as_array()).ok_or_else(|| format!("missing {key}"))?;
    if a.len() != n {
        return Err(format!("{key}: length {} != {n}", a.len()));
    }
    a.iter().map(unc).collect()
}
const S_LO: i64 = -3;
const S_HI: i64 = 3;
const V_LO: i64 = -4;
const V_HI: i64 = 1;
/// row-level usability (reasons here reject the row): ok, strict gate verdict, canonical digest, a present input is a
/// string that is admissible and hashes to the digest, well-formed order arrays
fn usable_row(e: &Value) -> Result<(&Value, String), String> {
    if e["ok"].as_bool() != Some(true) {
        return Err("record not ok".into());
    }
    let d = &e["diag"];
    hepkit_q11::gate_verdict(d)?;
    let sha = d["event_sha256"].as_str().ok_or("record without event_sha256")?.to_string();
    if !is_sha(&sha) {
        return Err("event_sha256 is not a canonical lowercase 64-hex SHA256".into());
    }
    match e.get("input") {
        None => {}
        Some(Value::String(inp)) => {
            hepkit_q11::check_input(inp).map_err(|w| format!("recorded input not admissible: {w}"))?;
            if sha_hex(inp) != sha {
                return Err("recorded input does not hash to event_sha256".into());
            }
        }
        Some(_) => return Err("recorded input present but not a string".into()),
    }
    orders(d, "S_orders", S_LO, S_HI)?;
    orders(d, "V_orders", V_LO, V_HI)?;
    Ok((d, sha))
}
/// consumed series (errors here are input errors): roster-keyed per-word S and u, group V and u, all finite, u >= 0
fn check_series(d: &Value) -> Result<(), String> {
    let mut ra: Vec<&str> = hepkit_q11::ROSTER.iter().map(|x| x.0).collect();
    ra.sort();
    let ns = (S_HI - S_LO + 1) as usize;
    for key in ["per_word_S4_hi", "per_word_u"] {
        let k: Vec<&str> = d[key].as_object().ok_or_else(|| format!("missing {key}"))?.keys().map(|k| k.as_str()).collect();
        if k != ra {
            return Err(format!("{key}: per-word ids differ from the roster"));
        }
    }
    for id in &ra {
        cseries(&d["per_word_S4_hi"], id, ns)?;
        useries(&d["per_word_u"], id, ns)?;
    }
    let nv = (V_HI - V_LO + 1) as usize;
    cseries(d, "V_S4_exp_mt", nv)?;
    useries(d, "u_V_S4", nv)?;
    Ok(())
}
/// the recorded contract line parses strictly and agrees with the digest and the group coefficients and
/// uncertainties of the diagnostics at orders -4..0 (reasons here reject the row)
fn line_consistent(e: &Value, d: &Value, sha: &str) -> Result<(), String> {
    let l = e["line"].as_str().ok_or("ok record without a string line")?;
    let lv = strict(l).map_err(|x| format!("line: {x}"))?;
    if lv["event_sha256"].as_str() != Some(sha) {
        return Err("line event_sha256 differs from the diagnostics".into());
    }
    let c = lv["coeffs"].as_array().ok_or("line without coeffs")?;
    let nv = (V_HI - V_LO + 1) as usize;
    let (v, u) = (cseries(d, "V_S4_exp_mt", nv)?, useries(d, "u_V_S4", nv)?);
    if c.len() != 5 {
        return Err("line coeffs: expected orders -4..0".into());
    }
    for k in 0..5 {
        let want = [dec(v[k].0), dec(v[k].1), dec(u[k]), dec(u[k])];
        let got: Vec<Option<&str>> = c[k].as_array().map(|a| a.iter().map(|x| x.as_str()).collect()).unwrap_or_default();
        if got.len() != 4 || got.iter().zip(&want).any(|(g, w)| *g != Some(w.as_str())) {
            return Err(format!("line coefficients differ from the diagnostics at order {}", k as i64 - 4));
        }
    }
    Ok(())
}
/// full usability for single-record consumers (every failure is an error)
fn usable(e: &Value) -> Result<(&Value, String), String> {
    let (d, sha) = usable_row(e)?;
    check_series(d)?;
    line_consistent(e, d, &sha)?;
    Ok((d, sha))
}
/// usable records by event sha: first occurrence, repeats (index, bitwise-equal line to first) and rejected rows
struct Index<'a> {
    first: std::collections::BTreeMap<String, (usize, &'a Value)>,
    repeats: Vec<Value>,
    rejected: Vec<Value>,
}
fn index(run: &Value) -> Result<Index<'_>, String> {
    let evs = run["events"].as_array().ok_or("run file without events")?;
    let mut ix = Index { first: Default::default(), repeats: vec![], rejected: vec![] };
    for (i, e) in evs.iter().enumerate() {
        let u = match usable_row(e) {
            Err(why) => Err(why),
            Ok((d, sha)) => {
                // series of every usable row are validated before any repeat suppression (input error otherwise)
                check_series(d).map_err(|w| format!("event {i}: {w}"))?;
                line_consistent(e, d, &sha).map(|_| sha)
            }
        };
        match u {
            Err(why) => ix.rejected.push(json!({"index": i, "file": e["file"], "event_sha256": e["diag"]["event_sha256"], "reason": why})),
            Ok(sha) => match ix.first.get(&sha) {
                Some((j, f)) => ix.repeats.push(json!({"index": i, "first_index": j, "event_sha256": sha,
                    "line_bitwise_equal_to_first": f["line"].is_string() && f["line"] == e["line"]})),
                None => {
                    ix.first.insert(sha, (i, e));
                }
            },
        }
    }
    Ok(ix)
}

/// per word (S orders -1..+1, complex modulus) and per role (V orders -2..0, Re and Im) differences in units of u(a)
fn compare(a: &Value, b: &Value, allow_repeats: bool) -> Result<(Value, bool), String> {
    let (ia, ib) = (index(a)?, index(b)?);
    if !allow_repeats && (!ia.repeats.is_empty() || !ib.repeats.is_empty()) {
        return Err(format!("repeated events (run1 {}, run2 {}); use --allow-repeats to compare first occurrences", ia.repeats.len(), ib.repeats.len()));
    }
    let roster: Vec<&str> = hepkit_q11::ROSTER.iter().map(|x| x.0).collect();
    let mut out = vec![];
    let mut missing_in_b = vec![];
    for (sha, (_, ea)) in &ia.first {
        let Some((_, eb)) = ib.first.get(sha) else {
            missing_in_b.push(json!(sha));
            continue;
        };
        let (da, db) = (&ea["diag"], &eb["diag"]);
        let ns = (S_HI - S_LO + 1) as usize;
        let mut words = vec![];
        let mut worst_word = 0.0f64;
        let mut words_covered = true;
        let ka: Vec<&str> = da["per_word_S4_hi"].as_object().ok_or("per_word_S4_hi")?.keys().map(|k| k.as_str()).collect();
        let kb: Vec<&str> = db["per_word_S4_hi"].as_object().ok_or("per_word_S4_hi")?.keys().map(|k| k.as_str()).collect();
        let mut ra = roster.clone();
        ra.sort();
        if ka != ra || kb != ra {
            return Err(format!("{sha}: per-word ids differ from the roster"));
        }
        for id in &ra {
            let (sa, sb) = (cseries(&da["per_word_S4_hi"], id, ns)?, cseries(&db["per_word_S4_hi"], id, ns)?);
            let (ua, ub) = (useries(&da["per_word_u"], id, ns)?, useries(&db["per_word_u"], id, ns)?);
            let mut rows = vec![];
            for i in 0..ns {
                let o = S_LO + i as i64;
                if !(-1..=1).contains(&o) {
                    continue;
                }
                let d = fin(fin(sa[i].0 - sb[i].0, "word diff re")?.hypot(fin(sa[i].1 - sb[i].1, "word diff im")?), "word diff")?;
                let r = ratio(d, ua[i])?;
                words_covered &= covered(r);
                worst_word = worst_word.max(r.unwrap_or(f64::MAX));
                rows.push(json!({"order": o, "abs_diff": d, "u_a": ua[i], "u_b": ub[i], "ratio_to_u_a": r, "ratio_to_u_a_plus_u_b": ratio(d, add(ua[i], ub[i], "u sum")?)?,
                    "rel_diff": ratio(d, fin(sa[i].0.hypot(sa[i].1), "word modulus")?)?}));
            }
            words.push(json!({"id": id, "orders": rows}));
        }
        let nv = (V_HI - V_LO + 1) as usize;
        let (va, vb) = (cseries(da, "V_S4_exp_mt", nv)?, cseries(db, "V_S4_exp_mt", nv)?);
        let (uva, uvb) = (useries(da, "u_V_S4", nv)?, useries(db, "u_V_S4", nv)?);
        let mut role = vec![];
        let mut worst_role = 0.0f64;
        let mut role_covered = true;
        for i in 0..nv {
            let o = V_LO + i as i64;
            if !(-2..=0).contains(&o) {
                continue;
            }
            let (x, y, u1, u2) = (va[i], vb[i], uva[i], uvb[i]);
            let (dr, di) = (fin((x.0 - y.0).abs(), "role diff re")?, fin((x.1 - y.1).abs(), "role diff im")?);
            let us = add(u1, u2, "u sum")?;
            let r = [ratio(dr, u1)?, ratio(di, u1)?];
            role_covered &= covered(r[0]) && covered(r[1]);
            worst_role = worst_role.max(r[0].unwrap_or(f64::MAX)).max(r[1].unwrap_or(f64::MAX));
            role.push(json!({"order": o, "abs_diff_re_im": [dr, di], "u_a": u1, "u_b": u2, "ratio_to_u_a_re_im": r,
                "ratio_to_u_a_plus_u_b_re_im": [ratio(dr, us)?, ratio(di, us)?], "rel_diff": ratio(fin(dr.hypot(di), "role diff")?, fin(x.0.hypot(x.1), "role modulus")?)?,
                "bitwise_equal": x.0.to_bits() == y.0.to_bits() && x.1.to_bits() == y.1.to_bits()}));
        }
        out.push(json!({"event_sha256": sha, "schedule_a": da["schedule"], "schedule_b": db["schedule"], "words": words, "role": role,
            "worst_word_ratio_to_u_a": worst_word, "worst_role_ratio_to_u_a": worst_role, "u_a_covers_difference": words_covered && role_covered,
            "line_bitwise_equal": ea["line"].is_string() && ea["line"] == eb["line"]}));
    }
    let missing_in_a: Vec<&String> = ib.first.keys().filter(|k| !ia.first.contains_key(*k)).collect();
    let complete = !out.is_empty() && missing_in_b.is_empty() && missing_in_a.is_empty() && ia.rejected.is_empty() && ib.rejected.is_empty();
    Ok((json!({"comparisons": out, "complete": complete, "missing_in_run2": missing_in_b, "missing_in_run1": missing_in_a,
        "rejected_run1": ia.rejected, "rejected_run2": ib.rejected, "repeats_run1": ia.repeats, "repeats_run2": ib.repeats}), complete))
}

/// group V (orders -2..0), u and the recorded input line of event index i of a run file
fn gv(run: &Value, i: usize) -> Result<(String, Option<String>, Vec<(f64, f64)>, Vec<f64>), String> {
    let e = run["events"].as_array().ok_or("run file without events")?.get(i).ok_or_else(|| format!("no event index {i}"))?;
    let (d, _) = usable(e).map_err(|w| format!("event {i}: {w}"))?;
    let nv = (V_HI - V_LO + 1) as usize;
    let (v, u) = (cseries(d, "V_S4_exp_mt", nv)?, useries(d, "u_V_S4", nv)?);
    let k0 = (-2 - V_LO) as usize;
    Ok((e["file"].as_str().unwrap_or("").to_string(), e["input"].as_str().map(|s| s.to_string()), v[k0..k0 + 3].to_vec(), u[k0..k0 + 3].to_vec()))
}
fn distinct(ix: &[usize]) -> bool {
    let mut v = ix.to_vec();
    v.sort();
    v.dedup();
    v.len() == ix.len()
}
/// C3: orientation pair; cross-event difference (orders -2..0, Re and Im) against 3 (u_i + u_j)
fn xcmp(run: &Value, i: usize, j: usize, conditional: bool) -> Result<(Value, bool), String> {
    if i == j {
        return Err("xcmp needs two distinct events".into());
    }
    let (fa, ia, va, ua) = gv(run, i)?;
    let (fb, ib, vb, ub) = gv(run, j)?;
    let relation = match (&ia, &ib) {
        (Some(a), Some(b)) => {
            let (d, oa, ob) = hepkit_q11::event_difference(a, b)?;
            if d.iter().all(|x| x == "0/1") && oa == -ob { Some("orientation_pair_verified") } else { return Err(format!("events {i}, {j} are not an orientation pair (differences {d:?}, orientations {oa} {ob})")); }
        }
        _ => None,
    };
    if relation.is_none() && !conditional {
        return Err("relation not verifiable (records without input lines); rerun or pass --conditional".into());
    }
    let mut rows = vec![];
    let mut pass = true;
    let mut bitwise = true;
    let mut numeric = true;
    for k in 0..3 {
        let (dr, di) = (fin((va[k].0 - vb[k].0).abs(), "xcmp diff re")?, fin((va[k].1 - vb[k].1).abs(), "xcmp diff im")?);
        bitwise &= va[k].0.to_bits() == vb[k].0.to_bits() && va[k].1.to_bits() == vb[k].1.to_bits();
        numeric &= dr == 0.0 && di == 0.0;
        let us = add(ua[k], ub[k], "u sum")?;
        let b = fin(3.0 * us, "3u")?;
        let ok = dr <= b && di <= b;
        pass &= ok;
        rows.push(json!({"order": k as i64 - 2, "abs_diff_re_im": [dr, di], "u_a": ua[k], "u_b": ub[k], "ratio_to_u_sum_re_im": [ratio(dr, us)?, ratio(di, us)?],
            "rel_diff": ratio(fin(dr.hypot(di), "xcmp diff")?, fin(va[k].0.hypot(va[k].1), "xcmp modulus")?)?, "within_3u": ok}));
    }
    let verified = relation.is_some();
    Ok((json!({"a": fa, "b": fb, "relation": relation.unwrap_or("conditional_arithmetic_only"), "rows": rows,
        "pass_3u": if verified { json!(pass) } else { Value::Null }, "arithmetic_within_3u": pass, "bitwise_equal": bitwise, "numeric_equal": numeric}), verified))
}
/// C2: continuity at the centre c from symmetric single-invariant shifts p3/m3 (step d3) and p4/m4 (step d4 = d3/10)
fn cont(run: &Value, ix: [usize; 5], conditional: bool) -> Result<(Value, bool), String> {
    if !distinct(&ix) {
        return Err("cont needs five distinct events".into());
    }
    let [c, p3, m3, p4, m4] = ix;
    let (fc, ic, vc, uc) = gv(run, c)?;
    let (_, ip3, vp3, up3) = gv(run, p3)?;
    let (_, im3, vm3, um3) = gv(run, m3)?;
    let (_, ip4, vp4, up4) = gv(run, p4)?;
    let (_, im4, vm4, um4) = gv(run, m4)?;
    let relation = match (&ic, &ip3, &im3, &ip4, &im4) {
        (Some(c0), Some(a), Some(b), Some(x), Some(y)) => {
            let dd = |o: &str| hepkit_q11::event_difference(c0, o);
            let (d3p, d3m, d4p, d4m) = (dd(a)?, dd(b)?, dd(x)?, dd(y)?);
            let or_ok = [&d3p, &d3m, &d4p, &d4m].iter().all(|d| d.1 == d.2);
            let nz: Vec<usize> = (0..5).filter(|k| d3p.0[*k] != "0/1").collect();
            let single = nz.len() == 1 && [&d3m, &d4p, &d4m].iter().all(|d| (0..5).all(|k| (d.0[k] == "0/1") == (k != nz[0])));
            let rel = single
                && hepkit_q11::rational_ratio(&d3m.0[nz[0]], &d3p.0[nz[0]])? == "-1/1"
                && hepkit_q11::rational_ratio(&d4m.0[nz[0]], &d4p.0[nz[0]])? == "-1/1"
                && hepkit_q11::rational_ratio(&d3p.0[nz[0]], &d4p.0[nz[0]])? == "10/1";
            if !(or_ok && rel) {
                return Err("events are not symmetric single-invariant shifts with d3 = 10 d4 and equal orientation".into());
            }
            let comp = ["s", "t13", "t14", "t23", "t24"][nz[0]];
            Some(json!({"verified": true, "component": comp, "d3": d3p.0[nz[0]], "d4": d4p.0[nz[0]]}))
        }
        _ => None,
    };
    if relation.is_none() && !conditional {
        return Err("relation not verifiable (records without input lines); rerun or pass --conditional".into());
    }
    let mut rows = vec![];
    let mut pass = true;
    let mut resolved_rows = 0;
    for k in 0..3 {
        for comp in 0..2 {
            let g = |z: (f64, f64)| if comp == 0 { z.0 } else { z.1 };
            let d3 = fin((g(vp3[k]) - g(vm3[k])) / 2.0, "d3")?;
            let d4 = fin((g(vp4[k]) - g(vm4[k])) / 2.0, "d4")?;
            let sd3 = fin(g(vp3[k]) + g(vm3[k]) - 2.0 * g(vc[k]), "sd3")?;
            let sd4 = fin(g(vp4[k]) + g(vm4[k]) - 2.0 * g(vc[k]), "sd4")?;
            let us3 = fin(up3[k] + um3[k] + 2.0 * uc[k], "us3")?;
            let us4 = fin(up4[k] + um4[k] + 2.0 * uc[k], "us4")?;
            let t_res = fin(100.0 * uc[k], "100 u_centre")?;
            let (t3, t4) = (fin(10.0 * us3, "10 u_sum_1e3")?, fin(10.0 * us4, "10 u_sum_1e4")?);
            let resolved = d4.abs() > t_res;
            let r = if resolved { Some(fin(d3 / d4, "ratio")?) } else { None };
            resolved_rows += resolved as usize;
            let ratio_ok = r.map_or(true, |x| (5.0..=20.0).contains(&x));
            let sd3_ok = sd3.abs() <= t3.max(fin(1e-2 * d3.abs(), "1e-2 d3")?);
            let sd4_ok = sd4.abs() <= t4.max(fin(1e-2 * d4.abs(), "1e-2 d4")?);
            let ok = ratio_ok && sd3_ok && sd4_ok;
            pass &= ok;
            rows.push(json!({"order": k as i64 - 2, "comp": if comp == 0 { "re" } else { "im" }, "d1e3": d3, "d1e4": d4, "ratio": r, "resolved": resolved,
                "second_diff_1e3": sd3, "u_sum_1e3": us3, "second_diff_1e4": sd4, "u_sum_1e4": us4, "pass": ok}));
        }
    }
    // a control with no resolved row cannot discriminate and is not reported as a pass
    let arith = pass && resolved_rows > 0;
    let verified = relation.is_some();
    Ok((json!({"centre": fc, "relation": relation.unwrap_or(json!("conditional_arithmetic_only")), "rows": rows, "resolved_rows": resolved_rows,
        "pass": if verified { json!(arith) } else { Value::Null }, "arithmetic_pass": arith}), verified))
}

fn five(v: &Value, k: &str, nonneg: bool) -> Result<Vec<f64>, String> {
    let a = v[k].as_array().ok_or_else(|| format!("missing {k}"))?;
    if a.len() != 5 {
        return Err(format!("{k}: expected 5 orders"));
    }
    a.iter().map(|x| if nonneg { unc(x) } else { num(x) }).collect()
}
/// Per member and group comparison with a reference fixture (graphs[stable id].charts["exp|mu=mt"], orders -4..0).
/// With a trusted event line (`--event`), the comparison is bound to it: the event must be admissible, a fixture
/// `event_sha256` (if present, a string) must equal its digest, the run must contain exactly that one usable event and
/// an alternate run may contain only that event. Without it the arithmetic is printed labelled
/// `conditional_arithmetic_only` with `complete` null (exit 3). Fixture identity is never inferred from stable graph
/// ids alone: each graph entry must also carry the roster name. Returns (json, complete) with complete None if unbound.
fn reference(fx: &Value, run: &Value, alt: Option<&Value>, event: Option<&str>) -> Result<(Value, Option<bool>), String> {
    let chart = "exp|mu=mt";
    let graphs = fx["graphs"].as_object().ok_or("fixture without graphs")?;
    let fx_sha = match fx.get("event_sha256") {
        None => None,
        Some(Value::String(x)) if is_sha(x) => Some(x.clone()),
        Some(_) => return Err("fixture event_sha256 present but not a canonical SHA256 string".into()),
    };
    let bound = match event {
        Some(ev) => {
            hepkit_q11::check_input(ev).map_err(|w| format!("trusted event not admissible: {w}"))?;
            let h = sha_hex(ev);
            if fx_sha.as_ref().is_some_and(|x| *x != h) {
                return Err("fixture event_sha256 differs from the trusted event".into());
            }
            Some(h)
        }
        None => None,
    };
    let ir = index(run)?;
    if !ir.repeats.is_empty() {
        return Err("run has repeated events".into());
    }
    if let Some(h) = &bound {
        if ir.first.len() != 1 || !ir.first.contains_key(h) {
            return Err(format!("run must contain exactly the trusted fixture event as its only usable record ({} usable; rejected rows {})",
                ir.first.len(), Value::from(ir.rejected.clone())));
        }
    }
    let ia = match alt {
        Some(a) => {
            let m = index(a)?;
            if !m.repeats.is_empty() {
                return Err(format!("alternate run has {} repeated events", m.repeats.len()));
            }
            Some(m)
        }
        None => None,
    };
    let nv = (V_HI - V_LO + 1) as usize;
    let k0 = (-4 - V_LO) as usize;
    let mut out = vec![];
    let mut alt_missing = vec![];
    // per-word series of every usable run and alternate row are validated before use
    let pw = |d: &Value| -> Result<(), String> {
        for (name, _) in hepkit_q11::ROSTER {
            cseries(&d["per_word_V_exp_mt"], name, nv)?;
            useries(&d["per_word_u_V"], name, nv)?;
        }
        Ok(())
    };
    for (_, (_, e)) in &ir.first {
        pw(&e["diag"])?;
    }
    if let Some(m) = &ia {
        for (_, (_, e)) in &m.first {
            pw(&e["diag"])?;
        }
    }
    let alt_unmatched: Vec<&String> = ia.as_ref().map(|m| m.first.keys().filter(|k| !ir.first.contains_key(*k)).collect()).unwrap_or_default();
    for (sha, (_, e)) in &ir.first {
        let d = &e["diag"];
        let ad = match &ia {
            Some(m) => match m.first.get(sha) { Some((_, x)) => Some(&x["diag"]), None => { alt_missing.push(json!(sha)); None } },
            None => None,
        };
        let mut members = vec![];
        let (mut gre, mut gim, mut gur, mut gui) = ([0.0f64; 5], [0.0f64; 5], [0.0f64; 5], [0.0f64; 5]);
        for (name, sid) in hepkit_q11::ROSTER {
            let g = graphs.get(sid).ok_or_else(|| format!("fixture lacks {name}"))?;
            if g["name"].as_str() != Some(name) {
                return Err(format!("name/stable id mismatch for {name}"));
            }
            let c = &g["charts"][chart];
            let (r, i) = (five(c, "re", false)?, five(c, "im", false)?);
            let (a1, a2, b1, b2) = (five(c, "unc_re", true)?, five(c, "unc_im", true)?, five(c, "round_re", true)?, five(c, "round_im", true)?);
            let ov = cseries(&d["per_word_V_exp_mt"], name, nv)?;
            let ou = useries(&d["per_word_u_V"], name, nv)?;
            let av = match ad { Some(x) => Some(cseries(&x["per_word_V_exp_mt"], name, nv)?), None => None };
            let mut rows = vec![];
            for k in 0..5 {
                let (ure, uim) = (add(a1[k], b1[k], "fixture u re")?, add(a2[k], b2[k], "fixture u im")?);
                gre[k] = add(gre[k], r[k], "fixture group re")?;
                gim[k] = add(gim[k], i[k], "fixture group im")?;
                gur[k] = add(gur[k], ure, "fixture group u re")?;
                gui[k] = add(gui[k], uim, "fixture group u im")?;
                let (o, u) = (ov[k0 + k], ou[k0 + k]);
                let ind = match &av {
                    Some(y) => Some([fin((o.0 - y[k0 + k].0).abs(), "alternate delta re")?, fin((o.1 - y[k0 + k].1).abs(), "alternate delta im")?]),
                    None => None,
                };
                let (dr, di) = (fin(o.0 - r[k], "member diff re")?, fin(o.1 - i[k], "member diff im")?);
                rows.push(json!({"order": k as i32 - 4, "ours": [o.0, o.1], "u": u, "ref": [r[k], i[k]], "u_ref": [ure, uim],
                    "diff": [dr, di], "diff_over_u": [ratio(dr.abs(), u)?, ratio(di.abs(), u)?],
                    "norm_dev": [ratio(dr.abs(), add(u, ure, "member u sum re")?)?, ratio(di.abs(), add(u, uim, "member u sum im")?)?],
                    "abs_prod_minus_alt_re_im": ind}));
            }
            members.push(json!({"name": name, "orders": rows}));
        }
        let plu = &fx["package_level_uncertainty"]["benchmarks/qqbar-bridge-top-current"][chart];
        let pkg = if plu.is_null() { None } else { Some((five(plu, "unc_re", true)?, five(plu, "unc_im", true)?)) };
        let (gv_, gu_) = (cseries(d, "V_S4_exp_mt", nv)?, useries(d, "u_V_S4", nv)?);
        let agv = match ad { Some(x) => Some(cseries(x, "V_S4_exp_mt", nv)?), None => None };
        if let Some(x) = ad {
            useries(x, "u_V_S4", nv)?;
        }
        let mut group = vec![];
        for k in 0..5 {
            let (o, u) = (gv_[k0 + k], gu_[k0 + k]);
            let (ur, ui) = match &pkg {
                Some((p1, p2)) => (add(gur[k], p1[k], "group u re incl package")?, add(gui[k], p2[k], "group u im incl package")?),
                None => (gur[k], gui[k]),
            };
            let ind = match &agv {
                Some(y) => Some([fin((o.0 - y[k0 + k].0).abs(), "alternate delta re")?, fin((o.1 - y[k0 + k].1).abs(), "alternate delta im")?]),
                None => None,
            };
            let (dr, di) = (fin(o.0 - gre[k], "group diff re")?, fin(o.1 - gim[k], "group diff im")?);
            group.push(json!({"order": k as i32 - 4, "ours": [o.0, o.1], "u": u, "ref": [gre[k], gim[k]], "u_ref_incl_package": [ur, ui],
                "diff": [dr, di], "diff_over_u": [ratio(dr.abs(), u)?, ratio(di.abs(), u)?],
                "norm_dev": [ratio(dr.abs(), add(u, ur, "group u sum re")?)?, ratio(di.abs(), add(u, ui, "group u sum im")?)?],
                "abs_prod_minus_alt_re_im": ind, "rel_diff_abs": ratio(fin(dr.hypot(di), "group diff")?, fin(gre[k].hypot(gim[k]), "group modulus")?)?}));
        }
        out.push(json!({"event_sha256": sha, "chart": chart, "members": members, "group": group}));
    }
    let complete_arith = !out.is_empty() && ir.rejected.is_empty() && alt_missing.is_empty() && alt_unmatched.is_empty()
        && ia.as_ref().map_or(true, |m| m.rejected.is_empty());
    let complete = bound.as_ref().map(|_| complete_arith);
    Ok((json!({"reference": out, "event_binding": if bound.is_some() { "trusted_event_file" } else { "conditional_arithmetic_only" },
        "trusted_event_sha256": bound, "fixture_event_sha256": fx_sha, "complete": complete, "arithmetic_complete": complete_arith,
        "rejected_run": ir.rejected, "alt_missing": alt_missing, "alt_unmatched": alt_unmatched,
        "rejected_alt": ia.as_ref().map(|m| json!(m.rejected))}), complete))
}

fn schedule_of(name: &str) -> Result<hepkit_q11::Schedule, String> {
    match name {
        "prod" => Ok(hepkit_q11::Schedule::default()),
        "ind" => Ok(hepkit_q11::Schedule::independent()),
        "hr" => Ok(hepkit_q11::Schedule::higher_resolution()),
        _ => Err(format!("unknown schedule {name}")),
    }
}

/// one evaluation record: ok only if every gate passes; failed records carry no line
fn record(file: &str, ev: &str, r: Result<hepkit_q11::RawEvaluation, String>, wall: f64, cpu_s: f64) -> (Value, bool) {
    match r {
        Ok(x) if x.line.is_some() => (json!({"file": file, "input": ev, "ok": true, "wall_s": wall, "cpu_s": cpu_s, "line": x.line, "diag": x.diagnostics, "after": snap()}), true),
        Ok(x) => (json!({"file": file, "input": ev, "ok": false, "wall_s": wall, "cpu_s": cpu_s, "failed_gates": x.failed_gates, "verdict_error": x.verdict_error,
            "failed_raw_diagnostics": x.diagnostics, "after": snap()}), false),
        Err(e) => (json!({"file": file, "input": ev, "ok": false, "wall_s": wall, "cpu_s": cpu_s, "error": e}), false),
    }
}

/// Ok((json, all_ok)); all_ok false -> exit 3 with the JSON on stdout
fn real_main(a: Vec<String>) -> Result<(Value, bool), (i32, String)> {
    let usage = |m: &str| (2, m.to_string());
    let rt = |m: String| (1, m);
    let inval = |m: String| (2, m);
    let mode = a.get(1).cloned().unwrap_or_default();
    let t_proc = Instant::now();
    let mut out = serde_json::Map::new();
    let mut all_ok = true;
    out.insert("start".into(), snap());
    // remaining arguments after the mode, with leading flags split off
    let rest: Vec<String> = a.iter().skip(2).cloned().collect();
    // fail-direction test hook, same contract as the hepkit-q11 CLI
    if let Some(g) = std::env::var_os("HEPKIT_Q11_TEST_FORCE_GATE_FAIL") {
        let g = g.to_string_lossy().to_string();
        hepkit_q11::test_force_gate_failure(Some(&g)).map_err(|e| usage(&format!("HEPKIT_Q11_TEST_FORCE_GATE_FAIL: {e}")))?;
        out.insert("test_forced_gate_failure".into(), g.into());
    }
    let flag = |f: &str| rest.first().map(|x| x == f).unwrap_or(false);
    match mode.as_str() {
        "run" => {
            let (sname, files) = if rest.first().map(|s| s.as_str()) == Some("--schedule") {
                (rest.get(1).cloned().ok_or_else(|| usage("missing schedule"))?, rest[2..].to_vec())
            } else {
                ("prod".to_string(), rest.clone())
            };
            if files.is_empty() {
                return Err(usage("run: no events"));
            }
            let sch = schedule_of(&sname).map_err(|e| usage(&e))?;
            out.insert("schedule_name".into(), sname.clone().into());
            out.insert("schedule".into(), format!("{:?}", sch).into());
            let evs_in: Vec<String> = files.iter().map(|f| rd(f)).collect::<Result<_, _>>().map_err(|e| usage(&e))?;
            let t = Instant::now();
            let q = hepkit_q11::Q11::with_schedule(sch).map_err(|e| usage(&e))?;
            out.insert("setup_seconds".into(), q.setup_seconds.into());
            out.insert("setup_wall_s".into(), t.elapsed().as_secs_f64().into());
            out.insert("after_setup".into(), snap());
            let mut evs = vec![];
            for (f, ev) in files.iter().zip(&evs_in) {
                let c0 = cpu();
                let t = Instant::now();
                let r = q.evaluate_raw(ev);
                let wall = t.elapsed().as_secs_f64();
                let c1 = cpu();
                let (rec, ok) = record(f, ev, r, wall, (c1.0 - c0.0) + (c1.1 - c0.1));
                all_ok &= ok;
                evs.push(rec);
            }
            out.insert("events".into(), evs.into());
        }
        "controls" => {
            if rest.len() != 3 {
                return Err(usage("controls <A> <X> <O>"));
            }
            let q = hepkit_q11::Q11::setup();
            let mut lines: Vec<Option<String>> = vec![];
            for (tag, f) in [("A", &rest[0]), ("A_repeat", &rest[0]), ("X_exchange_p1p2", &rest[1]), ("O_orientation_flip", &rest[2])] {
                let ev = rd(f).map_err(|e| usage(&e))?;
                let t = Instant::now();
                let r = q.evaluate_raw(&ev);
                let wall = t.elapsed().as_secs_f64();
                let v = match r {
                    Ok(x) if x.line.is_some() => {
                        let d = &x.diagnostics;
                        lines.push(x.line.clone());
                        json!({"file": f, "input": ev, "ok": true, "wall_s": wall, "line": x.line, "V_S4_exp_mt": d["V_S4_exp_mt"], "u_V_S4": d["u_V_S4"],
                            "per_word_S4_hi": d["per_word_S4_hi"], "all_internal_gates_pass": true})
                    }
                    Ok(x) => {
                        all_ok = false;
                        lines.push(None);
                        let d = &x.diagnostics;
                        json!({"file": f, "input": ev, "ok": false, "wall_s": wall, "failed_gates": x.failed_gates, "verdict_error": x.verdict_error,
                            "failed_raw_diagnostics": {"V_S4_exp_mt": d["V_S4_exp_mt"], "u_V_S4": d["u_V_S4"], "per_word_S4_hi": d["per_word_S4_hi"], "gates": d["gates"]}})
                    }
                    Err(e) => {
                        all_ok = false;
                        lines.push(None);
                        json!({"file": f, "input": ev, "ok": false, "wall_s": wall, "error": e})
                    }
                };
                out.insert(tag.into(), v);
            }
            let rep = match (&lines[0], &lines[1]) { (Some(x), Some(y)) => json!(x == y), _ => Value::Null };
            out.insert("A_repeat_line_bitwise_equal".into(), rep);
        }
        "validate" | "truth" => {
            if !(1..=2).contains(&rest.len()) {
                return Err(usage("validate|truth <event> [nq]"));
            }
            let ev = rd(rest.first().ok_or_else(|| usage("missing event"))?).map_err(|e| usage(&e))?;
            let nq: usize = match rest.get(1) { Some(x) => x.parse().map_err(|_| usage("nq"))?, None => if mode == "validate" { 54 } else { 40 } };
            hepkit_q11::check_input(&ev).map_err(inval)?;
            let _ = hepkit_q11::setup();
            let t = Instant::now();
            let v = if mode == "validate" { hepkit_q11::validate(&ev, nq) } else { hepkit_q11::truth_bubble(&ev, nq) }.map_err(rt)?;
            out.insert(mode.clone(), v);
            out.insert("wall_s".into(), t.elapsed().as_secs_f64().into());
        }
        "witness" => {
            if rest.is_empty() {
                return Err(usage("witness <event>..."));
            }
            let mut v = vec![];
            for f in &rest {
                let ev = rd(f).map_err(|e| usage(&e))?;
                hepkit_q11::check_input(&ev).map_err(inval)?;
                v.push(hepkit_q11::pole_witness(&ev).map_err(rt)?);
            }
            out.insert("witness".into(), v.into());
        }
        "pick" => {
            if rest.len() != 1 {
                return Err(usage("pick <candidates-file>"));
            }
            let txt = rd_cap(rest.first().ok_or_else(|| usage("missing file"))?, 1 << 20).map_err(|e| usage(&e))?;
            let mut tried = vec![];
            let mut chosen = Value::Null;
            for l in txt.lines() {
                let line = format!("{l}\n");
                let r = hepkit_q11::check_input(&line);
                let acc = r.is_ok();
                tried.push(json!({"line": l, "accepted": acc, "error": r.err()}));
                if acc {
                    chosen = l.into();
                    break;
                }
            }
            all_ok = !chosen.is_null();
            out.insert("tried".into(), tried.into());
            out.insert("chosen".into(), chosen);
        }
        "compare" => {
            let allow = flag("--allow-repeats");
            let r: Vec<&String> = rest.iter().skip(allow as usize).collect();
            if r.len() != 2 {
                return Err(usage("compare [--allow-repeats] <a> <b>"));
            }
            let (v, ok) = compare(&rj(r[0]).map_err(|e| usage(&e))?, &rj(r[1]).map_err(|e| usage(&e))?, allow).map_err(inval)?;
            all_ok = ok;
            out.insert("compare".into(), v);
        }
        "reference" => {
            let (event, r) = if flag("--event") {
                let p = rest.get(1).ok_or_else(|| usage("reference --event <event> <fixture> <run> [alt]"))?;
                (Some(rd(p).map_err(|e| usage(&e))?), rest[2..].to_vec())
            } else {
                (None, rest.clone())
            };
            if !(2..=3).contains(&r.len()) {
                return Err(usage("reference [--event <event>] <fixture> <run> [alt]"));
            }
            let fx = rj(&r[0]).map_err(|e| usage(&e))?;
            let run = rj(&r[1]).map_err(|e| usage(&e))?;
            let alt = match r.get(2) { Some(p) => Some(rj(p).map_err(|e| usage(&e))?), None => None };
            let (v, ok) = reference(&fx, &run, alt.as_ref(), event.as_deref()).map_err(inval)?;
            // unbound (conditional) comparisons and incomplete joins exit 3
            all_ok = ok == Some(true);
            out.insert("reference".into(), v);
        }
        "identity" | "mutants" => {
            if rest.is_empty() {
                return Err(usage("identity|mutants <event>..."));
            }
            let mut v = vec![];
            for f in &rest {
                let ev = rd(f).map_err(|e| usage(&e))?;
                hepkit_q11::check_input(&ev).map_err(inval)?;
                let r = if mode == "identity" { hepkit_q11::identity_check(&ev) } else { hepkit_q11::identity_mutants(&ev) }.map_err(rt)?;
                let ok = if mode == "identity" { r["pass"] == true } else { r.as_object().is_some_and(|m| m.iter().all(|(k, x)| (k == "unmodified") == (*x == true))) };
                all_ok &= ok;
                v.push(json!({"file": f, "result": r}));
            }
            out.insert(mode.clone(), v.into());
        }
        "xcmp" | "cont" => {
            let conditional = flag("--conditional");
            let r: Vec<&String> = rest.iter().skip(conditional as usize).collect();
            let run = rj(r.first().ok_or_else(|| usage("xcmp|cont [--conditional] <run> <idx>..."))?).map_err(|e| usage(&e))?;
            let ix: Vec<usize> = r[1..].iter().map(|x| x.parse::<usize>()).collect::<Result<_, _>>().map_err(|_| usage("index"))?;
            let (v, ok) = if mode == "xcmp" {
                if ix.len() != 2 { return Err(usage("xcmp [--conditional] <run> i j")); }
                xcmp(&run, ix[0], ix[1], conditional)
            } else {
                if ix.len() != 5 { return Err(usage("cont [--conditional] <run> c p3 m3 p4 m4")); }
                cont(&run, [ix[0], ix[1], ix[2], ix[3], ix[4]], conditional)
            }.map_err(inval)?;
            all_ok = ok;
            out.insert(mode.clone(), v);
        }
        _ => return Err(usage("usage: q11-timing run|controls|validate|witness|truth|pick|compare|reference|identity|mutants|xcmp|cont ...")),
    }
    out.insert("end".into(), snap());
    out.insert("process_wall_s".into(), t_proc.elapsed().as_secs_f64().into());
    out.insert("all_ok".into(), all_ok.into());
    Ok((Value::Object(out), all_ok))
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    match real_main(a) {
        Ok((v, ok)) => {
            match serde_json::to_string(&v) {
                Ok(s) => println!("{s}"),
                Err(e) => {
                    eprintln!("ERROR: cannot serialise output: {e}");
                    std::process::exit(1);
                }
            }
            if !ok {
                eprintln!("NOTE: completed with failed records, rejected inputs, missing matches or unverified relations (exit 3)");
                std::process::exit(3);
            }
        }
        Err((c, m)) => {
            eprintln!("ERROR: {m}");
            std::process::exit(c);
        }
    }
}
