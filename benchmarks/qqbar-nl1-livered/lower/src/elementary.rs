//! In-process, on-demand elementary supply of the epsilon-shear master demand.
//!
//! For one event the lower assembly reports the exact demand: master cells (column, order) required for A^+1
//! that the bank transport cannot reach (epsilon shear). This module generates exactly those cells for the
//! SAME exact event with the `qqbar_elementary` subcrate (tadpole and two-point columns 0..=10 only, raw
//! d^Dk/(i pi^(D/2)), mt = mu = 1, +i0 sheet, fixed mt = 1733/10, mH = 125), using one prepared
//! `qqbar_elementary::Context` shared by every event of the process (quadrature nodes and constants are
//! reused; no event value is cached). The cells are serialized into the `sr23-qq-lower/graft/1` object and
//! passed through the strict parser (`graft::parse_text`) and acceptance rules (`graft::apply`: event hash,
//! ordered-key hash, exact chart, finite values, errors > 0, no duplicates, new cells = exact demand, -1..+1
//! overlap with the transported values). Additional gates here: per-column key binding (bank column canonical
//! key == elementary key, string and SHA-256), orientation and chart identity of the two intakes, only columns
//! 0..=10 and orders <= +2, every supplied column 'validated' by the elementary crate's own independent checks
//! (quadrature vs exact Gamma / hypergeometric routes through +2, closed forms at -1/0), and the structural
//! eps^-2 zero against the transported eps^-2 values. Any failure refuses the evaluation; nothing is filled.
//! No object from outside the process is ever accepted; `verify_object` (controlled tests) shows that an object
//! is accepted only if it is byte-identical to the in-process generation for the same event.
use crate::{graft, masters::Boundary, support::cpu_seconds};
use qqbar_elementary as qe;
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use symbolica::prelude::RealLike;
use symbolica_amflow::LaurentExpansion;

pub const ROUTE: &str = "in-process on-demand qqbar_elementary subcrate -> sr23-qq-lower/graft/1 object -> graft::parse_text + graft::apply";

fn canon(v: &Value) -> String {
    match v {
        Value::Object(m) => {
            let mut keys: Vec<&String> = m.keys().collect();
            keys.sort();
            format!("{{{}}}", keys.iter().map(|k| format!("{}:{}", serde_json::to_string(k).unwrap(), canon(&m[*k]))).collect::<Vec<_>>().join(","))
        }
        Value::Array(a) => format!("[{}]", a.iter().map(canon).collect::<Vec<_>>().join(",")),
        _ => serde_json::to_string(v).unwrap(),
    }
}

fn sha(s: &str) -> String {
    Sha256::digest(s.as_bytes()).iter().map(|x| format!("{x:02x}")).collect()
}

/// The process-wide prepared elementary context (built on first use, then reused).
pub fn context() -> &'static qe::Context {
    qe::shared_context()
}

/// Binding of the bound bank basis to the elementary key list: ordered list hash and, for every elementary
/// column 0..=10, identical canonical key string and SHA-256.
pub fn check_binding(b: &Boundary) -> Result<Value, String> {
    let list = b.meta["ordered_keys_sha256"].as_str().ok_or("elementary: bank ordered_keys_sha256 absent")?;
    if list != qe::graft::BANK_ORDERED_KEYS_SHA256 {
        return Err(format!("elementary refused: bank ordered key list {list} differs from the elementary binding {}", qe::graft::BANK_ORDERED_KEYS_SHA256));
    }
    if b.columns.len() <= qe::keys::NKEYS {
        return Err("elementary refused: bank basis shorter than the elementary key list".into());
    }
    let mut per = BTreeMap::new();
    for k in 0..qe::keys::NKEYS {
        let key = serde_json::to_value(&b.columns[k]).map_err(|e| e.to_string())?;
        let c = canon(&key);
        let h = sha(&c);
        if c != qe::keys::KEYS[k].canonical || h != qe::keys::key_sha256(k) || qe::keys::KEYS[k].index != k {
            return Err(format!("elementary refused: bank column {k} key {c} ({h}) is not elementary key {} ({})", qe::keys::KEYS[k].canonical, qe::keys::key_sha256(k)));
        }
        per.insert(k.to_string(), h);
    }
    Ok(json!({"ordered_keys_sha256": list, "columns_0_10_key_sha256": per}))
}

/// Generate, serialize and parse the graft object for the exact demand of this event. Returns the parsed object,
/// deterministic provenance (goes into the output) and timing (stage list only, never into the output object).
/// `line` is the exact NL1v1 line (incl. LF) the lower evaluator parsed; `event_sha256`, `orientation` and
/// `chart` come from the lower intake; `transported` is the bank-transported series of this event.
pub fn supply(line: &str, event_sha256: &str, orientation: i32, chart: &[String], demand: &[(usize, i32)], b: &Boundary, transported: &[LaurentExpansion])
    -> Result<(graft::Graft, Value, Value), String> {
    let t0 = std::time::Instant::now();
    let c0 = cpu_seconds();
    let (text, mut meta, mut timing) = generate(line, event_sha256, orientation, chart, demand, b, transported)?;
    let mut map = graft::parse_text(&text)?;
    if map.len() != 1 {
        return Err("elementary: expected exactly one graft object".into());
    }
    let g = map.remove(event_sha256).ok_or("elementary: graft object keyed by another event")?;
    meta["graft_object_sha256"] = json!(g.object_sha256);
    timing["wall_s"] = json!(t0.elapsed().as_secs_f64());
    timing["cpu_s"] = json!(cpu_seconds() - c0);
    Ok((g, meta, timing))
}

/// Generation and pre-parse gates only: the single-line graft object text, provenance and timing.
pub fn generate(line: &str, event_sha256: &str, orientation: i32, chart: &[String], demand: &[(usize, i32)], b: &Boundary, transported: &[LaurentExpansion])
    -> Result<(String, Value, Value), String> {
    if demand.is_empty() {
        return Err("elementary: called without demand".into());
    }
    let binding = check_binding(b)?;
    // selection: exactly the demanded columns, elementary only, orders within the supply
    let mut cols = BTreeSet::new();
    let mut max_order = i32::MIN;
    for &(j, k) in demand {
        if j > qe::keys::NKEYS - 1 {
            return Err(format!("elementary refused: demanded column {j} is not an elementary tadpole/two-point column (0..=10); no fill"));
        }
        if k > qe::MAX_ORDER || k < 0 {
            return Err(format!("elementary refused: demanded order {k} of column {j} outside the supplied range 0..=+{}", qe::MAX_ORDER));
        }
        cols.insert(j);
        max_order = max_order.max(k);
    }
    let cols: Vec<usize> = cols.into_iter().collect();
    // event: independent strict intake of the same exact line; hash, orientation and exact chart must agree
    let ev = qe::event::parse_line(line).map_err(|e| format!("elementary intake refused: {e}"))?;
    if ev.sha256 != event_sha256 {
        return Err("elementary refused: line hash differs from the evaluated event".into());
    }
    if ev.orientation != orientation {
        return Err("elementary refused: orientation differs from the lower intake".into());
    }
    let ech: Vec<String> = std::iter::once(&ev.h).chain(ev.vars.iter()).map(qe::util::rstr).collect();
    if ech.as_slice() != chart {
        return Err(format!("elementary refused: chart {ech:?} differs from the lower exact chart {chart:?}"));
    }
    let ctx = context();
    let t1 = std::time::Instant::now();
    let e = ctx.evaluate_event(&ev, &cols, max_order)?;
    let gen_wall = t1.elapsed().as_secs_f64();
    if e.event_sha256 != event_sha256 || e.keys != cols {
        return Err("elementary refused: evaluation event/keys differ from the request (stale or reordered)".into());
    }
    let mut per_key = BTreeMap::new();
    for r in &e.reports {
        if r.status != "validated" {
            return Err(format!("elementary refused: column {} status {} ({})", r.key, r.status, r.issues.join("; ")));
        }
        per_key.insert(r.key.to_string(), json!({"status": r.status, "checks": r.info.get("checks").cloned().unwrap_or(Value::Null), "route": r.info.get("route").cloned().unwrap_or(Value::Null)}));
    }
    if e.status != "validated" {
        return Err(format!("elementary refused: evaluation status {}", e.status));
    }
    // structural zeros: elementary eps^-2 cells are exact zeros; the transported eps^-2 of each supplied column
    // must be zero within its transported error
    let mut zero_ratio = 0f64;
    for &j in &cols {
        let c = e.cell(j, -2).ok_or(format!("elementary: cell ({j},-2) missing"))?;
        if c.re != "0" || c.im != "0" || c.err_re != "0" || c.err_im != "0" {
            return Err(format!("elementary refused: eps^-2 of column {j} is not the structural zero"));
        }
        let t = transported[j].coefficients.get(&-2).ok_or(format!("elementary: transported ({j},-2) absent"))?;
        let te = transported[j].comparison_errors.get(&-2).ok_or(format!("elementary: transported error ({j},-2) absent"))?.to_f64();
        let m = t.re.to_f64().abs().max(t.im.to_f64().abs());
        let r = if m == 0. { 0. } else { m / te };
        if !(r <= 1.0) {
            return Err(format!("elementary refused: transported eps^-2 of column {j} is {m:e}, not zero within {te:e}"));
        }
        zero_ratio = zero_ratio.max(r);
    }
    // rows: every supplied column at -1 (overlap) .. max demanded order; errors positive (also re-checked by the parser)
    let mut rows = vec![];
    for &j in &cols {
        for o in -1..=max_order {
            let c = e.cell(j, o).ok_or(format!("elementary: cell ({j},{o}) missing"))?;
            rows.push(json!([j, o, c.re, c.im, c.err_re, c.err_im]));
        }
    }
    let obj = json!({
        "schema": graft::SCHEMA,
        "event_sha256": e.event_sha256,
        "ordered_keys_sha256": qe::graft::BANK_ORDERED_KEYS_SHA256,
        "chart_exact": ech,
        "source": qe::graft::source_string(ctx),
        "rows": rows,
    });
    let text = serde_json::to_string(&obj).map_err(|e| e.to_string())?;
    if !text.is_ascii() || text.contains('\n') {
        return Err("elementary: graft object not single-line ASCII".into());
    }
    let meta = json!({"route": ROUTE, "columns": cols, "orders": [-1, max_order], "demand": demand, "binding": binding,
        "elementary_status": e.status, "per_key": per_key, "working_bits": ctx.bits, "structural_zero_eps_m2_max_ratio": zero_ratio,
        "context": "process-wide prepared qqbar_elementary::Context (quadrature nodes/constants reused; no event values cached)"});
    let timing = json!({"stage": "of_which_elementary_supply (inside born_grouped_projection_and_heavy_projection)", "generation_wall_s": gen_wall});
    Ok((text, meta, timing))
}


/// Controlled-test acceptance of an object text from anywhere: regenerate in-process for the same exact event and
/// demand, require byte identity (so any sign, scale, shear, key, order, row or uncertainty change at ANY order,
/// including the +2 cells that have no transported overlap, is refused), then apply the parser and graft rules.
pub fn verify_object(text: &str, line: &str, event_sha256: &str, orientation: i32, chart: &[String], demand: &[(usize, i32)], b: &Boundary,
    transported: &[LaurentExpansion], need: &[Option<i32>]) -> Result<Value, String> {
    let (mine, _, _) = generate(line, event_sha256, orientation, chart, demand, b, transported)?;
    if text != mine {
        return Err("refused: object differs from the in-process generation for this event (external cells are never trusted)".into());
    }
    let map = graft::parse_text(text)?;
    if map.len() != 1 {
        return Err("refused: expected exactly one object".into());
    }
    let g = map.get(event_sha256).ok_or("refused: object keyed by another event")?;
    let keys = b.meta["ordered_keys_sha256"].as_str().ok_or("keys hash")?;
    graft::apply(g, event_sha256, keys, chart, need, transported).map(|(_, m)| m)
}
