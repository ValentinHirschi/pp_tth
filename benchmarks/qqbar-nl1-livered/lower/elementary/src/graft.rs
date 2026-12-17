//! JSON Lines graft formatter for a downstream lower-order evaluator that splices externally
//! computed elementary endpoint cells (schema "sr23-qq-lower/graft/1").
//!
//! One object per event with exactly the keys schema, event_sha256, ordered_keys_sha256,
//! chart_exact ([h, s, t13, t14, t23, t24] as reduced NUM/DEN), source and rows; rows are
//! [index, order, Re, Im, errRe, errIm] for the nine demanded columns and orders -1, 0, +1, +2 only
//! (the -1..+1 rows are the overlap the consumer checks against its transported values).
//! Formatting only: values are taken unchanged from [`crate::Context::evaluate_event`], and nothing
//! is emitted unless every requested column is validated.
use crate::{event, util, Context, Evaluation};
use serde_json::{json, Value};

pub const GRAFT_SCHEMA: &str = "sr23-qq-lower/graft/1";
/// SHA-256 of the full 33-column ordered q qbar bank key list (compact sorted JSON); columns 0..=10
/// of that list are the eleven elementary keys of this crate (checked hash by hash in the tests).
pub const BANK_ORDERED_KEYS_SHA256: &str = "6c84526f6cc3e1b57b57dcbab8ffde1de93f912fc3224ab97bceb0dbc0c6dc40";
/// Columns whose +2 cell is demanded by the lower-order assembly.
pub const GRAFT_KEYS: [usize; 9] = [0, 1, 2, 3, 4, 5, 6, 7, 10];
pub const GRAFT_ORDERS: [i32; 4] = [-1, 0, 1, 2];

pub fn source_string(ctx: &Context) -> String {
    format!(
        "{} {} (schema {}): tanh-sinh cubic log-moment quadrature with exact root splits, {}/{} bit precision ladder, \
         validated per column against the exact Gamma form or hypergeometric continuation through +2; raw mt=1, +i0",
        env!("CARGO_PKG_NAME"),
        env!("CARGO_PKG_VERSION"),
        crate::SCHEMA,
        ctx.bits[0],
        ctx.bits[1]
    )
}

/// The graft object for one evaluation (all-or-nothing).
pub fn graft_value(ctx: &Context, ev: &event::Event, e: &Evaluation) -> Result<Value, String> {
    if e.event_sha256 != ev.sha256 {
        return Err("graft: evaluation belongs to a different event".into());
    }
    for &k in &GRAFT_KEYS {
        let r = e.reports.iter().find(|r| r.key == k).ok_or(format!("graft: column {k} not evaluated"))?;
        if r.status != "validated" {
            return Err(format!("graft: column {k} status {} ({})", r.status, r.issues.join("; ")));
        }
    }
    let mut rows = vec![];
    for &k in &GRAFT_KEYS {
        for &o in &GRAFT_ORDERS {
            let c = e.cell(k, o).ok_or(format!("graft: cell ({k},{o}) missing"))?;
            for s in [&c.err_re, &c.err_im] {
                let v: f64 = s.parse().map_err(|_| "graft: bad error string".to_string())?;
                if !(v > 0.0 && v.is_finite()) {
                    return Err(format!("graft: non-positive error at ({k},{o})"));
                }
            }
            rows.push(json!([k, o, c.re, c.im, c.err_re, c.err_im]));
        }
    }
    let chart: Vec<String> = std::iter::once(&ev.h).chain(ev.vars.iter()).map(util::rstr).collect();
    Ok(json!({
        "schema": GRAFT_SCHEMA,
        "event_sha256": ev.sha256,
        "ordered_keys_sha256": BANK_ORDERED_KEYS_SHA256,
        "chart_exact": chart,
        "source": source_string(ctx),
        "rows": rows,
    }))
}

/// One JSONL line (without trailing LF) for one NL1v1 event line.
pub fn graft_line(ctx: &Context, line: &str) -> Result<String, String> {
    let ev = event::parse_line(line)?;
    let e = ctx.evaluate_event(&ev, &GRAFT_KEYS, 2)?;
    let s = serde_json::to_string(&graft_value(ctx, &ev, &e)?).map_err(|e| e.to_string())?;
    if !s.is_ascii() || s.contains('\n') {
        return Err("graft: serialisation not single-line ASCII".into());
    }
    Ok(s)
}
