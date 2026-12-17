//! Strict parser and acceptance rules for an endpoint master-cell object (schema "sr23-qq-lower/graft/1",
//! the interchange format the elementary subcrate writes). In this package the ONLY producer is the in-process
//! elementary supply (crate::elementary) for the exact evaluated line; there is no route that reads such
//! objects from a file or argument. The rules below are a second gate on that in-process object; on their own
//! they cannot authenticate cells above the transported depth (no overlap exists there), which is why an
//! object from elsewhere is never trusted (see `elementary::verify_object`, controlled tests only).
//!
//! Object: {"schema", "event_sha256" (sha256 of the exact NL1v1 line incl. LF), "ordered_keys_sha256" (bank
//! ordered key list hash), "chart_exact" ([h, s, t13, t14, t23, t24] reduced NUM/DEN), "source",
//! "rows": [[index, order, "Re", "Im", "errRe", "errIm"], ...]}; indices zero-based in the bound 33-key order,
//! raw d^Dk/(i pi^(D/2)), mt = 1, +i0 (same as the bank).
//! Acceptance (all-or-nothing): schema, event hash, key-list hash and exact chart must match; every row finite
//! with errors > 0; no duplicates; the set of NEW cells (orders above the transported depth of that column)
//! must equal exactly the demanded missing cells of this event (no extra, no missing); every supplied index must
//! also carry orders -1, 0, +1 that agree with the transported values within errRe + e_tr and errIm + e_tr.
//! No other rows are allowed. Nothing is filled or defaulted.
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use symbolica::domains::float::{Complex, Float};
use symbolica::prelude::RealLike;
use symbolica_amflow::LaurentExpansion;

pub const SCHEMA: &str = "sr23-qq-lower/graft/1";
const BITS: u32 = 320;

#[derive(Clone, Debug)]
pub struct Cell {
    pub re: String,
    pub im: String,
    pub err_re: f64,
    pub err_im: f64,
}

#[derive(Clone, Debug)]
pub struct Graft {
    pub event_sha256: String,
    pub keys_sha256: String,
    pub chart: Vec<String>,
    pub source: String,
    pub cells: BTreeMap<(usize, i32), Cell>,
    pub object_sha256: String,
}

fn hex(b: &[u8]) -> String {
    Sha256::digest(b).iter().map(|x| format!("{x:02x}")).collect()
}

fn fin(s: &str, what: &str) -> Result<f64, String> {
    let v: f64 = s.parse().map_err(|_| format!("graft: {what} {s:?} is not a decimal"))?;
    if !v.is_finite() {
        return Err(format!("graft: {what} not finite"));
    }
    Ok(v)
}

/// Parse JSON Lines object text (one object per line); duplicate event hashes are refused.
pub fn parse_text(text: &str) -> Result<BTreeMap<String, Graft>, String> {
    let mut out = BTreeMap::new();
    for (ln, line) in text.lines().enumerate() {
        if line.trim().is_empty() {
            return Err(format!("graft line {}: empty line", ln + 1));
        }
        let v: Value = serde_json::from_str(line).map_err(|e| format!("graft line {}: {e}", ln + 1))?;
        let o = v.as_object().ok_or("graft: object expected")?;
        let allowed: BTreeSet<&str> = ["schema", "event_sha256", "ordered_keys_sha256", "chart_exact", "source", "rows"].into();
        if o.keys().any(|k| !allowed.contains(k.as_str())) || o.len() != allowed.len() {
            return Err(format!("graft line {}: keys must be exactly {:?}", ln + 1, allowed));
        }
        if v["schema"] != json!(SCHEMA) {
            return Err("graft: schema mismatch".into());
        }
        let s = |k: &str| v[k].as_str().map(str::to_string).ok_or(format!("graft: {k} string"));
        let ev = s("event_sha256")?;
        if ev.len() != 64 || !ev.bytes().all(|c| c.is_ascii_hexdigit() && !c.is_ascii_uppercase()) {
            return Err("graft: event_sha256 must be 64 lowercase hex".into());
        }
        let source = s("source")?;
        if source.trim().is_empty() {
            return Err("graft: empty source".into());
        }
        let chart: Vec<String> = v["chart_exact"].as_array().ok_or("graft: chart_exact")?.iter().map(|x| x.as_str().map(str::to_string).ok_or("graft: chart entry")).collect::<Result<_, _>>()?;
        if chart.len() != 6 {
            return Err("graft: chart_exact needs 6 entries".into());
        }
        let mut cells = BTreeMap::new();
        for r in v["rows"].as_array().ok_or("graft: rows")? {
            let a = r.as_array().ok_or("graft: row array")?;
            if a.len() != 6 {
                return Err("graft: row needs [index, order, Re, Im, errRe, errIm]".into());
            }
            let j = a[0].as_u64().ok_or("graft: index must be a non-negative integer")? as usize;
            let k = a[1].as_i64().ok_or("graft: order must be an integer")? as i32;
            let st = |x: &Value| x.as_str().map(str::to_string).ok_or("graft: decimal strings required".to_string());
            let (re, im, er, ei) = (st(&a[2])?, st(&a[3])?, st(&a[4])?, st(&a[5])?);
            fin(&re, "Re")?;
            fin(&im, "Im")?;
            let (er, ei) = (fin(&er, "errRe")?, fin(&ei, "errIm")?);
            if !(er > 0. && ei > 0.) {
                return Err(format!("graft: errors must be > 0 at ({j},{k})"));
            }
            if cells.insert((j, k), Cell { re, im, err_re: er, err_im: ei }).is_some() {
                return Err(format!("graft: duplicate cell ({j},{k})"));
            }
        }
        let g = Graft { event_sha256: ev.clone(), keys_sha256: s("ordered_keys_sha256")?, chart, source, cells, object_sha256: hex(line.as_bytes()) };
        if out.insert(ev, g).is_some() {
            return Err("graft: duplicate event_sha256".into());
        }
    }
    Ok(out)
}

/// Validate against the event demand and the transported series; return the augmented series and provenance.
pub fn apply(g: &Graft, event_sha256: &str, keys_sha256: &str, chart: &[String], need: &[Option<i32>], transported: &[LaurentExpansion])
    -> Result<(Vec<LaurentExpansion>, Value), String> {
    if g.event_sha256 != event_sha256 {
        return Err("graft refused: event_sha256 differs from the evaluated line".into());
    }
    if g.keys_sha256 != keys_sha256 {
        return Err("graft refused: ordered_keys_sha256 differs from the bound basis".into());
    }
    if g.chart != chart {
        return Err("graft refused: chart_exact differs from the exact event chart".into());
    }
    let avail = crate::masters::avail_last(transported);
    let demand: BTreeSet<(usize, i32)> = crate::masters::missing_cells(need, transported).into_iter().collect();
    let mut new = BTreeSet::new();
    let mut idx = BTreeSet::new();
    for &(j, k) in g.cells.keys() {
        if j >= transported.len() {
            return Err(format!("graft refused: index {j} outside the {}-key basis", transported.len()));
        }
        if k > avail[j] {
            new.insert((j, k));
            idx.insert(j);
        }
    }
    if new != demand {
        let extra: Vec<_> = new.difference(&demand).collect();
        let miss: Vec<_> = demand.difference(&new).collect();
        return Err(format!("graft refused: new cells must equal the exact demand; extra {extra:?}, missing {miss:?}"));
    }
    for &(j, k) in g.cells.keys() {
        if k <= avail[j] && !(idx.contains(&j) && (-1..=1).contains(&k)) {
            return Err(format!("graft refused: cell ({j},{k}) is neither demanded nor a -1..+1 overlap of a grafted index"));
        }
    }
    let mut worst = 0f64;
    let mut out = transported.to_vec();
    for &j in &idx {
        for k in -1..=1 {
            let c = g.cells.get(&(j, k)).ok_or(format!("graft refused: index {j} lacks overlap order {k}"))?;
            let t = transported[j].coefficients.get(&k).ok_or(format!("graft refused: transported ({j},{k}) absent"))?;
            let te = transported[j].comparison_errors.get(&k).ok_or(format!("graft refused: transported error ({j},{k}) absent"))?.to_f64();
            let dre = (fin(&c.re, "Re")? - t.re.to_f64()).abs();
            let dim = (fin(&c.im, "Im")? - t.im.to_f64()).abs();
            let r = (dre / (c.err_re + te)).max(dim / (c.err_im + te));
            worst = worst.max(r);
            if !(r <= 1.0) {
                return Err(format!("graft refused: overlap ({j},{k}) disagrees: |dRe|={dre:e}, |dIm|={dim:e}, bounds {:e}/{:e}", c.err_re + te, c.err_im + te));
            }
        }
        for &(jj, k) in new.iter().filter(|(jj, _)| *jj == j) {
            let c = &g.cells[&(jj, k)];
            let re = Float::parse(&c.re, Some(BITS))?;
            let im = Float::parse(&c.im, Some(BITS))?;
            out[j].coefficients.insert(k, Complex::new(re, im));
            out[j].comparison_errors.insert(k, Float::with_val(BITS, c.err_re.hypot(c.err_im)));
        }
    }
    let meta = json!({"graft_object_sha256": g.object_sha256, "source": g.source, "grafted_cells": new.iter().map(|(j, k)| json!([j, k])).collect::<Vec<_>>(),
        "overlap_orders": [-1, 0, 1], "overlap_max_ratio": worst});
    Ok((out, meta))
}
