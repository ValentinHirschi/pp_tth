//! Elementary one-loop scalar cells of the ordered q qbar -> t tbar H bank (columns 0..=10:
//! the mass-mt tadpole and the massless, mixed and equal-mass two-point functions) through
//! epsilon^+2 at exact NL1v1 events.
//!
//! Normalisation ("raw"): measure d^Dk/(i pi^(D/2)), D = 4 - 2 eps, propagators (k+r)^2 - m^2 + i0,
//! mt^2 = mu^2 = 1, no Gamma-function or exp(gamma_E eps) prefactor. Hence
//!   tadpole = Gamma(1+eps)/(eps(1-eps)),  bubble = Gamma(1+eps)/eps * int_0^1 (F - i0)^(-eps) dx.
//! Every cell is computed for the given event from its exact invariants: no lookup, no fitting,
//! no stored values. Orders -2..+2 are reported; order -2 is a structural zero (single-pole cells).
//!
//! Library entry points: [`evaluate`] (one event line in, canonical JSON out) and [`Context`]
//! (reusable prepared quadrature nodes and constants, typed results via [`Evaluation`]).
pub mod event;
pub mod graft;
pub mod hyper;
pub mod keys;
pub mod mp;
pub mod quad;
pub mod util;

use keys::{Kind, KEYS};
use mp::*;
use numerica::domains::float::{Float, FloatLike, Real};
use numerica::domains::rational::Rational;
use serde_json::{json, Map, Value};
use std::sync::OnceLock;

pub const SCHEMA: &str = "qqbar-elementary-cells/1";
pub const MEASURE: &str = "raw d^Dk/(i pi^(D/2)), D=4-2eps, propagators (k+r)^2-m^2+i0, mt^2=mu^2=1, no Gamma or exp(gamma_E eps) prefactor";
/// Lowest and highest Laurent order reported.
pub const MIN_ORDER: i32 = -2;
pub const MAX_ORDER: i32 = 2;
/// Significant digits printed for every value.
pub const DIGITS: usize = 60;
/// Significant digits of printed errors (rounded upward).
pub const ERR_DIGITS: usize = 3;

/// One reported cell: [index, order, Re, Im, errRe, errIm] with decimal strings.
#[derive(Clone, Debug, PartialEq)]
pub struct Cell {
    pub key: usize,
    pub order: i32,
    pub re: String,
    pub im: String,
    pub err_re: String,
    pub err_im: String,
}

#[derive(Clone, Debug)]
pub struct KeyReport {
    pub key: usize,
    pub status: String,
    pub issues: Vec<String>,
    pub info: Map<String, Value>,
}

#[derive(Clone, Debug)]
pub struct Evaluation {
    pub event_sha256: String,
    pub orientation: i32,
    pub h: String,
    pub vars: [String; 5],
    pub keys: Vec<usize>,
    pub max_order: i32,
    pub cells: Vec<Cell>,
    pub reports: Vec<KeyReport>,
    pub status: String,
    pub issues: Vec<String>,
    pub working_bits: [u32; 2],
}

impl Evaluation {
    pub fn cell(&self, key: usize, order: i32) -> Option<&Cell> {
        self.cells.iter().find(|c| c.key == key && c.order == order)
    }
    pub fn ordered_key_map_sha256(&self) -> String {
        keys::ordered_key_map_sha256(&self.keys)
    }
    /// Canonical serialisation: compact ASCII JSON with sorted object keys.
    pub fn to_value(&self) -> Value {
        let mut ks = Map::new();
        for &k in &self.keys {
            ks.insert(k.to_string(), Value::String(keys::key_sha256(k)));
        }
        let mut per = Map::new();
        for r in &self.reports {
            let mut m = r.info.clone();
            m.insert("status".into(), Value::String(r.status.clone()));
            m.insert("issues".into(), json!(r.issues));
            per.insert(r.key.to_string(), Value::Object(m));
        }
        let cells: Vec<Value> = self
            .cells
            .iter()
            .map(|c| json!([c.key, c.order, c.re, c.im, c.err_re, c.err_im]))
            .collect();
        json!({
            "schema": SCHEMA,
            "event_sha256": self.event_sha256,
            "orientation": self.orientation,
            "invariants": {"h": self.h, "s": self.vars[0], "t13": self.vars[1], "t14": self.vars[2], "t23": self.vars[3], "t24": self.vars[4]},
            "measure": MEASURE,
            "keys": self.keys,
            "key_sha256": Value::Object(ks),
            "ordered_key_map_sha256": self.ordered_key_map_sha256(),
            "orders": (MIN_ORDER..=self.max_order).collect::<Vec<i32>>(),
            "cell_layout": ["index", "order", "Re", "Im", "errRe", "errIm"],
            "cells": cells,
            "per_key": Value::Object(per),
            "precision": {"working_bits": self.working_bits, "printed_significant_digits": DIGITS,
                          "errors": "absolute; resolution ladder + precision ladder + rounding floor + printed rounding, rounded up"},
            "status": self.status,
            "issues": self.issues,
        })
    }
    pub fn to_json(&self) -> String {
        let s = serde_json::to_string(&self.to_value()).expect("serialisation");
        assert!(s.is_ascii());
        s
    }
}

/// Prepared, reusable evaluation context (quadrature nodes and constants at two precisions).
pub struct Context {
    pub bits: [u32; 2],
    pub tol_bits: u32,
    consts: [Consts; 2],
    nodes: [quad::NodeCache; 2],
}

impl Default for Context {
    fn default() -> Self {
        Context::new()
    }
}

impl Context {
    pub fn new() -> Context {
        Context::with_bits(256, 352)
    }
    pub fn with_bits(p1: u32, p2: u32) -> Context {
        assert!(p2 > p1 && p1 >= 128);
        Context {
            bits: [p1, p2],
            tol_bits: p1 - 48,
            consts: [Consts::new(p1), Consts::new(p2)],
            nodes: [quad::NodeCache::new(p1), quad::NodeCache::new(p2)],
        }
    }
    /// Build all quadrature node tables up to the given level index (optional warm-up).
    pub fn prepare(&self, levels: usize) {
        for c in &self.nodes {
            for li in 0..levels.min(quad::LEVELS.len()) {
                c.get(li);
            }
        }
    }
    pub fn evaluate_line(&self, line: &str, keys: &[usize], max_order: i32) -> Result<Evaluation, String> {
        let ev = event::parse_line(line)?;
        self.evaluate_event(&ev, keys, max_order)
    }
    pub fn evaluate_event(&self, ev: &event::Event, keys: &[usize], max_order: i32) -> Result<Evaluation, String> {
        if !(MIN_ORDER..=MAX_ORDER).contains(&max_order) {
            return Err(format!("depth: orders through {max_order:+} not supported (available {MIN_ORDER}..+{MAX_ORDER})"));
        }
        let keys = keys::check_keys(keys)?;
        let x = ev.coords();
        let mut cells = vec![];
        let mut reports = vec![];
        for &k in &keys {
            let (vals, errs, rep) = self.key(k, &x);
            for o in MIN_ORDER..=max_order {
                if o == -2 {
                    cells.push(Cell { key: k, order: o, re: "0".into(), im: "0".into(), err_re: "0".into(), err_im: "0".into() });
                    continue;
                }
                let i = (o + 1) as usize;
                let (re, ere) = fmt_pair(&vals[i].re, &errs[i].0);
                let (im, eim) = fmt_pair(&vals[i].im, &errs[i].1);
                cells.push(Cell { key: k, order: o, re, im, err_re: ere, err_im: eim });
            }
            reports.push(rep);
        }
        let mut issues = vec![];
        for r in &reports {
            for i in &r.issues {
                issues.push(format!("key {}: {}", r.key, i));
            }
        }
        let status = if reports.iter().any(|r| r.status == "failed") {
            "failed"
        } else if reports.iter().all(|r| r.status == "validated") {
            "validated"
        } else {
            "diagnostic"
        };
        let r = |q: &Rational| util::rstr(q);
        Ok(Evaluation {
            event_sha256: ev.sha256.clone(),
            orientation: ev.orientation,
            h: r(&ev.h),
            vars: [r(&ev.vars[0]), r(&ev.vars[1]), r(&ev.vars[2]), r(&ev.vars[3]), r(&ev.vars[4])],
            keys,
            max_order,
            cells,
            reports,
            status: status.into(),
            issues,
            working_bits: self.bits,
        })
    }

    /// One key: values for orders -1..+2 (at the higher precision), absolute (Re, Im) errors and report.
    fn key(&self, k: usize, x: &[Rational; 7]) -> (Vec<C>, Vec<(F, F)>, KeyReport) {
        let def = &KEYS[k];
        let [c1, c2] = &self.consts;
        let p1 = self.bits[0];
        let p2 = self.bits[1];
        let mut info = Map::new();
        let mut issues: Vec<String> = vec![];
        let mut failed = false;
        info.insert("kind".into(), Value::String(def.kind.name().into()));
        info.insert("key_sha256".into(), Value::String(keys::key_sha256(k)));
        let q = keys::interval_value(k, x);
        if let Some(q) = &q {
            info.insert("q".into(), Value::String(util::rstr(q)));
        }
        let floor_rel = pow2m(p1 - 32, p2);
        let tol_cmp = pow2m(p1 - 40, p2);
        let caches = [&self.nodes[0], &self.nodes[1]];
        let consts = [c1, c2];

        // primary value and its error budget
        let (primary, mut err, route): (Vec<C>, Vec<(F, F)>, String);
        let quad_res: Option<quad::QuadResult>;
        match def.kind {
            Kind::Tadpole => {
                let v1 = hyper::tadpole(c1);
                let v2 = hyper::tadpole(c2);
                err = v2.iter().zip(&v1).map(|(a, b)| diff_mag(a, b, p2)).collect();
                primary = v2;
                route = "exact Gamma(1+eps)/(eps(1-eps))".into();
                // independent check: tanh-sinh quadrature of int_0^1 (1-x)^(-eps) dx with an exact root at 1
                let qr = quad::ladder(&|p| quad::Integrand::tadpole_factor(p), caches, consts, self.tol_bits);
                quad_res = Some(qr);
            }
            _ => {
                let qv = q.clone().unwrap();
                let kind = def.kind;
                let qr = quad::ladder(&|p| quad::Integrand::new(kind, &qv, p), caches, consts, self.tol_bits);
                err = qr
                    .res_diff
                    .iter()
                    .zip(&qr.prec_diff)
                    .map(|(a, b)| (abs(&a.re).clone() + &abs(&b.re), abs(&a.im).clone() + &abs(&b.im)))
                    .map(|(a, b)| (up(a, p2), up(b, p2)))
                    .collect();
                primary = qr.cell.clone();
                route = format!("tanh-sinh log-moment quadrature through cubic moments, root splits {}", qr_splits(kind, &qv));
                if !qr.converged {
                    failed = true;
                    issues.push(format!("quadrature resolution ladder did not reach 2^-{} by level {}", self.tol_bits, qr.level));
                }
                info.insert("quadrature_level".into(), json!(qr.level));
                quad_res = Some(qr);
            }
        }
        // rounding floor
        for (i, e) in err.iter_mut().enumerate() {
            let m = maxf(fi(1, p2), primary[i].mag());
            e.0 = e.0.clone() + &(floor_rel.clone() * &m);
            e.1 = e.1.clone() + &(floor_rel.clone() * &m);
        }
        info.insert("route".into(), Value::String(route));

        // checks
        let mut checks = Map::new();
        // (a) independent analytic route through +2
        let analytic: Option<(Vec<C>, Vec<(F, F)>, String)> = match def.kind {
            Kind::Tadpole => {
                let qr = quad_res.as_ref().unwrap();
                let e: Vec<(F, F)> = qr
                    .res_diff
                    .iter()
                    .zip(&qr.prec_diff)
                    .map(|(a, b)| (abs(&a.re) + &abs(&b.re), abs(&a.im) + &abs(&b.im)))
                    .collect();
                Some((qr.cell.clone(), e, "tanh-sinh quadrature of int (1-x)^(-eps) times Gamma(1+eps)/eps".into()))
            }
            Kind::Massless => {
                let qv = q.as_ref().unwrap();
                let a1 = hyper::massless(qv, c1);
                let a2 = hyper::massless(qv, c2);
                let e = a2.iter().zip(&a1).map(|(a, b)| diff_mag(a, b, p2)).collect();
                Some((a2, e, "exact Gamma-function form".into()))
            }
            Kind::Mixed | Kind::Equal => {
                let qv = q.as_ref().unwrap();
                let f = if def.kind == Kind::Mixed { hyper::mixed } else { hyper::equal };
                match (f(qv, c1), f(qv, c2)) {
                    (Some(h1), Some(h2)) => {
                        let tail = h2.tail.clone() * &fi(2, p2);
                        let e = h2
                            .cell
                            .iter()
                            .zip(&h1.cell)
                            .map(|(a, b)| {
                                let (x, y) = diff_mag(a, b, p2);
                                (x + &tail, y + &tail)
                            })
                            .collect();
                        info.insert("analytic_terms".into(), json!(h2.terms));
                        info.insert("analytic_ratio".into(), json!(format!("{:.4}", h2.ratio)));
                        Some((h2.cell, e, h2.method.to_string()))
                    }
                    _ => None,
                }
            }
        };
        match &analytic {
            Some((av, ae, method)) => {
                let mut worst = fi(0, p2);
                let mut ok = true;
                for i in 0..NS {
                    let m = maxf(fi(1, p2), primary[i].mag());
                    let (dr, di) = diff_mag(&primary[i], &av[i], p2);
                    let br = err[i].0.clone() + &ae[i].0 + &(tol_cmp.clone() * &m);
                    let bi = err[i].1.clone() + &ae[i].1 + &(tol_cmp.clone() * &m);
                    if dr > br || di > bi {
                        ok = false;
                    }
                    worst = maxf(worst, maxf(dr, di));
                }
                checks.insert(
                    "independent_through_plus2".into(),
                    json!({"method": method, "orders": [-1, 0, 1, 2], "max_abs_difference": fmt_err(&worst), "pass": ok}),
                );
                if !ok {
                    failed = true;
                    issues.push("independent route disagrees beyond combined errors".into());
                }
            }
            None => {
                checks.insert("independent_through_plus2".into(), json!({"method": "hypergeometric series", "available": false, "pass": Value::Null}));
                issues.push("independent analytic route unavailable (series ratio above 0.9); quadrature ladders only".into());
            }
        }
        // (b) ordinary closed forms at orders -1, 0 and exact imaginary-part identity
        let zq = Rational::new(0, 1);
        let (ord, meas) = hyper::ordinary(def.kind, q.as_ref().unwrap_or(&zq), c2);
        let mut ok = true;
        let mut worst = fi(0, p2);
        for i in 0..2 {
            let m = maxf(fi(1, p2), primary[i].mag());
            let (dr, di) = diff_mag(&primary[i], &ord[i], p2);
            if dr > err[i].0.clone() + &(tol_cmp.clone() * &m) || di > err[i].1.clone() + &(tol_cmp.clone() * &m) {
                ok = false;
            }
            worst = maxf(worst, maxf(dr, di));
        }
        checks.insert("ordinary_closed_form".into(), json!({"orders": [-1, 0], "max_abs_difference": fmt_err(&worst), "pass": ok}));
        if !ok {
            failed = true;
            issues.push("ordinary closed form at orders -1/0 disagrees".into());
        }
        // exact identities: eps^-1 = 1 (bubbles and tadpole), Im eps^0 = pi |{F<0}|, Im eps^-1 = 0
        let pi = fi(1, p2).pi();
        let im_expect = pi * &meas;
        let mut id_ok = true;
        let one = if q.as_ref().map(|v| v.is_zero()).unwrap_or(false) && def.kind == Kind::Massless { fi(0, p2) } else { fi(1, p2) };
        let (d1, d2) = diff_mag(&primary[0], &C::real(one), p2);
        if d1 > err[0].0.clone() + &tol_cmp || d2 > err[0].1.clone() + &tol_cmp {
            id_ok = false;
        }
        let dim = abs(&(primary[1].im.clone() - &im_expect));
        if dim > err[1].1.clone() + &tol_cmp {
            id_ok = false;
        }
        if let Some(qr) = &quad_res {
            if def.kind != Kind::Tadpole {
                let dm = abs(&(qr.negative_measure.clone() - &meas));
                if dm > tol_cmp {
                    id_ok = false;
                }
            }
        }
        checks.insert(
            "exact_identities".into(),
            json!({"identities": ["Re eps^-1 = 1 (0 for scaleless)", "Im eps^-1 = 0", "Im eps^0 = pi * |{x in [0,1]: F(x) < 0}| (-i0 sheet)"],
                   "negative_measure": fmt_val(&meas).0, "pass": id_ok}),
        );
        if !id_ok {
            failed = true;
            issues.push("exact identity violated".into());
        }
        // printed rounding is added by fmt_pair; status
        let status = if failed {
            "failed"
        } else if analytic.is_none() {
            "quadrature-only"
        } else {
            "validated"
        };
        info.insert("checks".into(), Value::Object(checks));
        let _ = p1;
        (primary, err, KeyReport { key: k, status: status.into(), issues, info })
    }
}

fn qr_splits(kind: Kind, q: &Rational) -> String {
    let ig = quad::Integrand::new(kind, q, 64);
    format!("{} sub-interval(s)", ig.splits.len() - 1)
}

/// componentwise |a - b| at precision p
fn diff_mag(a: &C, b: &C, p: u32) -> (F, F) {
    let mut bb = b.clone();
    bb.set_prec(p);
    let mut aa = a.clone();
    aa.set_prec(p);
    (abs(&(aa.re - &bb.re)), abs(&(aa.im - &bb.im)))
}

fn up(x: F, _p: u32) -> F {
    x
}

/// Format a value with DIGITS significant digits (the backend's `{:.Ne}` prints N significant
/// digits). Returns the string and a bound on its rounding error: |parsed(string) - x| measured at
/// the working precision plus 2^-(p-2) |x| for the re-parse.
pub fn fmt_val(x: &F) -> (String, F) {
    let p = x.prec();
    if x.is_fully_zero() {
        return ("0".into(), fi(0, p));
    }
    let s = format!("{:.*e}", DIGITS, x);
    debug_assert_eq!(mantissa_digits(&s), DIGITS);
    let back = Float::parse(&s, Some(p)).expect("re-parse of printed value");
    let rounding = abs(&(back - x)) + &(pow2m(p - 2, p) * &abs(x));
    (s, rounding)
}

/// Number of significant digits in a printed mantissa "d.ddd...e<exp>".
pub fn mantissa_digits(s: &str) -> usize {
    let m = s.split(['e', 'E']).next().unwrap_or(s);
    m.bytes().filter(|c| c.is_ascii_digit()).count()
}

/// Error string with ERR_DIGITS significant digits, rounded strictly upward (the printed bound is
/// never smaller than the computed one; checked by re-parsing).
pub fn fmt_err(x: &F) -> String {
    if x.is_fully_zero() {
        return "0".into();
    }
    let p = x.prec();
    let s = format!("{:.*e}", ERR_DIGITS, x);
    if Float::parse(&s, Some(p)).expect("re-parse") >= *x {
        return s;
    }
    let (m, e) = s.split_once('e').expect("exponent");
    let mut e: i64 = e.parse().expect("exponent");
    let mut d: u64 = m.replace('.', "").parse().expect("mantissa");
    d += 1;
    if d == 10u64.pow(ERR_DIGITS as u32) {
        d /= 10;
        e += 1;
    }
    let ds = d.to_string();
    let out = format!("{}.{}e{}", &ds[..1], &ds[1..], e);
    assert!(Float::parse(&out, Some(p)).expect("re-parse") >= *x, "upward error rounding");
    out
}

/// Value string and total error string (error + printed rounding of the value).
fn fmt_pair(v: &F, e: &F) -> (String, String) {
    let (s, half) = fmt_val(v);
    if v.is_fully_zero() && e.is_fully_zero() {
        return (s, "0".into());
    }
    (s, fmt_err(&(e.clone() + &half)))
}

fn global() -> &'static Context {
    static CTX: OnceLock<Context> = OnceLock::new();
    CTX.get_or_init(Context::new)
}

/// Evaluate all eleven elementary columns, orders -2..+2, for one NL1v1 event line.
/// Returns canonical compact JSON; an error for invalid input or when any key fails its checks.
pub fn evaluate(input: &str) -> Result<String, String> {
    let ev = global().evaluate_line(input, &keys::ALL_KEYS, MAX_ORDER)?;
    if ev.status == "failed" {
        return Err(format!("evaluation failed checks: {}", ev.issues.join("; ")));
    }
    Ok(ev.to_json())
}

/// Shared prepared context used by [`evaluate`].
pub fn shared_context() -> &'static Context {
    global()
}
