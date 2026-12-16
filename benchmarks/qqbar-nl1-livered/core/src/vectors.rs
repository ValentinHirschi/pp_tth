//! Five four-vector import: turns actual momenta (GeV) into an NL1v1 line, and back.
//!
//! Input format (strict, ASCII, exactly six LF-terminated lines, single spaces, no comments):
//!
//! ```text
//! NL1P5v1 <binary64|exact>
//! q    E px py pz
//! qbar E px py pz
//! t    E px py pz
//! tbar E px py pz
//! H    E px py pz
//! ```
//!
//! Conventions: metric (+,-,-,-); contravariant components (E, px, py, pz) in GeV; any frame; q, qbar incoming
//! and t, tbar, H outgoing, all five with positive energy; momentum conservation q + qbar = t + tbar + H.
//!
//! * `binary64`: each token is a decimal literal that is read as the nearest IEEE-754 binary64 value
//!   (round-to-nearest-even); the EXACT rational value of that binary64 number is used. Tokens that are not
//!   exactly representable are counted and their rationalization shift is reported.
//! * `exact`: each token is an exact decimal literal or a reduced rational `NUM/DEN`, used literally.
//!
//! Masses are fixed exactly (mt = 1733/10 GeV, mH = 125 GeV); input masses are never adopted. The NL1v1
//! invariants are built from the stable dot products with the fixed masses,
//! `s = 2 q.qbar / mt^2`, `t13 = 1 - 2 q.t / mt^2`, `t14 = 1 - 2 q.tbar / mt^2`, `t23 = 1 - 2 qbar.t / mt^2`,
//! `t24 = 1 - 2 qbar.tbar / mt^2` (exact rationals), optionally rounded to multiples of `1/denominator`.
//! All 15 dot products of the input (shells included) are then compared with those of the derived event;
//! these projection residuals, the conservation residual and the rounding shifts are reported, and the input is
//! rejected if any residual exceeds the tolerance (default 1e-10 relative to s, resp. to E_q + E_qbar for
//! conservation). The orientation is the sign of det[q; qbar; t; tbar] (rows of contravariant components) of
//! the input; it is rejected as ambiguous when |det| / s^2 <= 100 * tolerance. There is no matching against
//! known events: the line is whatever the input determines.
use crate::event::*;
use crate::round::q_of;
use crate::util::*;
use numerica::domains::integer::Integer;
use numerica::domains::rational::Rational;
use serde_json::{Value, json};
use std::str::FromStr;

pub const HEADER: &str = "NL1P5v1";
pub const SCHEMA: &str = "qqlive-core-vectors-v1";
pub const LEGS: [&str; 5] = ["q", "qbar", "t", "tbar", "H"];
pub const MAX_INPUT: usize = 4096;
pub const MAX_TOKEN: usize = 64;
/// maximum significant (mantissa) digits of a decimal component
pub const MAX_DIGITS: usize = 40;
/// maximum |decimal exponent| of a component
pub const MAX_ABS_EXP: i64 = 330;
/// orientation is ambiguous when |det| / s^2 <= AMBIGUITY_FACTOR * tolerance
pub const AMBIGUITY_FACTOR: i64 = 100;
/// NL1v1 token bound (digits per numerator / denominator) accepted by `event::parse_line`
pub const MAX_LINE_DIGITS: usize = 200;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Source {
    Binary64,
    Exact,
}

#[derive(Clone, Debug)]
pub struct VectorOptions {
    /// maximum accepted relative residual; default 1e-10, allowed range [1e-30, 1e-6]
    pub tol: Rational,
    /// optional rounding of the five invariants to multiples of 1/denominator (units mt^2), 1 <= N <= 10^30
    pub denominator: Option<Integer>,
}

impl Default for VectorOptions {
    fn default() -> Self {
        VectorOptions { tol: rq(1, 10_000_000_000), denominator: None }
    }
}

fn plain_int(x: &str) -> bool {
    !x.is_empty() && x.bytes().all(|c| c.is_ascii_digit()) && (x == "0" || !x.starts_with('0'))
}

impl VectorOptions {
    /// strict decimal tolerance in [1e-30, 1e-6]
    pub fn parse_tol(s: &str) -> Result<Rational, String> {
        let (v, _) = parse_decimal_strict(s).map_err(|e| format!("tol: {e}"))?;
        if v < pow10(-30) || v > pow10(-6) {
            return Err("tol: must lie in [1e-30, 1e-6]".into());
        }
        Ok(v)
    }
    /// plain positive integer (no sign, no leading zeros) in [1, 10^30]
    pub fn parse_denominator(s: &str) -> Result<Integer, String> {
        if !plain_int(s) || s.len() > 31 {
            return Err("denominator: plain integer without sign or leading zeros required".into());
        }
        let n = Integer::from_str(s).map_err(|e| format!("denominator: {e:?}"))?;
        let q = Rational::from(n.clone());
        if !(q >= ri(1)) || q > pow10(30) {
            return Err("denominator: must lie in [1, 10^30]".into());
        }
        Ok(n)
    }
    pub fn check(&self) -> Result<(), String> {
        if self.tol < pow10(-30) || self.tol > pow10(-6) {
            return Err("tol: must lie in [1e-30, 1e-6]".into());
        }
        if let Some(n) = &self.denominator {
            let q = Rational::from(n.clone());
            if !(q >= ri(1)) || q > pow10(30) {
                return Err("denominator: must lie in [1, 10^30]".into());
            }
        }
        Ok(())
    }
}

/// result of a successful import
#[derive(Debug)]
pub struct VectorEvent {
    pub source: Source,
    /// exact rational input momenta used (after binary64 rationalization), legs q, qbar, t, tbar, H
    pub momenta: [[Rational; 4]; 5],
    pub event: Nl1Event,
    /// the NL1v1 line (with LF)
    pub line: String,
    pub orientation: i32,
    /// largest relative residual (projection or conservation) after optional rounding
    pub max_residual: Rational,
    /// JSON import report (schema qqlive-core-vectors-v1)
    pub report: Value,
}

fn verr<T>(m: String) -> Result<T, String> {
    Err(format!("vectors: {m}"))
}

/// decimal shape bounds shared by both modes
fn check_decimal_bounds(tok: &str) -> Result<(), String> {
    let (mant, exp) = match tok.find(['e', 'E']) {
        Some(i) => (&tok[..i], Some(&tok[i + 1..])),
        None => (tok, None),
    };
    let nd = mant.bytes().filter(|c| c.is_ascii_digit()).count();
    if nd > MAX_DIGITS {
        return Err(format!("component {tok:?}: more than {MAX_DIGITS} digits"));
    }
    if let Some(e) = exp {
        let v: i64 = e.parse().map_err(|_| format!("component {tok:?}: bad exponent"))?;
        if v.abs() > MAX_ABS_EXP {
            return Err(format!("component {tok:?}: |exponent| > {MAX_ABS_EXP}"));
        }
    }
    Ok(())
}

/// one component: (exact value used, rationalization shift |decimal - used| if binary64 and inexact)
fn parse_component(tok: &str, src: Source) -> Result<(Rational, Option<Rational>), String> {
    if tok.is_empty() || tok.len() > MAX_TOKEN {
        return Err(format!("component token empty or longer than {MAX_TOKEN}"));
    }
    match src {
        Source::Exact if tok.contains('/') => {
            let q = parse_reduced_rat(tok).map_err(|e| format!("component: {e}"))?;
            Ok((q, None))
        }
        _ => {
            check_decimal_bounds(tok)?;
            let (dec, _) = parse_decimal_strict(tok).map_err(|e| format!("component: {e}"))?;
            if src == Source::Exact {
                return Ok((dec, None));
            }
            let f = f64::from_str(tok).map_err(|e| format!("component {tok:?}: {e}"))?;
            if !f.is_finite() {
                return Err(format!("component {tok:?}: not a finite binary64"));
            }
            if f != 0.0 && f.abs() < f64::MIN_POSITIVE {
                return Err(format!("component {tok:?}: subnormal binary64 refused"));
            }
            if f == 0.0 && !dec.is_zero() {
                return Err(format!("component {tok:?}: underflows to zero in binary64"));
            }
            let q = if f == 0.0 { rz() } else { q_of(f) };
            let shift = (&dec - &q).abs();
            Ok((q, if shift.is_zero() { None } else { Some(shift) }))
        }
    }
}

struct Parsed {
    source: Source,
    p: [[Rational; 4]; 5],
    inexact: usize,
    max_rel_rationalization: Rational,
}

fn parse_input(input: &str) -> Result<Parsed, String> {
    if input.len() > MAX_INPUT {
        return verr(format!("input longer than {MAX_INPUT} bytes"));
    }
    if !input.is_ascii() {
        return verr("non-ASCII input".into());
    }
    let body = input.strip_suffix('\n').ok_or("vectors: input must end with LF")?;
    if body.bytes().any(|c| c == b'\r' || c == b'\t' || (c != b'\n' && !(0x20..0x7f).contains(&c))) {
        return verr("only printable ASCII, single spaces and LF allowed (no CR/TAB)".into());
    }
    let lines: Vec<&str> = body.split('\n').collect();
    if lines.len() != 6 {
        return verr(format!("need exactly 6 lines (header + q, qbar, t, tbar, H), got {} (missing or trailing data)", lines.len()));
    }
    let head: Vec<&str> = lines[0].split(' ').collect();
    let source = match head.as_slice() {
        [h, "binary64"] if *h == HEADER => Source::Binary64,
        [h, "exact"] if *h == HEADER => Source::Exact,
        _ => return verr(format!("header must be '{HEADER} binary64' or '{HEADER} exact'")),
    };
    let mut p: [[Rational; 4]; 5] = Default::default();
    let mut inexact = 0usize;
    let mut max_rel = rz();
    for i in 0..5 {
        let toks: Vec<&str> = lines[i + 1].split(' ').collect();
        if toks.len() != 5 || toks.iter().any(|t| t.is_empty()) {
            return verr(format!("line {}: need '<leg> E px py pz' with single spaces", i + 2));
        }
        if toks[0] != LEGS[i] {
            return verr(format!("line {}: expected leg {:?}, got {:?} (fixed order q, qbar, t, tbar, H; no duplicates)", i + 2, LEGS[i], toks[0]));
        }
        for mu in 0..4 {
            let (q, shift) = parse_component(toks[mu + 1], source).map_err(|e| format!("vectors: line {}: {e}", i + 2))?;
            if let Some(sh) = shift {
                inexact += 1;
                let (dec, _) = parse_decimal_strict(toks[mu + 1]).map_err(|e| format!("vectors: {e}"))?;
                let r = &sh / &dec.abs();
                if r > max_rel {
                    max_rel = r;
                }
            }
            p[i][mu] = q;
        }
    }
    Ok(Parsed { source, p, inexact, max_rel_rationalization: max_rel })
}

fn mdot(a: &[Rational; 4], b: &[Rational; 4]) -> Rational {
    &(&(&(&a[0] * &b[0]) - &(&a[1] * &b[1])) - &(&a[2] * &b[2])) - &(&a[3] * &b[3])
}

fn det_n(m: &[[Rational; 5]; 5]) -> Rational {
    det4([
        &[m[0][0].clone(), m[0][1].clone(), m[0][2].clone(), m[0][3].clone()],
        &[m[1][0].clone(), m[1][1].clone(), m[1][2].clone(), m[1][3].clone()],
        &[m[2][0].clone(), m[2][1].clone(), m[2][2].clone(), m[2][3].clone()],
        &[m[3][0].clone(), m[3][1].clone(), m[3][2].clone(), m[3][3].clone()],
    ])
}

/// signed decimal, 6 significant digits, nearest
fn dec(q: &Rational) -> String {
    render_decimal(q, 6, 0).0
}
/// upward-rounded bound of |q|, 4 significant digits
fn upb(q: &Rational) -> String {
    render_decimal(&q.abs(), 4, 1).0
}

fn digits_ok(q: &Rational) -> bool {
    let n = q.numerator().to_string();
    let d = q.denominator().to_string();
    n.trim_start_matches('-').len() <= MAX_LINE_DIGITS && d.len() <= MAX_LINE_DIGITS
}

const PAIRS: [(usize, usize); 4] = [(0, 2), (0, 3), (1, 2), (1, 3)];

/// exact floor (largest integer <= y), independent of the rounding convention of `Rational::floor`
/// (which truncates toward zero for negative values)
pub fn floor_exact(y: &Rational) -> Integer {
    let one = Integer::new(1);
    let mut f = y.floor();
    while Rational::from(f.clone()) > *y {
        f = &f - &one;
    }
    while Rational::from(&f + &one) <= *y {
        f = &f + &one;
    }
    f
}

/// Import five four-vectors. See the module documentation for format, conventions and checks.
pub fn from_vectors(input: &str, opts: &VectorOptions) -> Result<VectorEvent, String> {
    opts.check()?;
    let pr = parse_input(input)?;
    let p = &pr.p;
    for i in 0..5 {
        if !(p[i][0] > rz()) {
            return verr(format!("leg {} has non-positive energy (all five energies must be > 0)", LEGS[i]));
        }
    }
    let mt2 = mt2();
    let m2 = [rz(), rz(), mt2.clone(), mt2.clone(), ri(MH * MH)];
    let mut dots: [[Rational; 5]; 5] = Default::default();
    for i in 0..5 {
        for j in 0..5 {
            dots[i][j] = mdot(&p[i], &p[j]);
        }
    }
    let s_gev2 = &ri(2) * &dots[0][1];
    if !(s_gev2 > rz()) {
        return verr("2 q.qbar <= 0".into());
    }
    let s_mt = &s_gev2 / &mt2;
    // input-only residuals first: momentum conservation and mass shells against the fixed masses
    let too_large = |w: &(Rational, String)| -> String {
        format!(
            "vectors: residual too large: {} relative residual {} > tolerance {} (off-shell, non-conserving, wrong masses or excessive rounding)",
            w.1,
            upb(&w.0),
            upb(&opts.tol)
        )
    };
    let mut worst = (rz(), String::new());
    let esum = &p[0][0] + &p[1][0];
    let mut cons = Vec::new();
    for mu in 0..4 {
        let c = &(&(&(&p[0][mu] + &p[1][mu]) - &p[2][mu]) - &p[3][mu]) - &p[4][mu];
        let r = &c / &esum;
        if r.abs() > worst.0 {
            worst = (r.abs(), format!("conservation component {mu}"));
        }
        cons.push(Value::String(dec(&r)));
    }
    for i in 0..5 {
        let r = &(&dots[i][i] - &m2[i]) / &s_gev2;
        if r.abs() > worst.0 {
            worst = (r.abs(), format!("mass shell of {}", LEGS[i]));
        }
    }
    if worst.0 > opts.tol {
        return Err(too_large(&worst));
    }
    // stable invariants from dot products with the fixed masses
    let mut vars: [Rational; 5] = Default::default();
    vars[0] = s_mt.clone();
    for (k, &(a, b)) in PAIRS.iter().enumerate() {
        vars[k + 1] = &ri(1) - &(&(&ri(2) * &dots[a][b]) / &mt2);
    }
    let unrounded = vars.clone();
    let mut rounding = Value::Null;
    if let Some(n) = &opts.denominator {
        let nq = Rational::from(n.clone());
        let mut per = serde_json::Map::new();
        let mut maxr = rz();
        for k in 0..5 {
            let x = &vars[k] * &nq;
            let r = Rational::from(floor_exact(&(&x + &rq(1, 2))));
            let new = &r / &nq;
            let shift = &new - &vars[k];
            let rel = &shift / &s_mt;
            if rel.abs() > maxr {
                maxr = rel.abs();
            }
            per.insert(var_names()[k].into(), json!({"shift_mt2": dec(&shift), "shift_rel_s": dec(&rel)}));
            vars[k] = new;
        }
        rounding = json!({"denominator": n.to_string(), "rule": "nearest multiple of 1/denominator, ties toward +infinity",
            "shifts": per, "max_abs_shift_rel_s_upper": upb(&maxr)});
    }
    if let Some(k) = (0..5).find(|&k| !digits_ok(&vars[k])) {
        return verr(format!("exact invariant {} exceeds the NL1v1 token bound of {MAX_LINE_DIGITS} digits; use a denominator", var_names()[k]));
    }
    // orientation of the input momenta
    let det_in = det4([&p[0], &p[1], &p[2], &p[3]]);
    let s2 = &s_gev2 * &s_gev2;
    let det_norm = &det_in / &s2;
    let thr = &opts.tol * &ri(AMBIGUITY_FACTOR);
    if !(det_norm.abs() > thr) {
        return verr(format!(
            "orientation ambiguous: |det[q;qbar;t;tbar]|/s^2 = {} <= {} (planar or nearly planar configuration)",
            upb(&det_norm),
            upb(&thr)
        ));
    }
    let orientation = sign(&det_in);
    let line = Nl1Event::line_of(&vars, orientation);
    let event = parse_line(&line).map_err(|e| format!("vectors: derived event rejected: {e}"))?;
    // all 15 dot products of the derived event (GeV^2)
    let g = gram_from_native(&event.native());
    let mut ed: [[Rational; 5]; 5] = Default::default();
    for i in 0..4 {
        for j in 0..4 {
            ed[i][j] = &g[i][j] * &mt2;
        }
    }
    let c5 = [1i64, 1, -1, -1];
    for i in 0..4 {
        let mut a = rz();
        for j in 0..4 {
            a = &a + &(&ri(c5[j]) * &ed[i][j]);
        }
        ed[i][4] = a.clone();
        ed[4][i] = a;
    }
    let mut a = rz();
    for j in 0..4 {
        a = &a + &(&ri(c5[j]) * &ed[j][4]);
    }
    ed[4][4] = a;
    if ed[4][4] != m2[4] || (0..4).any(|i| ed[i][i] != m2[i]) {
        return verr("internal: derived event shells not exact".into());
    }
    let mut proj = serde_json::Map::new();
    for i in 0..5 {
        for j in i..5 {
            let r = &(&dots[i][j] - &ed[i][j]) / &s_gev2;
            let name = format!("{}.{}", LEGS[i], LEGS[j]);
            if r.abs() > worst.0 {
                worst = (r.abs(), format!("dot product {name}"));
            }
            proj.insert(name, Value::String(dec(&r)));
        }
    }
    if worst.0 > opts.tol {
        return Err(too_large(&worst));
    }
    let mut mass_shift = serde_json::Map::new();
    for i in 0..5 {
        let d = &dots[i][i] - &m2[i];
        mass_shift.insert(LEGS[i].into(), json!({"p2_minus_m2_GeV2": dec(&d), "rel_s": dec(&(&d / &s_gev2))}));
    }
    // exact identity det^2 = -Gram for the input; Gram shift input vs derived event
    let gram_in = det_n(&dots);
    if &det_in * &det_in != -gram_in.clone() {
        return verr("internal: det^2 != -Gram".into());
    }
    let gram_ev = det_n(&ed);
    let s4 = &s2 * &s2;
    let gram_shift = &(&gram_in - &gram_ev) / &s4;
    let real = crate::realize::realize(&event)?;
    let report = json!({
        "schema": SCHEMA,
        "input_sha256": sha_hex(input.as_bytes()),
        "source": if pr.source == Source::Binary64 { "binary64" } else { "exact" },
        "event_line": line.trim_end_matches('\n'),
        "event_sha256": event.sha256,
        "orientation": orientation,
        "conventions": "metric (+,-,-,-); components (E,px,py,pz) GeV; q,qbar incoming, t,tbar,H outgoing, all energies > 0; q+qbar = t+tbar+H; orientation = sign det[q;qbar;t;tbar]",
        "masses_exact": {"mt_GeV": rstr(&mt()), "mH_GeV": rstr(&ri(MH)), "h": rstr(&h()), "note": "fixed; input p^2 never adopted, its shifts are reported in mass_shifts"},
        "invariants": "s = 2 q.qbar/mt^2, t13 = 1-2 q.t/mt^2, t14 = 1-2 q.tbar/mt^2, t23 = 1-2 qbar.t/mt^2, t24 = 1-2 qbar.tbar/mt^2",
        "invariants_unrounded_exact": var_names().iter().zip(unrounded.iter()).map(|(n, q)| (n.to_string(), Value::String(rstr(q)))).collect::<serde_json::Map<_, _>>(),
        "binary64_rationalization": {
            "applied": pr.source == Source::Binary64,
            "tokens_not_exactly_representable": pr.inexact,
            "max_rel_shift_upper": upb(&pr.max_rel_rationalization),
        },
        "denominator_rounding": rounding,
        "tolerance": upb(&opts.tol),
        "residuals": {
            "max_rel_upper": upb(&worst.0),
            "worst": if worst.1.is_empty() { Value::Null } else { Value::String(worst.1.clone()) },
            "dot_products_input_minus_event_rel_s": proj,
            "conservation_rel_Eq_plus_Eqbar": cons,
            "gram_shift_rel_s4": dec(&gram_shift),
        },
        "mass_shifts": mass_shift,
        "orientation_check": {"det_over_s2": dec(&det_norm), "ambiguity_threshold": upb(&thr)},
        "realization": {"orientation_certified": real.det_sign_rounded == event.orientation, "max_component_rel_err_upper": upb(&real.max_component_rel_err)},
        "provenance": "computed from the input text only; no lookup or matching against known events",
    });
    Ok(VectorEvent { source: pr.source, momenta: pr.p.clone(), event, line, orientation, max_residual: worst.0, report })
}

/// certified binary64 momenta of an NL1v1 line, written in the five-vector text format (binary64 source,
/// shortest round-trip decimal literals); `from_vectors` of the result reproduces the event up to rounding.
pub fn to_vectors(event_line: &str) -> Result<String, String> {
    let ev = parse_line(event_line)?;
    let r = crate::realize::realize(&ev)?;
    let mut out = format!("{HEADER} binary64\n");
    for i in 0..5 {
        let c = r.p64[i];
        out += &format!("{} {:?} {:?} {:?} {:?}\n", LEGS[i], c[0], c[1], c[2], c[3]);
    }
    Ok(out)
}
