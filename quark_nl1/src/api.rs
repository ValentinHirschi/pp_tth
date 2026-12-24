//! The call: one exact event, and the number of digits asked for if any. What the numbers are is written down in `DEFINITION`.
use crate::{assembly::{asm, num::*}, digits, eval::*, gate, zeros};
use std::cell::Cell;

/// Largest number of digits that can be asked for.
pub const MAX_DIGITS: u32 = digits::MAX as u32;

/// The complete definition of the numbers, for a reader who knows perturbative QCD.
pub const DEFINITION: &str = "\
PROCESS      q(p1) qbar(p2) -> t(p3) tbar(p4) H(p5), light quarks massless, m_t = 173.3 GeV, m_H = 125 GeV, mu = m_t.
EXPANSION    M = M0 + M1 + M2 + ... in loops, with g_s = 1 and top-Higgs vertex -i (y = 1), each loop with its factor 1/(16 pi^2).
             n_l: number of massless quark flavours in closed loops. n_h = 1: closed top loops. The Higgs boson couples to top quarks only.
RESULT       F = I + Q, the coefficient of n_l^1 in the finite second-order part of |M|^2:
               I = 2 Re <M0 | M2fin>[n_l]            tree times two-loop amplitude: n_l alone and n_l n_h
               Q = 2 Re <M1fin[n_l] | M1fin[rest]>   part of the squared one-loop amplitude linear in n_l; rest: no closed loop, or a top loop
             summed over spins and colours of all particles, no average (1/36 for q qbar), no flux factor. Unit GeV^-2.
             Physical size with n_l flavours: n_l g_s^8 y^2 F, where y = m_t/v in the Standard Model.
RATIO        r = F / <M0|M0> / (1/(16 pi^2))^2, so that the term is n_l r (alpha_s/(4 pi))^2 times the tree.
NOT IN F     |M1fin[n_l]|^2 and two-loop chains of two light bubbles (n_l^2), all terms without a light loop (n_l^0), real radiation,
             parton densities. F alone is not a cross section.
GRAPHS       87 two-loop graphs with one closed light-quark loop. Two of them, a light bubble in a scaleless four-gluon tadpole, are exactly zero.
DIMENSION    d = 4 - 2e, 't Hooft-Veltman: external states in 4 dimensions. Bare loop measure exp(e gamma_E) mu^(2e) d^dk/(i pi^(d/2)) times 1/(16 pi^2).
ULTRAVIOLET  alpha_s in MS-bar with n_l light flavours at mu = m_t, the top loop subtracted at zero momentum to all orders in e (decoupling).
             Top mass, top field and Yukawa coupling on shell.
INFRARED     Minimal subtraction of the amplitude: M_fin = Z^-1 M, Z = 1 + a Z1 + a^2 Z2, a = alpha_s/(4 pi), poles in e only, no pi^2 terms:
               M1fin = M1 - a Z1 M0
               M2fin[n_l] = M2[n_l] - a Z1 M1[n_l] - a^2 Z2[n_l] M0
               Z1 = G0'/(4 e^2) + G0/(2 e)
               Z2[n_l] = -3 b0 G0'/(16 e^3) + (G1' - 4 b0 G0)/(16 e^2) + G1/(4 e),  b0 = -2/3
             G = a G0 + a^2 G1 is the anomalous dimension on the tree colour structure, G' = dG/dln(mu) = -2 CF c:
               G = c [ T12 ln(mu^2/(-s)) + sum_{i=1,2; j=3,4} Tij ln(m_t mu/(2 pi.pj)) - T34 b coth(b) ] + 2 g_q + 2 g_t
               ln(-s) = ln(s) - i pi ; b = arccosh(p3.p4/m_t^2) - i pi
               Tij = colour charges Ti.Tj on the octet tree: T12 = T34 = 1/6, T13 = T24 = -7/6, T14 = T23 = -1/3 ; CF = 4/3, TF = 1/2
               order a:      c = 4      g_q = -3 CF                         g_t = -2 CF
               order a^2 n_l: c = -40/9  g_q = CF TF (130/27 + 2 pi^2/3)     g_t = (40/9) CF TF
             This is the subtraction of Becher and Neubert. A scheme whose operator has finite terms (Catani, q_T) gives another I and another Q.
ERRORS       The error of every number is an estimate from repeated calculations with other nodes, paths and number types. It is not a strict bound,
             and it says nothing about a mistake in the formulas. The poles cancel at every event, but the poles do not test the finite part.
";

/// One result as decimal text with its absolute error.
#[derive(Clone, Debug)]
pub struct Quantity { pub name: &'static str, pub value: String, pub error: String, /** digits in the stated error, rounded down */ pub reached: u32 }
#[derive(Clone, Debug)]
pub struct Answer {
    /// `NL1v1 s t13 t14 t23 t24 sign` as reduced fractions: exactly the event of the numbers.
    pub line: String,
    pub requested: Option<u32>,
    /// With a request: over all results, intermediate rows and exact relations. Without: the smallest of the results.
    pub reached: u32,
    pub limited_by: String,
    /// `finite`, `ratio_to_tree`, `interference_light`, `interference_light_heavy`, `square_light`, `square_light_heavy`, `interference`, `square`
    pub results: Vec<Quantity>,
    pub warnings: Vec<String>,
    /// All intermediate rows, one per line.
    pub record: String,
}
#[derive(Clone, Debug)]
pub enum Refusal {
    /// The event cannot be calculated: not physical, or closer to an edge than the program was tested.
    Event(String),
    /// Something failed on the way: no reliable number.
    NoNumber(String),
    /// Fewer digits than asked for: no number, but how far it got. `relative_error` belongs to `limited_by`.
    NotReached { line: String, requested: u32, reached: u32, limited_by: String, relative_error: Option<String>, record: String },
}
impl std::fmt::Display for Refusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self { Refusal::Event(m) | Refusal::NoNumber(m) => f.write_str(m), Refusal::NotReached { requested, reached, limited_by, .. } => write!(f, "{requested} digits asked for, {reached} reached, limited by {limited_by}") }
    }
}

const NAMES: [&str; 8] = ["finite", "ratio_to_tree", "interference_light", "interference_light_heavy", "square_light", "square_light_heavy", "interference", "square"];

/// An event line as exact reduced fractions. The entries may be fractions or decimal numbers of any length.
pub fn canonical(line: &str) -> Result<String, String> { digits::canonical(line) }

/// Checks a number of digits.
pub fn check_digits(n: u32) -> Result<(), String> {
    if (1..=MAX_DIGITS).contains(&n) { return Ok(()); }
    Err(format!("digits must be a whole number from 1 to {MAX_DIGITS} for this contribution: beyond {MAX_DIGITS} the 384-bit inputs of the triangle graphs and the 512-bit rules for logarithmic end points are too short"))
}

/// Evaluates one event. Without `digits`: 24 printed decimals with the errors of a fast calculation (aim: 1e-7 of F or better).
pub fn evaluate(line: &str, digits: Option<u32>) -> Result<Answer, Refusal> {
    let line = canonical(line).map_err(Refusal::Event)?;
    if let Some(n) = digits { check_digits(n).map_err(Refusal::Event)?; }
    without_panic_messages(|| match digits { None => normal(&line), Some(n) => requested(&line, n) })
}

fn normal(line: &str) -> Result<Answer, Refusal> {
    guard(|| gate::check(line)).map_err(Refusal::Event)?;
    let e = compute(line).map_err(Refusal::NoNumber)?;
    let (s, o, x) = finish(&e).map_err(Refusal::NoNumber)?;
    let (i, q) = (o.h2_l.at(0).and_then(|l| Ok(l.re.add(&o.h2_h.at(0)?.re))).map_err(Refusal::NoNumber)?, o.cross_l.add(&o.cross_h));
    let err = |v| asm::error(v, &s).0;
    let mut v = vec![(x.value.clone(), x.err.clone()), (x.ratio.clone(), err(&o.ratio))];
    v.extend(x.split.iter().map(|p| (p.1.clone(), p.2.clone()))); v.push((i.v.clone(), err(&i))); v.push((q.v.clone(), err(&q)));
    let results = NAMES.iter().zip(&v).map(|(n, (v, u))| Ok(quantity(n, sci(v, 24), with_print(v, u)?))).collect::<Result<Vec<_>, String>>().map_err(Refusal::NoNumber)?;
    let least = results.iter().min_by_key(|r| r.reached).unwrap();
    let warnings = e.notes.iter().filter_map(|n| n.strip_prefix("WARNING ")).map(String::from).collect();
    Ok(Answer { line: line.into(), requested: None, reached: least.reached, limited_by: least.name.into(), warnings, record: record(&e, &results), results })
}
/// The error of a number printed with 24 digits, with half a unit of the last one.
fn with_print(v: &Q, u: &Q) -> Result<String, String> { if v.is_zero() { return Ok(sci(u, 3)); } Ok(sci(&(u + &half_unit(&sci(v, 24))?), 3)) }

fn requested(line: &str, n: u32) -> Result<Answer, Refusal> {
    guard(|| gate::check_wide(line)).map_err(Refusal::Event)?;
    let (e, g) = digits::evaluate(line, n as usize).map_err(Refusal::NoNumber)?;
    let limited_by = g.limit.replace('\n', " ");
    if g.reached < n as usize {
        let relative_error = g.has_estimate().then(|| g.relative_error());
        return Err(Refusal::NotReached { line: line.into(), requested: n, reached: g.reached as u32, limited_by, relative_error, record: e.notes.iter().map(|m| format!("note {}\n", m.replace('\n', " "))).collect() });
    }
    let results: Vec<_> = NAMES.iter().zip(&g.values).map(|(n, v)| quantity(n, v.1.clone(), v.2.clone())).collect();
    let mut t = record(&e, &results); t += &format!("limiting_part {limited_by}\nrelative_error {}\nrelations_max_relative {}\n", g.relative_error(), g.relations());
    Ok(Answer { line: line.into(), requested: Some(n), reached: g.reached as u32, limited_by, results, warnings: vec![], record: t })
}

fn quantity(name: &'static str, value: String, error: String) -> Quantity {
    let reached = match (dec(&value), dec(&error)) { (Ok(v), Ok(e)) if !v.is_zero() => digits::count(&(&e / &v.abs())) as u32, _ => 0 };
    Quantity { name, value, error, reached }
}
fn record(e: &Eval, results: &[Quantity]) -> String {
    let mut t = e.text(); for l in zeros::check(e).0 { t += &l; t.push('\n'); }
    for r in results { t += &format!("result {} {} error {}\n", r.name, r.value, r.error); } t
}

thread_local! { static QUIET: Cell<bool> = const { Cell::new(false) }; }
/// A part that cannot go on panics, `guard` catches it and the text becomes the reason of a refusal. The message is then not printed a second time.
/// Panics outside this call are reported as before.
fn without_panic_messages<T>(f: impl FnOnce() -> T) -> T {
    static HOOK: std::sync::Once = std::sync::Once::new();
    HOOK.call_once(|| { let old = std::panic::take_hook(); std::panic::set_hook(Box::new(move |i| if !QUIET.with(Cell::get) { old(i) })); });
    struct Reset(bool); impl Drop for Reset { fn drop(&mut self) { QUIET.with(|q| q.set(self.0)); } }
    let _reset = Reset(QUIET.with(|q| q.replace(true))); f()
}
