//! One event: all parts, each guarded, then the assembly. A part that fails leaves its name out; the assembly then refuses.
use crate::groups::*;
use crate::zeros;
use crate::assembly::{asm, input::{self, Supply, Var}, judge, lau::*, num::*};
use std::collections::BTreeMap;
use std::panic::{catch_unwind, AssertUnwindSafe};

/// rows: value and error as they enter the assembly. rests: what was computed where a coefficient is zero by counting and the row holds a plain 0.
#[derive(Clone, Default)]
pub struct Eval { pub line: String, pub setting: String, pub rows: Rows, pub rests: Rows, pub fail: Vec<(String, String)>, pub times: Times, pub notes: Vec<String> }
/// the three parts of the program that can be repeated on their own
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Half { Undressed, Dressed, Triangle }
pub const HALVES: [Half; 3] = [Half::Undressed, Half::Dressed, Half::Triangle];
impl Half {
    pub fn of(n: &str) -> Half { if n == "triangle6" { Half::Triangle } else if crate::dressed::api::ROLES.contains(&n) { Half::Dressed } else { Half::Undressed } }
    /// names under which a failure of the part is recorded
    fn names(self) -> Vec<&'static str> { match self { Half::Undressed => vec!["q36", "mixed8", "q11", "lower"], Half::Dressed => crate::dressed::api::ROLES.to_vec(), Half::Triangle => vec!["triangle6"] } }
    fn text(self) -> &'static str { match self { Half::Undressed => "undressed parts", Half::Dressed => "dressed parts", Half::Triangle => "triangle6" } }
}
pub fn guard<T>(f: impl FnOnce() -> Result<T, String>) -> Result<T, String> {
    match catch_unwind(AssertUnwindSafe(f)) { Ok(r) => r, Err(e) if oneloop_live::stop::is_stop(&*e) => std::panic::resume_unwind(e), Err(e) => Err(e.downcast_ref::<String>().cloned().or_else(|| e.downcast_ref::<&str>().map(|s| s.to_string())).unwrap_or_else(|| "failed without a message".into())) }
}

/// half a unit of the last printed digit
pub fn half_unit(v: &str) -> Result<Q, String> { let (m, ex) = v.split_once(['e', 'E']).unwrap_or((v, "0")); let n = m.find('.').map(|i| m.len() - i - 1).unwrap_or(0) as i64; dec(&format!("5e{}", ex.parse::<i64>().map_err(|_| "exponent")? - n - 1)) }
/// The error of a row: the error of the part (numerical, and rounding of the inputs) plus half a unit of the last printed digit, rounded up.
/// A plain 0 has no digits; its error stays as it is.
pub fn seal(v: &str, e: &str) -> Result<String, String> { input::decimal(v)?; let x = input::decimal(e)?; if x.is_negative() { return Err("negative error".into()); } if v == "0" || (input::decimal(v)?.is_zero() && v.contains(['e', 'E'])) { return Ok(e.into()); } /* an exact zero: the format with exponent never rounds to 0 */ Ok(sci(&(&(&x + &half_unit(v)?) * &q(1001, 1000)), 4)) }

/// one part with one setting, into `e`; old entries of the part are replaced
pub fn run_part(e: &mut Eval, h: Half, cfg: Cfg) {
    let line = e.line.clone(); let mut tm = Times::default(); let mine = |n: &str| Half::of(n) == h || n == "lower" && h == Half::Undressed;
    e.rows.retain(|n, _| !mine(n)); e.rests.retain(|n, _| !mine(n)); e.fail.retain(|x| !mine(&x.0)); let mut note = vec![];
    let r = guard(|| { let r = match h { Half::Undressed => undressed_part(&line, cfg, &mut tm), Half::Dressed => dressed_part(&line, cfg, &mut tm)?, Half::Triangle => { let (r, n) = triangle_part(&line, cfg, &mut tm)?; note = n; r } };
        let mut rows = Rows::new(); let mut rests = Rows::new(); for (n, v) in r { if let Some(m) = n.strip_prefix("rest ") { rests.insert(m.into(), v); continue; }
            let w: Vec<Row> = v.iter().map(|x| Ok([x[0].clone(), x[1].clone(), seal(&x[0], &x[2]).map_err(|m| format!("{n}: {m}"))?, seal(&x[1], &x[3]).map_err(|m| format!("{n}: {m}"))?])).collect::<Result<_, String>>()?; rows.insert(n, w); } Ok((rows, rests)) });
    match r { Ok((a, b)) => { e.rows.extend(a); e.rests.extend(b); } Err(m) => for n in h.names() { e.fail.push((n.into(), m.clone())); } }
    e.notes.extend(note); e.times.v.extend(tm.v);
}
pub fn evaluate(line: &str, cfg: Cfg) -> Result<Eval, String> {
    guard(|| crate::gate::check(line))?;
    let mut e = Eval { line: line.into(), setting: format!("{cfg:?}").to_lowercase(), ..Default::default() }; for h in HALVES { run_part(&mut e, h, cfg); } Ok(e)
}
impl Eval {
    pub fn text(&self) -> String { let mut s = format!("line {}\n{}\nsetting {}\n", self.line, crate::masses::tag(), self.setting); for (k, t) in [("row", &self.rows), ("rest", &self.rests)] { for (n, v) in t { let lo = lowest(n); for (i, r) in v.iter().enumerate() { if k == "row" || r.iter().any(|x| x != "-") { s += &format!("{k} {n} {} {}\n", lo + i as i32, r.join(" ")); } } } }
        for (n, m) in &self.fail { s += &format!("fail {} {}\n", n, m.replace('\n', " ")); } for (n, _, t) in &self.times.v { s += &format!("time {:.6} {}\n", t, n); } for n in &self.notes { s += &format!("note {}\n", n.replace('\n', " ")); } s + "end\n" }
}
pub fn lowest(n: &str) -> i32 { match n { "N" | "N'" => 0, "G" | "H" => -2, _ => -4 } }

struct B { vars: Vec<Var> }
impl B {
    fn num(&mut self, name: &str, k: i32, part: &str, v: &str, e: &str) -> Result<V, String> {
        let val = input::decimal(v)?; let role = name; let mut note = String::new(); let mut err = if e == "none" { note = "no error given".into(); None } else { Some(input::decimal(e)?) };
        if err.as_ref().is_some_and(|x| x.is_negative()) { return Err(format!("negative error in {name} e^{k}")); }
        if err.as_ref().is_some_and(|x| x.is_zero()) {
            let listed = zeros::LIST.iter().any(|z| z.role == role && z.k == k && (z.part == 2 || ["re", "im"][z.part] == part));
            if val.is_zero() && listed { return Ok(V::c(val)); } note = "zero error without a stated reason".into(); err = None; }
        if k == 0 && part == "re" && val.is_zero() && input::ROLES.contains(&role) { note = "the value has only zero digits, this counts as a missing error".into(); err = None; }
        let id = self.vars.len() as u16; self.vars.push(Var { name: format!("{name} e^{k} {part}"), err, note, plain: v == "0" }); Ok(V { v: val, g: [(id, qi(1))].into() })
    }
    fn lau(&mut self, name: &str, lo: i32, r: &[Row]) -> Result<Lau, String> { let mut c = vec![]; for (i, x) in r.iter().enumerate() { let k = lo + i as i32; c.push(C::new(self.num(name, k, "re", &x[0], &x[2])?, self.num(name, k, "im", &x[1], &x[3])?)); } Ok(Lau::known(lo, c)) }
}
/// the input of the assembly
pub fn supply(e: &Eval) -> Result<Supply, String> {
    let kn = input::kin(&e.line)?; let mut b = B { vars: vec![] }; let mut groups = BTreeMap::new(); let mut miss = vec![];
    let get = |n: &str, len: usize| -> Result<Vec<Row>, String> { let r = e.rows.get(n).ok_or_else(|| format!("{n}: {}", e.fail.iter().find(|f| f.0 == n || f.0 == "lower" && ["N", "N'", "G", "H", "TRI6"].contains(&n)).map(|f| f.1.clone()).unwrap_or("not given".into())))?; if r.len() != len { return Err(format!("{n}: {} orders instead of {len}", r.len())); } Ok(r.clone()) };
    for r in input::ROLES { match get(r, 5) { Ok(x) => { groups.insert(r.to_string(), b.lau(r, -4, &x)?); } Err(m) => miss.push(m) } }
    let mut low = |n: &str, lo: i32, len: usize| match get(n, len) { Ok(x) => b.lau(n, lo, &x).map(Some), Err(m) => { miss.push(m); Ok(None) } };
    let (n, np, g, h) = (low("N", 0, 1)?, low("N'", 0, 1)?, low("G", -2, 4)?, low("H", -2, 4)?);
    if !miss.is_empty() { return Err(format!("missing: {}", miss.join(" ; "))); }
    Ok(Supply { kin: std::rc::Rc::new(kn), vars: b.vars, groups, n: n.unwrap().c[0].clone(), np: np.unwrap().c[0].clone(), g: g.unwrap(), h: h.unwrap() })
}
/// poles of the inserted triangle6 against the formula in terms of one-loop graphs (row TRI6): largest difference over the sum of the errors
pub fn triangle_poles(e: &Eval) -> Result<f64, String> {
    let x = e.rows.get("triangle6").ok_or("no triangle6")?; let y = e.rows.get("TRI6").ok_or("no closed poles")?; let mut w = 0f64;
    for (a, b) in x.iter().zip(y) { for c in 0..2 { if a[c + 2] == "none" { continue; } let d = (&input::decimal(&a[c])? - &input::decimal(&b[c])?).abs(); if d.is_zero() { continue; } let er = &input::decimal(&a[c + 2])? + &input::decimal(&b[c + 2])?; w = w.max(if er.is_zero() { f64::INFINITY } else { f(&(&d / &er)) }); } } Ok(w)
}
/// F and what it consists of; `split`: name, value, error
pub struct Finite { pub value: Q, pub err: Q, pub reference: Q, pub ratio: Q, pub split: Vec<(&'static str, Q, Q)>, /** |F - F by the second assembly route| */ pub route: Q }
/// the finite coefficient, or the reason why there is none
pub fn finish(e: &Eval) -> Result<(Supply, asm::Out, Finite), String> {
    let none = |m: String| format!("no finite number: {m}");
    let s = supply(e).map_err(none)?;
    if !e.fail.is_empty() { return Err(none(format!("a part failed although its rows are there: {}", e.fail.iter().map(|x| format!("{}: {}", x.0, x.1)).collect::<Vec<_>>().join(" ; ")))); }
    let bad = zeros::check(e).1; if !bad.is_empty() { return Err(none(format!("a coefficient that is zero by counting is not zero: {}", bad.iter().map(|x| x.1.as_str()).collect::<Vec<_>>().join(" ; ")))); }
    let o = judge::whole(&s)?; let t = triangle_poles(e).map_err(none)?; if !(t <= 3.0) { return Err(format!("poles: those of triangle6 differ from the one-loop formula by {t:.1e} errors")); }
    let (er, miss, _) = asm::error(&o.hard, &s); if !miss.is_empty() { return Err(none(miss.join("; "))); }
    let r2 = crate::assembly::route2::hard(&s, &zero()).and_then(|x| x.at(0)).map_err(|m| none(format!("second route: {m}")))?; let route = (&r2.re.v - &o.hard.v).abs(); if route > er { return Err(none("the two assembly routes differ by more than the error".into())); }
    let (i2l, i2h) = (o.h2_l.at(0)?.re, o.h2_h.at(0)?.re); let split = [("I n_l", &i2l), ("I n_l n_h", &i2h), ("Q n_l", &o.cross_l), ("Q n_l n_h", &o.cross_h)].iter().map(|(n, v)| (*n, v.v.clone(), asm::error(v, &s).0)).collect();
    let a = asm::loop_a(); let fi = Finite { value: o.hard.v.clone(), err: er, reference: &(&a * &a) * &s.n.re.v, ratio: o.ratio.v.clone(), split, route }; Ok((s, o, fi))
}
/// the requested relative error of F
pub fn target() -> Q { q(1, 10_000_000) }
/// max(|F|, reference): the scale of all relative statements
pub fn scale(x: &Finite) -> Q { if x.value.abs() > x.reference { x.value.abs() } else { x.reference.clone() } }
/// Ok, or the parts to repeat and the reason
pub fn verdict(e: &Eval) -> Result<(), (Vec<Half>, String)> {
    if !e.fail.is_empty() { return Err((HALVES.iter().copied().filter(|h| e.fail.iter().any(|x| Half::of(&x.0) == *h)).collect(), e.fail.iter().map(|x| format!("{}: {}", x.0, x.1)).collect::<Vec<_>>().join(" ; "))); }
    let bad = zeros::check(e).1; if !bad.is_empty() { return Err((HALVES.iter().copied().filter(|h| bad.iter().any(|x| Half::of(&x.0) == *h)).collect(), bad[0].1.clone())); }
    let (s, o, x) = finish(e).map_err(|m| (HALVES.to_vec(), m))?; let lim = &scale(&x) * &target(); if x.err <= lim { return Ok(()); }
    let c = asm::error(&o.hard, &s).2; let share = |h: Half| c.iter().filter(|x| Half::of(x.0.split(' ').next().unwrap()) == h).fold(zero(), |a, x| &a + &x.1); let v: Vec<Half> = HALVES.iter().copied().filter(|h| &share(*h) * &qi(5) > lim).collect();
    Err((v, format!("error {:.1e} of the scale", f(&(&x.err / &scale(&x))))))
}
/// one event without a requested number of digits: the normal setting, then once more with longer numbers the parts that are not good enough by their own account
pub fn compute(line: &str) -> Result<Eval, String> {
    let mut e = passes(line)?; if let Ok((_, _, x)) = finish(&e) { e.notes.extend(warning(&x)); } Ok(e)
}
/// the note for a large stated error; it stands in the record, not only in the report
pub fn warning(x: &Finite) -> Option<String> { let m = scale(x); if x.err > &m * &q(1, 1_000_000) { Some(format!("WARNING the stated error is {:.1e} of the scale, above 1e-6", f(&(&x.err / &m)))) } else { None } }
fn passes(line: &str) -> Result<Eval, String> {
    let mut a = evaluate(line, Cfg::Normal)?; a.setting = "auto".into(); let mut done: Vec<Half> = vec![];
    // after every rescue the whole result is judged again: a part that stopped can hide a second part whose error is too large. Every part is rescued at most once
    loop {
        let Err((halves, why)) = verdict(&a) else { return Ok(a) };
        let todo: Vec<Half> = halves.into_iter().filter(|h| !done.contains(h) && !(*h == Half::Triangle && a.fail.iter().any(|x| x.0 == "triangle6" && (x.1.starts_with("[192 bit]") || x.1.starts_with("[same run]"))))).collect();
        if todo.is_empty() { a.notes.push(format!("WARNING the target of auto (error of F at most 1e-7 of the scale) is missed and no part is left to repeat ({}): {why}", if done.is_empty() { "no rescue was made".to_string() } else { format!("rescued: {}", done.iter().map(|h| h.text()).collect::<Vec<_>>().join(", ")) })); return Ok(a); } let mut b = a.clone(); b.times = Times::default();
        for h in &todo { run_part(&mut b, *h, Cfg::Rescue); done.push(*h); }
        b.times.v.extend(a.times.v.iter().map(|(n, w, c)| (format!("first pass: {}", n.trim_start_matches("first pass: ")), *w, *c))); b.notes.push(format!("rescue of {}, because the pass before gave: {why}", todo.iter().map(|h| h.text()).collect::<Vec<_>>().join(", ")));
        // both passes must agree where both give a number
        if let (Ok(x), Ok(y)) = (finish(&a), finish(&b)) { if (&x.2.value - &y.2.value).abs() > &(&x.2.err + &y.2.err) * &qi(3) { b.fail.push(("lower".into(), "first pass and rescue disagree".into())); b.rows.remove("N"); return Ok(b); } }
        a = b;
    }
}
