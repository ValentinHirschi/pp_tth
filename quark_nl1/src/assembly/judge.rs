//! Decides whether a finite number may be given: every needed entry must be there with an error, and all poles must cancel within the errors.
use crate::assembly::{asm::*, input::*, lau::*, num::*};
type R<T> = Result<T, String>;
pub fn none() -> Fault { Fault::default() }
pub fn maxabs(x: &[&V]) -> Q { x.iter().map(|v| v.v.abs()).fold(zero(), |a, b| if a > b { a } else { b }) }
/// names of all entries without which no finite number may be shown: every entry with weight in a finite quantity, and every group entry at e^0
pub fn gaps(s: &Supply, o: &Out) -> Vec<String> {
    let mut m: Vec<String> = [&o.hard, &o.hard_l, &o.hard_h, &o.ratio, &o.cross_l, &o.cross_h, &s.n.re].iter().flat_map(|v| error(v, s).1).collect();
    for (r, x) in &s.groups { let c = x.at(0).unwrap(); for (v, part) in [(&c.re, "re"), (&c.im, "im")] { m.extend(error(v, s).1); if v.g.is_empty() { m.push(format!("{r} e^0 {part} (no error)")); } } }
    m.sort(); m.dedup(); m
}
/// the one place that decides whether finite numbers may be shown. Err: the reason
pub fn whole(s: &Supply) -> R<Out> { let o = assemble(s, &zero(), &none())?; judge(s, &o)?.1?; Ok(o) }
/// notes for the output, and the verdict. Pole rule: |residual| <= 3 err + floor, where floor is 1e-60 of the largest bare coefficient; at e^-3, e^-2, e^-1 also
/// 3 err <= 1e-4 of the larger component of bare_light at that order; an entry without error must be a plain 0, is named, and the pole is judged with the known errors
pub fn judge(s: &Supply, o: &Out) -> R<(Vec<String>, R<()>)> {
    let g = gaps(s, o); let mut big = zero(); for x in [&o.bare_l, &o.bare_h] { for k in -4..=0 { let c = x.at(k)?; let m = maxabs(&[&c.re, &c.im]); if m > big { big = m; } } } let floor = &big * &pw(-60);
    let (mut bad, mut open, mut zeros): (Vec<String>, Vec<String>, Vec<String>) = (vec![], vec![], vec![]);
    for (t, x) in [("hard2_light", &o.h2_l), ("hard2_nlnh", &o.h2_h)] { for k in -4..0 { let c = x.at(k)?; let b = o.bare_l.at(k)?; let size = maxabs(&[&b.re, &b.im]); for (v, part) in [(&c.re, "re"), (&c.im, "im")] {
        let e3 = &qi(3) * &error(v, s).0;
        for (i, _) in v.g.iter().filter(|x| !x.1.is_zero()) { let w = &s.vars[*i as usize]; if w.err.is_some() { continue; } let l = if w.plain { &mut zeros } else { &mut open }; let n = if w.plain { w.name.clone() } else { format!("{} is not a plain 0 and has no error ({})", w.name, w.note) }; if !l.contains(&n) { l.push(n); } }
        if v.v.abs() > &e3 + &floor { bad.push(format!("{t} e^{k} {part}: {} errors", if e3.is_zero() { "nonzero with zero".into() } else { sci(&(&(&v.v.abs() / &e3) * &qi(3)), 3) })); }
        if k > -4 && e3 > &size * &pw(-4) { open.push(format!("{t} e^{k} {part}: three times the error is {} of bare_light", if size.is_zero() { "more than 0".into() } else { sci(&(&e3 / &size), 2) })); } } } }
    let mut n = vec![]; if !zeros.is_empty() { n.push(format!("no error but a plain 0 in the file, pole judged with the known errors: {}", zeros.join(", "))); }
    if bad.is_empty() && open.is_empty() { n.push("poles cancel within three times their known errors".into()); }
    if !bad.is_empty() { n.push(format!("WARNING THE POLES DO NOT CANCEL: {}", bad.join(" ; ")));
        n.push("WARNING likely causes: a table whose header names one group and whose rows belong to another, chains of two light bubbles in the q36 sum, a part of a group given as the group, rows of another event, another chart. Compare the rows of every table with their source, first the tables that changed last.".into()); }
    if !open.is_empty() { n.push(format!("WARNING THE POLES CANNOT BE JUDGED: {}", open.join(" ; "))); }
    let v = if !g.is_empty() { Err(format!("no finite number: these entries have no usable error: {}", g.join("; "))) }
        else if !bad.is_empty() { Err(format!("the poles do not cancel: {}", bad.join(" ; "))) } else if !open.is_empty() { Err(format!("the errors are too large to judge the poles: {}", open.join(" ; "))) } else { Ok(()) };
    Ok((n, v))
}
pub fn pw(e: i32) -> Q { if e >= 0 { pow10(e as u32) } else { pow10((-e) as u32).inv() } }
