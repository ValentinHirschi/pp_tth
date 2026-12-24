//! The three independent parts of an event, each with its normal and its longer setting.
pub use crate::parts::*;
pub fn undressed_part(line: &str, c: Cfg, tm: &mut Times) -> Rows { crate::exred::exact::jitter(0); crate::lower::exact::jitter(0); match c { Cfg::Normal => crate::fast::normal_undressed(line, tm), Cfg::Rescue => crate::fast::undressed::<4>(line, tm) } }
pub fn dressed_part(line: &str, c: Cfg, tm: &mut Times) -> Result<Rows, String> { match c {
    Cfg::Normal => crate::fast::normal_dressed(line, &crate::fast::Set { log2h: 17, nodes: 6, bits: 104.0, jitter: true }, tm), Cfg::Rescue => crate::fast::dressed_fast::<4>(line, &crate::fast::Set { log2h: 30, nodes: 6, bits: 200.0, jitter: true }, tm) } }
/// requested error of triangle6 relative to its modulus at every order
pub const TRI_TOL: f64 = 1e-9;
/// triangle6 with its own precision switch: f64, then double-double by itself; 192 bits in the second attempt, and at once outside the range where the
/// first two were tested (gate::TRI_TESTED). No rows when the tolerance is not reached.
pub fn triangle_part(line: &str, c: Cfg, tm: &mut Times) -> Result<(Rows, Vec<String>), String> {
    let mut t = tm.now(); let ev = crate::tri6::graphs::parse_event(line); if let Some(m) = crate::tri6::event::unphysical(&ev) { return Err(m); }
    let far = crate::gate::tri_untested(line)?; let o = match c { Cfg::Normal if far.is_none() => crate::tri6::event::compute(&ev, &crate::tri6::event::Set { tol: TRI_TOL, ..Default::default() }), _ => crate::tri6::event::compute_192_chain(&ev, TRI_TOL) };
    let lev = ["f64", "double-double", "192 bit"][o.level as usize]; tm.lap(&format!("triangle6 {lev}"), &mut t);
    if let Some(m) = &o.same { return Err(format!("[same run] {m}")); }
    if !o.good { return Err(format!("[{lev}] {}", o.notes.join("; "))); }
    let zero: Row = std::array::from_fn(|_| "0".into()); let mut v = vec![zero.clone(), zero]; let dig = [20, 32, 40][o.level as usize];
    for q in 0..3 { let (x, e) = (&o.hp[3][q], &o.v[3][q]); if !(e[2].is_finite() && e[3].is_finite()) { return Err("error is no number".into()); } v.push([x.re.to_sci(dig), x.im.to_sci(dig), format!("{:.4e}", e[2]), format!("{:.4e}", e[3])]); }
    let mut n = format!("triangle6 in {lev}, error {:.1e} of its modulus, left-over pole {:.1e}", o.rel, o.pole); if let Some(x) = o.first { n += &format!(", the stage before gave {x:.1e}"); } if let Some(m) = far { if o.level == 2 { n += &format!(", 192 bit at once because {m}"); } }
    Ok(([("triangle6".to_string(), v)].into(), vec![n, format!("triangle6 runs: a = {} | b = {}", o.runs[0], o.runs[1])]))
}
