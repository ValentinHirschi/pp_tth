//! The groups of graphs of one event at a requested width of the numbers: calls the formulas of the other modules and forms the errors.
use std::collections::BTreeMap;
use std::time::Instant;

pub type Row = [String; 4];
/// name -> rows in rising order of e. Groups and closed poles start at e^-4, G and H at e^-2, N and N' at e^0.
pub type Rows = BTreeMap<String, Vec<Row>>;
/// time per part: wall and CPU of this thread. On a free core they agree; on a shared core only the CPU time is a property of the program.
#[derive(Clone, Default)]
pub struct Times { pub v: Vec<(String, f64, f64)> }
#[derive(Clone, Copy)]
pub struct Stamp(Instant, f64);
pub fn thread_cpu() -> f64 { std::fs::read_to_string("/proc/thread-self/schedstat").ok().and_then(|t| t.split(' ').next()?.parse::<f64>().ok()).unwrap_or(0.0) * 1e-9 }
impl Times {
    pub fn now(&self) -> Stamp { Stamp(Instant::now(), thread_cpu()) }
    pub fn lap(&mut self, n: &str, t: &mut Stamp) { oneloop_live::stop::check(); let s = self.now(); let (w, c) = ((s.0 - t.0).as_secs_f64(), s.1 - t.1); *t = s; if let Some(x) = self.v.iter_mut().find(|x| x.0 == n) { x.1 += w; x.2 += c; } else { self.v.push((n.into(), w, c)); } }
}
/// precision setting without a requested number of digits. Normal: 128-bit numbers. Rescue: the same code with more bits and nodes
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Cfg { Normal, Rescue }

/// place of the rest of a coefficient that is zero by counting: key "rest NAME" in `Rows`, "-" where nothing is replaced
pub fn no_rest() -> Row { std::array::from_fn(|_| "-".into()) }
/// structural zeros of q36, mixed8 and q11 (the list ZEROS of the assembly): (order, part) with part 0 = re, 1 = im
pub fn is_zero(role: &str, k: i32, part: usize) -> bool { matches!((role, k, part), ("q36", -4, _) | ("q36", -3, 1) | ("mixed8", -4, _) | ("mixed8", -3, _) | ("mixed8", -2, 1) | ("q11", -4, _) | ("q11", -3, _)) }

// ---------------- topside6, topline8, crossline8, penta4 ----------------
pub fn dressed_groups<const N: usize>(line: &str, st: &crate::dressed::api::Setting, tm: &mut Times) -> Result<Rows, String> {
    use crate::dressed::{api::*, fpx::Ctx};
    let mut t = tm.now(); let kin = if st.floor==0. {crate::dressed::event::event_wide(&format!("{line}\n"))?}else{crate::dressed::event::event(&format!("{line}\n"))?}; let ctx = Ctx::<N>::new(); tm.lap("dressed constants", &mut t); let mut all = vec![];
    for (i, f) in FAMILIES.iter().enumerate() { all.extend(family(&ctx, &kin, f, st)); tm.lap(["D110 H3a H4a + topside G", "D107 H3b H4b + topside Q", "D108 X3a X4a", "D109 X3b X4b", "topline F3", "topline F4"][i], &mut t); }
    let r = role_rows(&ctx, &all, st); tm.lap("dressed sums", &mut t); Ok(ROLES.iter().map(|x| x.to_string()).zip(r).collect())
}

/// Exact reduction at every requested width avoids the fixed precision
/// and the cancellation cut of the 256-bit coefficient algebra.
pub fn requested_dressed(line:&str,tm:&mut Times,words:usize,log2h:u32,nodes:usize,digits:usize)->Result<Rows,String>{
    use crate::dressed::api::*;
    fn run<const W:usize>(line:&str,tm:&mut Times,st:&Setting)->Result<Rows,String>{
        let mut t=tm.now();
        let kin=crate::dressed::event::event_wide(&format!("{line}\n"))?;
        let ctx=crate::dressed::fpx::Ctx::<W>::new();
        let mut all=vec![];
        for family in FAMILIES { all.extend(pair_family(&ctx,&kin,family,st,true)); }
        let rows=role_rows(&ctx,&all,st);
        tm.lap("dressed paired",&mut t);
        Ok(ROLES.iter().map(|r|r.to_string()).zip(rows).collect())
    }
    let st=&Setting {log2h,nodes,digits,floor:0.};
    match words {
        2=>run::<2>(line,tm,st),
        3=>run::<3>(line,tm,st),
        4=>run::<4>(line,tm,st),
        5=>run::<5>(line,tm,st),
        6=>run::<6>(line,tm,st),
        7=>run::<7>(line,tm,st),
        8=>run::<8>(line,tm,st),
        _=>unreachable!()
    }
}

/// Third, finer epsilon grid in a longer type. Its values check the first
/// grid. Only those values enter the comparison, never its error model.
pub fn dressed_check(line:&str,tm:&mut Times,words:usize,log2h:u32,nodes:usize,digits:usize)->Result<Rows,String>{
    let st=&crate::dressed::api::Setting{log2h:log2h+1,nodes:nodes+2,digits,floor:0.};
    match words {
        3=>dressed_groups::<3>(line,st,tm),
        4=>dressed_groups::<4>(line,st,tm),
        5=>dressed_groups::<5>(line,st,tm),
        6=>dressed_groups::<6>(line,st,tm),
        8=>dressed_groups::<8>(line,st,tm),
        _=>unreachable!()
    }
}
