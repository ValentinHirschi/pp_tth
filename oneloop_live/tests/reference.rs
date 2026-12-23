//! Comparison with the MadLoop tables and the stored amplitudes of the project, all helicities.
//! Run with --nocapture to see the table of differences.
use oneloop_live::api::*;
use oneloop_live::kinematics::Channel;
use std::collections::BTreeMap;

const DATA: &str = include_str!("data/reference.txt");

struct Line { largest: f64, ratio: f64, count: usize, stated: f64 }

fn cases() -> (BTreeMap<String, (f64, f64, [[f64; 4]; 5])>, Vec<Vec<&'static str>>) {
    let mut events = BTreeMap::new();
    let mut rows = vec![];
    for l in DATA.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = l.split(' ').collect();
        if f[0] == "EVENT" {
            let v: Vec<f64> = f[2..].iter().map(|x| x.parse().unwrap()).collect();
            events.insert(f[1].to_string(), (v[0], v[1], std::array::from_fn(|i| std::array::from_fn(|m| v[2 + 4 * i + m]))));
        } else { rows.push(f); }
    }
    (events, rows)
}

#[test]
fn madloop_and_stored_amplitudes() {
    let (events, rows) = cases();
    let mut done: BTreeMap<(String, String, String), OneLoop> = BTreeMap::new();
    let mut out: BTreeMap<(String, String, String, i32), Line> = BTreeMap::new();
    let z2 = std::f64::consts::PI.powi(2) / 12.0;
    // Double poles of the tables, for the change of normalisation.
    let mut double: BTreeMap<(String, String, String, String, String), (f64, f64)> = BTreeMap::new();
    for f in rows.iter().filter(|f| f[0] == "ROW" && f[7] == "-2") { double.insert((f[1].into(), f[2].into(), f[3].into(), f[4].into(), f[5].to_string() + f[6]), (f[8].parse().unwrap(), f[9].parse().unwrap_or(0.0))); }
    for f in &rows {
        let key = (f[2].to_string(), f[3].to_string(), f[4].to_string());
        let r = done.entry(key).or_insert_with(|| {
            let (mt, mh, p) = events[f[3]];
            let r = Request { channel: if f[2] == "gg" { Channel::Gg } else { Channel::Qqbar }, momenta: p, top_mass: mt, higgs_mass: mh, mu_squared: f[4].parse().unwrap(), last_order: 1, setting: Setting::Normal, n_light: 5, relations: true, fault: Default::default() };
            evaluate(&r).unwrap_or_else(|e| panic!("{} {}: {e}", f[2], f[3]))
        });
        let quantity = match f[6] { "born" => None, "bare" | "full_bare" => Some(0), "renormalized" | "full_ren" => Some(1), "light" | "light_bare" => Some(3), "light_renormalized" | "light_ren" => Some(4), x => panic!("{x}") };
        let order: i32 = f[7].parse().unwrap();
        let o = (order + 2) as usize;
        let h = if f[5] == "sum" { None } else { Some(r.helicities.iter().find(|h| h.helicities.iter().map(|x| if *x > 0 { '+' } else { '-' }).collect::<String>() == f[5]).unwrap()) };
        let num = |s: &str| if s == "-" { None } else { Some(s.parse::<f64>().unwrap()) };
        let mut diff = 0f64;
        let (stated, scale, theirs);
        if f[0] == "ROW" {
            let (re, im) = (num(f[8]), num(f[9]));
            let (v, e) = match (quantity, h) {
                (None, None) => ((r.born, 0.0), 1e-15 * r.born),
                (None, Some(h)) => ((h.born_squared, 0.0), 1e-15 * r.born),
                (Some(q), None) => { let i = &r.interference[q]; ((i.value[o].re, i.value[o].im), i.error[o]) }
                (Some(q), Some(h)) => { let i = &h.interference[q]; ((i.value[o].re, i.value[o].im), i.error[o]) }
            };
            // Size of this order and quantity at this event, not of the single number: MadLoop's accuracy goes with it.
            let size = |x: &OneLoop, q: usize, o: usize| { let v = x.interference[q].value[o]; v.re.hypot(v.im) };
            scale = match quantity { None => r.born, Some(q) => size(r, q, o).max(size(r, q, 2)) };
            let d2 = if order == 0 { double.get(&(f[1].into(), f[2].into(), f[3].into(), f[4].into(), f[5].to_string() + f[6])).copied().unwrap_or((0.0, 0.0)) } else { (0.0, 0.0) };
            if let Some(x) = re { diff = diff.max((x - z2 * d2.0 - v.0).abs()); }
            if let Some(x) = im { diff = diff.max((x - z2 * d2.1 - v.1).abs()); }
            stated = e;
            theirs = 0.0;
        } else {
            let k: usize = f[8].parse().unwrap();
            let (re, im) = (num(f[9]).unwrap(), num(f[10]).unwrap());
            theirs = f[11].parse::<f64>().unwrap();
            let h = h.unwrap();
            let (v, e) = match quantity { None => (h.born[k], 1e-15 * r.born.sqrt()), Some(q) => (h.amplitudes[q].value[o][k], h.amplitudes[q].error[o][k]) };
            diff = (v.re - re).hypot(v.im - im);
            stated = e;
            scale = r.helicities.iter().flat_map(|h| match quantity { None => h.born.clone(), Some(q) => h.amplitudes[q].value[o].iter().chain(&h.amplitudes[q].value[2]).copied().collect() }).map(|z| z.re.hypot(z.im)).fold(0.0, f64::max);
        }
        let l = out.entry((f[1].into(), f[2].into(), f[6].into(), order)).or_insert(Line { largest: 0.0, ratio: 0.0, count: 0, stated: 0.0 });
        if scale > 0.0 { l.largest = l.largest.max(diff / scale); l.stated = l.stated.max(stated / scale); }
        if theirs > 0.0 { l.ratio = l.ratio.max(diff / (theirs + stated)); }
        l.count += 1;
    }
    println!("{:38} {:6} {:20} {:>5} {:>7} {:>12} {:>12} {:>14}", "table", "chan", "quantity", "order", "numbers", "diff/size", "own error", "diff/errors");
    let mut bad = vec![];
    for ((t, c, q, o), l) in &out {
        println!("{t:38} {c:6} {q:20} {o:>5} {:>7} {:>12.1e} {:>12.1e} {:>14}", l.count, l.largest, l.stated, if l.ratio > 0.0 { format!("{:.2}", l.ratio) } else { "-".into() });
        let limit = if *o == 1 { 1e-5 } else { 2e-8 };
        if !(l.largest < limit) { bad.push(format!("{t} {c} {q} {o}: {:.1e}", l.largest)); }
    }
    assert!(done.values().all(|r| r.diagnostics.repeated.is_none()));
    assert!(bad.is_empty(), "{bad:#?}");
}
