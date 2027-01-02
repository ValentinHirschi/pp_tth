//! Scratch test: ratio of a stored numerator at an event to exact words of an older program.
use rug::Rational;
use std::collections::BTreeMap;
use twoloop_live::{Event, numerators::Numerator};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<String> = std::env::args().collect();
    let ev: serde_json::Value = serde_json::from_slice(&std::fs::read(&a[1])?)?;
    let q = |v: &serde_json::Value| v.as_str().unwrap().parse::<Rational>().unwrap();
    let event = Event::new(std::array::from_fn(|i| q(&ev["invariants"][i])), Rational::from(1))?;
    for pair in a[2..].chunks(2) {
        let t = std::time::Instant::now();
        let own = Numerator::from_bytes(&std::fs::read(&pair[0])?)?.at(&event)?;
        let s = t.elapsed().as_secs_f64();
        let own: BTreeMap<[i8; 11], [Rational; 3]> = own.into_iter().collect();
        let old: serde_json::Value = serde_json::from_slice(&std::fs::read(&pair[1])?)?;
        let mut ratios: BTreeMap<String, usize> = BTreeMap::new();
        let old: BTreeMap<[i8; 11], [Rational; 3]> = old["requests"].as_array().unwrap().iter().map(|r| {
            (serde_json::from_value(r[0].clone()).unwrap(), std::array::from_fn(|i| q(&r[1][i])))
        }).collect();
        let zero: [Rational; 3] = Default::default();
        for k in own.keys().chain(old.keys().filter(|k| !own.contains_key(*k))) {
            let (x, y) = (own.get(k).unwrap_or(&zero), old.get(k).unwrap_or(&zero));
            for i in 0..3 {
                if x[i] == 0 && y[i] == 0 { continue }
                let r = if y[i] == 0 { "only own".into() } else { Rational::from(&x[i] / &y[i]).to_string() };
                *ratios.entry(if r.len() > 20 { "other".into() } else { r }).or_default() += 1;
            }
        }
        println!("{} words {} old {} ratio {:?} at {:.4} s", pair[0].rsplit('/').next().unwrap(), own.len(), old.len(), ratios, s);
    }
    Ok(())
}
