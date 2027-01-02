//! `twoloop-replay-record SETTINGS.json OUT.rec.gz`: the file that `Replayed` reads, from the
//! `reduction` part of the settings of `twoloop-record`, for charts that have no such file yet.
//! It is made for the momenta of this chart, so its placement is `identity`.
use serde_json::Value;
use std::io::Write;
use std::time::Instant;
use twoloop_live::kinematics::higgs_mass_squared;
use twoloop_live::replay::{Equations, Record};

type Outcome<T> = Result<T, Box<dyn std::error::Error>>;

fn file(path: &Value) -> Outcome<Value> {
    let path = path.as_str().ok_or("no path")?;
    Ok(serde_json::from_slice(&std::fs::read(path).map_err(|e| format!("{path}: {e}"))?)?)
}

fn inner(value: Value, key: &str) -> Value {
    if value.is_object() { value[key].clone() } else { value }
}

fn main() -> Outcome<()> {
    let [settings, out] = &std::env::args().skip(1).collect::<Vec<_>>()[..] else { return Err("arguments".into()) };
    let settings = file(&settings.as_str().into())?;
    let r = &settings["reduction"];
    let lines: Vec<(Value, [i64; 6])> = serde_json::from_value(file(&r["family"])?["lines"].clone())?;
    let alive: Vec<usize> = serde_json::from_value(inner(file(&r["nonzero"])?, "FamId"))?;
    let mut sectors = vec![false; 256];
    for s in alive {
        *sectors.get_mut(s).ok_or("no such sector")? = true;
    }
    let equations = Equations {
        lines: lines.into_iter().map(|(mass, c)| (mass != 0, c)).collect(),
        sectors,
        masters: serde_json::from_value(inner(file(&r["masters"])?, "masters"))?,
        rows: serde_json::from_value(file(&r["rows"])?["rows"].clone())?,
        pivots: vec![],
    };
    let (given, begin) = (equations.rows.len(), Instant::now());
    let (record, _) = Record::make(equations, &higgs_mass_squared()).map_err(|fault| fault.to_string())?;
    let mut packed = flate2::write::GzEncoder::new(vec![], flate2::Compression::best());
    packed.write_all(&record.to_bytes())?;
    let packed = packed.finish()?;
    std::fs::write(out, &packed)?;
    println!(
        "{}: {given} equations, {} dependent, {} entries at the same time, {} bytes, {:.1} s",
        settings["name"], record.spare.len(), record.live, packed.len(), begin.elapsed().as_secs_f64()
    );
    Ok(())
}
