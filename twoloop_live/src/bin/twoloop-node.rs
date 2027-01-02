//! `twoloop-node SETTINGS.json NODE EVENT.json OUT.json [record]`: the lines of a chart at a
//! stored event, without a transport, from the same settings as `twoloop-record`. A test of
//! numerators and equations alone; `transport` can be missing in the settings. With
//! `"replay": {"record": PATH, "placement": ..}` the coefficients come from that file.
use rug::{Complex, Float, Rational};
use rustflow::linear_source::{RecordOptions, SystemSource};
use serde_json::{Value, json};
use std::collections::{BTreeMap, HashMap};
use std::time::Instant;
use twoloop_live::coefficients::{CoefficientSource, Recorded};
use twoloop_live::equations::{Family, Index, sector};
use twoloop_live::laurent::Fit;
use twoloop_live::numerators::Numerator;
use twoloop_live::replayed::Replayed;
use twoloop_live::{Event, RunContext};

type Outcome<T> = Result<T, Box<dyn std::error::Error>>;
const BITS: u32 = 400;

fn file(path: &Value) -> Outcome<Value> {
    let path = path.as_str().ok_or("no path")?;
    Ok(serde_json::from_slice(&std::fs::read(path).map_err(|e| format!("{path}: {e}"))?)?)
}

fn fraction(text: &Value) -> Outcome<Rational> {
    Ok(text.as_str().ok_or("no text")?.parse::<Rational>()?)
}

fn main() -> Outcome<()> {
    let arguments = std::env::args().collect::<Vec<_>>();
    let settings = file(&json!(arguments[1]))?;
    let r = &settings["reduction"];
    let lines: Vec<(Value, [i64; 6])> = serde_json::from_value(file(&r["family"])?["lines"].clone())?;
    let sectors = file(&r["nonzero"])?;
    let masters = file(&r["masters"])?;
    let family = Family {
        lines: lines.into_iter().map(|(mass, c)| (mass != 0, c)).collect(),
        sectors: serde_json::from_value(if sectors.is_object() { sectors["FamId"].clone() } else { sectors })?,
        masters: serde_json::from_value(if masters.is_object() { masters["masters"].clone() } else { masters })?,
        equations: serde_json::from_value(file(&r["rows"])?["rows"].clone())?,
    };
    let v = file(&json!(arguments[3]))?["invariants"].clone();
    let event = Event::new(
        [fraction(&v[0])?, fraction(&v[1])?, fraction(&v[2])?, fraction(&v[3])?, fraction(&v[4])?],
        Rational::from((1733, 10)),
    )?;
    let placement: twoloop_live::Placement = serde_json::from_value(settings["placement"].clone())?;

    let replay = settings.get("replay").filter(|r| !r.is_null());
    let begin = Instant::now();
    let mut system = family.system()?;
    for row in &mut system.system.derivatives.rows {
        row.clear();
    }
    let mut numbers: HashMap<Index, u32> = system.unknowns.iter().enumerate().map(|(i, x)| (*x, i as u32)).collect();
    let mut wanted = system.system.free.clone();
    let mut asked: BTreeMap<Index, u32> = family.masters.iter().copied().zip(wanted.iter().copied()).collect();
    let mut numerators = vec![];
    for entry in settings["numerators"].as_array().ok_or("no numerators")? {
        let numerator = Numerator::from_bytes(&std::fs::read(entry[1].as_str().ok_or("no path")?)?)?;
        for (index, _) in numerator.at(&event)? {
            if family.sectors.contains(&sector(&index)) {
                let next = system.system.order.len() as u32;
                let number = *numbers.entry(index).or_insert(next);
                if number == next {
                    system.system.order.push(number);
                }
                wanted.push(number);
                asked.insert(index, number);
            }
        }
        numerators.push(numerator);
    }
    // The integrals at the node.
    let node = settings["nodes"].as_array().ok_or("no nodes")?;
    let node = node.iter().find(|n| n["event"] == arguments[2].as_str()).ok_or("no such node")?;
    let mut eps: Vec<Rational> = vec![];
    let mut values = vec![vec![]; family.masters.len()];
    let mut errors = vec![vec![]; family.masters.len()];
    for path in node["files"].as_array().ok_or("no files")? {
        let data = file(path)?;
        for e in data["config"]["eps"].as_array().ok_or("no eps")? {
            eps.push(fraction(e)?);
        }
        let stored: Vec<Index> = serde_json::from_value(data["masters"].clone())?;
        for (i, master) in family.masters.iter().enumerate() {
            let place = stored.iter().position(|m| m == master).ok_or("an integral has no value")?;
            for z in data["I"][place].as_array().ok_or("no values")? {
                let part = |x: &Value| -> Outcome<Float> {
                    Ok(Float::with_val(BITS, Float::parse_radix(x.as_str().ok_or("no text")?, 16)?))
                };
                values[i].push(Complex::with_val(BITS, (part(&z[0])?, part(&z[1])?)));
            }
            for x in data["report"]["relative_errors"][place].as_array().ok_or("no errors")? {
                let number = x.as_f64().or_else(|| x.as_str().and_then(|s| s.parse().ok()));
                errors[i].push(number.unwrap_or(0.0));
            }
        }
    }

    let source: Box<dyn CoefficientSource> = if let Some(replay) = replay {
        let path = replay["record"].as_str().ok_or("no path")?;
        let exchange = serde_json::from_value(replay["placement"].clone())?;
        Box::new(Replayed::new(numerators, &std::fs::read(path)?, exchange, &family.masters)?)
    } else {
        wanted.sort_unstable();
        wanted.dedup();
        let record = SystemSource::record(&system.system, &RecordOptions { words: wanted, ..Default::default() })?;
        println!(
            "{}: equations {} given, {} used; {} integrals of the numerators, {} open; {:.1} s",
            settings["name"], record.report().rows[0], record.report().rows[1], asked.len(), record.report().open.len(),
            begin.elapsed().as_secs_f64()
        );
        Box::new(Recorded {
            numerators,
            record,
            unknowns: asked.into_iter().collect(),
            sectors: family.sectors.clone(),
            masters: family.masters.clone(),
        })
    };
    let _ = placement;
    let coefficients = source.at(&event, &eps, 1, &RunContext::default()).map_err(|error| {
        // The equations do not reach an integral: say which one.
        let text = error.to_string();
        let open = text.split(|c: char| !c.is_ascii_digit()).filter_map(|n| n.parse::<u32>().ok());
        let open = open.flat_map(|n| numbers.iter().filter(move |x| *x.1 == n)).map(|x| x.0).collect::<Vec<_>>();
        format!("{text}: {open:?}, {} unknowns in the equations", system.unknowns.len())
    })?;
    println!("{}: numerators {:.1} s, coefficients {:.1} s", settings["name"], coefficients.seconds_numerators, coefficients.seconds_reduction);
    let [given, other] = if eps.len() < 14 { [3, 2] } else { [8, 9] };
    let (fit, test) = (Fit::new(&eps, given, BITS)?, Fit::new(&eps, other, BITS)?);
    let pi = Float::with_val(BITS, rug::float::Constant::Pi);
    let loops = Float::with_val(BITS, &pi * &pi) * 16u32;
    let unit = Float::with_val(BITS, Rational::from(&event.top_mass * &event.top_mass));
    let factor = Float::with_val(BITS, 2) / (Float::with_val(BITS, &loops * &loops) * unit);
    let mut out = vec![];
    for line in settings["lines"].as_array().ok_or("no lines")? {
        let mut sums = vec![Complex::new(BITS); eps.len()];
        let mut doubts = vec![0.0; eps.len()];
        for term in line["terms"].as_array().ok_or("no terms")? {
            let word = &coefficients.values[term[0].as_u64().ok_or("no number")? as usize];
            let f = Float::with_val(BITS, &factor * &fraction(&term[1])?);
            for (master, c) in word.iter().enumerate() {
                let Some(c) = c else { continue };
                for lane in 0..eps.len() {
                    let x = Float::with_val(BITS, &c[lane] * &f);
                    let z = Complex::with_val(BITS, &values[master][lane] * &x);
                    doubts[lane] += z.real().to_f64().hypot(z.imag().to_f64()) * (errors[master][lane] + 1e-35);
                    sums[lane] += z;
                }
            }
        }
        let (a, b) = (fit.apply(&sums), test.apply(&sums));
        let own = fit.errors(&doubts);
        let text = |x: &Float| x.to_string_radix(10, Some(40));
        let error = (0..a.len()).map(|k| {
            let d = Complex::with_val(BITS, &a[k] - &b[k]);
            format!("{:e}", own[k] + d.real().to_f64().hypot(d.imag().to_f64()))
        });
        out.push(json!({"graph": line["graph"], "power_of_n": line["power_of_n"], "born_order": line["born_order"],
            "values": a.iter().map(|z| [text(z.real()), text(z.imag())]).collect::<Vec<_>>(), "errors": error.collect::<Vec<_>>()}));
    }
    std::fs::write(&arguments[4], serde_json::to_vec(&out)?)?;
    Ok(())
}
