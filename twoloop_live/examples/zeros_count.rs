//! Which charts an event on a zero of a denominator refuses, without a transport:
//! `zeros_count DATA RECORDS CHANNEL EVENTS PART PARTS`. Every line of EVENTS is
//! `label x1 x2 x3 x4 x5 [chart,chart,..|*]`, every line of the result
//! `label chart kind detail seconds`; kind `end` (pole of the equations at the event; `+relation` behind a system if the functions
//! that are not carried cannot be found there from the others), `words`, `digits`,
//! `own` (another order of the elimination was needed and serves), `good`.
use rug::{Complex, Rational};
use std::collections::HashMap;
use std::time::Instant;
use rustflow::collocation::{ConnectionSource, ExactPoint, LaneBoundary, LaneSet};
use rustflow::linear_source::SystemSource;
use symbolica::symbol;
use twoloop_data::{charts::Charts, compared::Data, place};
use twoloop_live::replayed::Replayed;
use twoloop_live::stored::Library;
use twoloop_live::{Event, RunContext};

type Anything<T> = Result<T, Box<dyn std::error::Error>>;

fn record(folder: &str, system: &str) -> Anything<SystemSource> {
    for file in std::fs::read_dir(folder)? {
        let path = file?.path();
        let name = path.file_name().unwrap().to_string_lossy().into_owned();
        let Some(rest) = name.strip_prefix(&format!("{system}-")) else { continue };
        if rest.len() != 16 + ".record.zst".len() {
            continue;
        }
        let bytes = place::read(&path)?;
        let rest = &bytes[64..];
        let end = rest.iter().position(|b| *b == b'\n').ok_or("no line")?;
        return Ok(SystemSource::from_bytes(&rest[end + 1..])?);
    }
    Err(format!("no record of {system}").into())
}

fn main() -> Anything<()> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let [data, records, channel, events, part, parts] = &a[..] else { return Err("arguments".into()) };
    let (part, parts): (usize, usize) = (part.parse()?, parts.parse()?);
    // ALL: the coefficients also where the equations have a pole; ENDS: no coefficients.
    let (all, ends_only) = (std::env::var("ALL").is_ok(), std::env::var("ENDS").is_ok());
    let library = Library::open_own(data.as_ref(), records.as_ref())?;
    let list = Charts::open(&Data::own(data.as_ref()))?;
    let context = RunContext::default();
    let names = [symbol!("pp_tth::s12"), symbol!("pp_tth::t13"), symbol!("pp_tth::t14"), symbol!("pp_tth::t23"), symbol!("pp_tth::t24")];
    let mut lines = vec![];
    for line in std::fs::read_to_string(events)?.lines() {
        let w: Vec<&str> = line.split_whitespace().collect();
        let x: Vec<Rational> = w[1..6].iter().map(|x| x.parse()).collect::<Result<_, _>>()?;
        let event = Event { invariants: x.try_into().unwrap(), top_mass: Rational::from(1) };
        lines.push((w[0].to_string(), event, w.get(6).unwrap_or(&"*").to_string()));
    }
    let mut systems: HashMap<String, Option<SystemSource>> = HashMap::new();
    let mut ends: HashMap<(String, usize, usize), Option<&str>> = HashMap::new();
    for (i, chart) in list.charts.iter().filter(|c| c.channel == *channel).enumerate() {
        if i % parts != part {
            continue;
        }
        let wanted = |l: &str| l == "*" || l.split(',').any(|n| n == chart.name);
        if !lines.iter().any(|l| wanted(&l.2)) {
            continue;
        }
        let eps: Vec<Rational> = list.eps[&chart.eps[0]].iter().map(|x| x.parse()).collect::<Result<_, _>>()?;
        let mut source: Option<Option<Replayed>> = None;
        for (number, (label, event, which)) in lines.iter().enumerate() {
            if !wanted(which) {
                continue;
            }
            let begin = Instant::now();
            let mut poles = vec![];
            for way in &chart.ways {
                let key = (way.system.clone(), way.placement as usize, number);
                let system = systems.entry(way.system.clone()).or_insert_with(|| record(records, &way.system).inspect_err(|e| eprintln!("{e}")).ok());
                let Some(system) = system else { poles.push(format!("{}:no-record", way.system)); continue };
                let pole = *ends.entry(key).or_insert_with(|| {
                    let x = way.placement.order().map(|i| event.invariants[i].clone());
                    let at = ExactPoint::real(names.into_iter().zip(x));
                    match system.control(&at, &eps[0]) {
                        Ok(()) => None,
                        Err(e) => {
                            if !e.to_string().contains("vanishes at the point") {
                                eprintln!("{label} {} {e}", way.system);
                            }
                            let number = system.functions().len();
                            let lanes = LaneSet { parameter: symbol!("pp_tth::eps"), values: vec![eps[0].clone()] };
                            let nothing = LaneBoundary { identity: system.identity().into(), point: at, lanes, values: vec![vec![Complex::new(300); number]], errors: vec![vec![0.0; number]] };
                            Some(if system.all_values(&nothing).is_err() { "+relation" } else { "" })
                        }
                    }
                });
                if let Some(relation) = pole {
                    poles.push(format!("{}/{}{relation}", way.system, way.placement.name()));
                }
            }
            let first = begin.elapsed().as_secs_f64();
            if !poles.is_empty() {
                println!("{label} {} end {} {first:.2}", chart.name, poles.join(","));
                if !all {
                    continue;
                }
            }
            if ends_only {
                continue;
            }
            let source = source.get_or_insert_with(|| library.replayed(channel, &chart.name).expect("data"));
            let Some(source) = source else { println!("{label} {} no-record - 0", chart.name); continue };
            let begin = Instant::now();
            let (kind, detail) = match source.at_with_report(event, &eps, 1, &context) {
                Ok((_, needed)) => (if needed.own_record { "own" } else { "good" }, format!("{}", needed.doubles)),
                Err(e) => {
                    let e = e.to_string();
                    let kind = if e.contains("too many digits") { "digits" } else if e.contains("zero of a denominator") { "words" } else { "other" };
                    (kind, e.rsplit('(').next().unwrap_or("").replace(' ', "_"))
                }
            };
            println!("{label} {} {kind} {detail} {first:.2}+{:.2}", chart.name, begin.elapsed().as_secs_f64());
        }
    }
    Ok(())
}
