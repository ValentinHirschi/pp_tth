//! `data-charts RECORDS START s12 t13 t14 t23 t24 CHANNEL/CHART...`: charts from the data
//! folder (`$PP_TTH_DATA_DIR`) at one event, as JSON, one line for each chart. RECORDS is a
//! folder for the recorded eliminations. For tests: poles close to the way are not tested.
use rug::Rational;
use serde_json::json;
use std::time::Instant;
use twoloop_live::calculator::TransportCache;
use twoloop_live::stored::Library;
use twoloop_live::{Error, Event, Options, Result, RunContext};

fn run() -> Result<()> {
    let words: Vec<String> = std::env::args().skip(1).collect();
    let [records, start, a, b, c, d, e, charts @ ..] = &words[..] else {
        return Err(Error::Unsupported("usage: data-charts RECORDS START s12 t13 t14 t23 t24 CHANNEL/CHART...".into()));
    };
    let fraction = |x: &String| x.parse::<Rational>().map_err(|_| Error::Kinematics(format!("{x:?} is no fraction")));
    let top = Rational::from_f64(173.3).expect("finite");
    let event = Event::new([fraction(a)?, fraction(b)?, fraction(c)?, fraction(d)?, fraction(e)?], top)?;
    let begin = Instant::now();
    let library = Library::open(&twoloop_data::place::directory(None)?, records.as_ref())?;
    eprintln!("library of {} charts open after {:.2} s", library.names().count(), begin.elapsed().as_secs_f64());
    let options = Options { start: Some(start.clone()), unguarded: true, ..Default::default() };
    let cache = TransportCache::default();
    for chart in charts {
        let begin = Instant::now();
        let (channel, name) = chart.split_once('/').ok_or_else(|| Error::Unsupported(format!("{chart}: CHANNEL/CHART")))?;
        let found = library.chart(channel, name).and_then(|c| {
            let ready = begin.elapsed().as_secs_f64();
            Ok((ready, c.evaluate_with(&event, &options, &RunContext::default(), &cache)?))
        });
        let (ready, found) = match found {
            Ok(found) => found,
            Err(error) => {
                println!("{}", json!({"chart": chart, "refused": error.to_string()}));
                continue;
            }
        };
        let lines = found.lines.iter().map(|l| {
            let orders = l.values.iter().zip(&l.errors);
            let orders = orders.map(|(z, e)| json!([z.real().to_string_radix(10, Some(25)), z.imag().to_string_radix(10, Some(25)), e]));
            json!({"line": l.name, "orders": orders.collect::<Vec<_>>()})
        });
        println!("{}", json!({
            "chart": chart, "lines": lines.collect::<Vec<_>>(), "guarded": found.guarded,
            "transports": found.transports, "seconds_to_load": ready, "seconds": found.seconds_total,
        }));
    }
    eprintln!("{} transports", cache.len());
    Ok(())
}

fn main() {
    if let Err(error) = run() {
        eprintln!("data-charts: {error}");
        std::process::exit(1);
    }
}
