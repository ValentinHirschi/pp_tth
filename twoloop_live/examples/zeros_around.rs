//! Charts from neighbours of an event, for tests: `zeros_around DATA RECORDS CHANNEL START DIGITS THREADS EVENT DIRECTION STEPS CHARTS`,
//! EVENT `x1,..,x5` (not tested), CHARTS `a,b,..` or `*`; DIRECTION `-` calculates the charts at the event itself. One line of
//! JSON for every chart: name, lines (graph, power of N, loops, values, errors), cpu seconds, or the refusal.
use rug::Rational;
use twoloop_live::calculator::{Call, evaluate_each};
use twoloop_live::stored::Library;
use twoloop_live::{Chart, Event, Options, RunContext, zeros};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let [data, records, channel, start, digits, threads, event, direction, steps, names] = &a[..] else { return Err("arguments".into()) };
    let mut library = Library::open_own(data.as_ref(), records.as_ref())?;
    if std::env::var("ONE_SET").is_ok() {
        library.one_set(false)?;
    }
    let wanted = |n: &str| names == "*" || names.split(',').any(|x| x == n);
    let all: Vec<String> = library.names().filter(|(c, n)| c == channel && wanted(n)).map(|x| x.1.to_string()).collect();
    let charts = all.iter().map(|n| library.chart(channel, n)).collect::<Result<Vec<Chart>, _>>()?;
    let x = event.split(',').map(|x| x.parse::<Rational>()).collect::<Result<Vec<_>, _>>()?;
    let event = Event { invariants: x.try_into().expect("five"), top_mass: Rational::from(1) };
    let options = Options { start: (start != "-").then(|| start.clone()), integral_digits: digits.parse()?, threads: threads.parse()?, unguarded: true, accuracy: 1e9, log: true, ..Default::default() };
    let context = RunContext::default();
    let call = Call::new(&event, &options, &context)?;
    let found = if direction == "-" {
        evaluate_each(&charts, &event, &options, &context)?
    } else {
        let some: Vec<&Chart> = charts.iter().collect();
        // END: as if only the equations had the zero.
        let why = if std::env::var("END").is_ok() { "a zero of a denominator, at the end of the way" } else { "a word" };
        let why = format!("the event lies on a zero of a denominator of the equations (test: {why})");
        let refusals = vec![twoloop_live::Error::Unsupported(why); some.len()];
        zeros::along(&some, &refusals, &call, &options, direction.parse()?, steps.parse()?)?
    };
    for (name, found) in all.iter().zip(found) {
        let text = match found {
            Err(e) => serde_json::json!({"chart": name, "refused": e.to_string()}),
            Ok(e) => {
                let lines = e.lines.iter().map(|l| {
                    let values: Vec<[String; 2]> = l.values.iter().map(|z| [z.real().to_string_radix(10, Some(25)), z.imag().to_string_radix(10, Some(25))]).collect();
                    serde_json::json!({"name": l.name, "values": values, "errors": l.errors, "cut": l.cut})
                });
                serde_json::json!({"chart": name, "lines": lines.collect::<Vec<_>>(), "around": e.around, "cpu_seconds": e.cpu_seconds,
                    "transports": e.transports.iter().map(|t| (t.samples, t.cpu_seconds)).collect::<Vec<_>>()})
            }
        };
        println!("{text}");
    }
    Ok(())
}
