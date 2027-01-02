//! Integrals of charts at an event, for a comparison with stored blocks: `zeros_past DATA RECORDS CHANNEL START DIGITS
//! THREADS EVENT CHARTS`. One line of JSON for every chart: masters, eps, values (base 16), errors, reports.
use rug::Rational;
use twoloop_live::calculator::TransportCache;
use twoloop_live::integrals::Carry;
use twoloop_live::stored::Library;
use twoloop_live::{Event, RunContext};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let [data, records, channel, start, digits, threads, event, names] = &a[..] else { return Err("arguments".into()) };
    let library = Library::open_own(data.as_ref(), records.as_ref())?;
    let x = event.split(',').map(|x| x.parse::<Rational>()).collect::<Result<Vec<_>, _>>()?;
    let event = Event { invariants: x.try_into().expect("five"), top_mass: Rational::from(1) };
    let (context, cache) = (RunContext::default(), TransportCache::default());
    for name in names.split(',') {
        let chart = library.chart(channel, name)?;
        let ask = Carry { event: &event, node: start, beside: None, digits: digits.parse()?, check: true, threads: threads.parse()?, context: &context, cache: &cache };
        let text = match chart.carried(&ask) {
            Err(e) => serde_json::json!({"chart": name, "refused": e.to_string()}),
            Ok(found) => {
                let number = |z: &rug::Complex| [z.real().to_string_radix(16, None), z.imag().to_string_radix(16, None)];
                let values: Vec<Vec<_>> = found.values.iter().map(|m| m.iter().map(number).collect()).collect();
                let about = chart.description();
                serde_json::json!({"chart": name, "masters": about.masters, "eps": about.eps, "values": values, "errors": found.errors, "reports": found.reports})
            }
        };
        println!("{text}");
    }
    Ok(())
}
