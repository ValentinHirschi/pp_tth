//! A chart with its coefficients from a replay file: `replayed_chart FOLDER RECORD|- START SECOND
//! x1 x2 x3 x4 x5`. With `-` the coefficients come from the chart folder. The replay file has to
//! be made for the momenta of the chart. Prints `eps^-4 .. eps^0` of every line.
use rug::Rational;
use std::io::Read;
use twoloop_live::numerators::Numerator;
use twoloop_live::replayed::Replayed;
use twoloop_live::{Chart, Event, Options, Placement, RunContext};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a = std::env::args().skip(1).collect::<Vec<_>>();
    let [folder, record, start, second] = &a[..4] else { return Err("arguments".into()) };
    let mut chart = Chart::load(folder)?;
    if record != "-" {
        let about = chart.description().clone();
        let mut numerators = vec![];
        for name in &about.numerators {
            let mut bytes = vec![];
            flate2::read::GzDecoder::new(std::fs::File::open(format!("{folder}/{name}"))?).read_to_end(&mut bytes)?;
            numerators.push(Numerator::from_bytes(&bytes)?);
        }
        let source = Replayed::new(numerators, &std::fs::read(record)?, Placement::Identity, &about.masters)?;
        chart = chart.with_coefficients(Box::new(source));
    }
    let x = a[4..9].iter().map(|x| x.parse::<Rational>()).collect::<Result<Vec<_>, _>>()?;
    let event = Event::new(x.try_into().expect("five"), Rational::from((1733, 10)))?;
    let options = Options { start: Some(start.clone()), second_start: Some(second.clone()), accuracy: 1e-3, ..Default::default() };
    let out = chart.evaluate(&event, &options, &RunContext::default())?;
    for line in &out.lines {
        let values = line.values.iter().zip(&line.errors).map(|(z, e)| format!("{:.16e} {:.16e} ({e:.0e})", z.real().to_f64(), z.imag().to_f64()));
        println!("{} N^{}: {}", line.name.graph, line.name.power_of_n, values.collect::<Vec<_>>().join(" | "));
    }
    println!("coefficients {:.1} s", out.seconds_coefficients);
    Ok(())
}
