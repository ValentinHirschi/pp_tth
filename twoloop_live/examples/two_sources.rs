//! Both sources of coefficients side by side: `two_sources FOLDER RECORD PLACEMENT THREADS x1 x2 x3 x4 x5`.
//! Exit code 1 if a coefficient differs by more than the stated errors.
use rug::{Float, Rational};
use std::io::Read;
use twoloop_live::coefficients::{CoefficientSource, Recorded};
use twoloop_live::numerators::Numerator;
use twoloop_live::replayed::Replayed;
use twoloop_live::{Chart, Event, RunContext};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a = std::env::args().skip(1).collect::<Vec<_>>();
    let [folder, record, placement, threads] = &a[..4] else { return Err("arguments".into()) };
    let chart = Chart::load(folder)?;
    let about = chart.description();
    let read = |name: &str| -> std::io::Result<Vec<u8>> {
        let mut out = vec![];
        flate2::read::GzDecoder::new(std::fs::File::open(format!("{folder}/{name}"))?).read_to_end(&mut out)?;
        Ok(out)
    };
    let numerators = || -> Result<Vec<Numerator>, Box<dyn std::error::Error>> {
        about.numerators.iter().map(|n| Ok(Numerator::from_bytes(&read(n)?)?)).collect()
    };
    let old = Recorded {
        numerators: numerators()?,
        record: rustflow::linear_source::SystemSource::from_bytes(&read("reduction.record.gz")?)?,
        unknowns: about.reduction_unknowns.iter().copied().collect(),
        sectors: about.sectors.clone(),
        masters: about.masters.clone(),
    };
    let placement = serde_json::from_value(serde_json::json!(placement))?;
    let new = Replayed::new(numerators()?, &std::fs::read(record)?, placement, &about.masters)?;
    let x = a[4..9].iter().map(|x| x.parse::<Rational>()).collect::<Result<Vec<_>, _>>()?;
    let event = Event::new(x.try_into().expect("five"), Rational::from(1))?;
    let eps = about.eps.iter().map(|e| e.parse()).collect::<Result<Vec<Rational>, _>>()?;
    let context = RunContext::default();
    let threads = threads.parse()?;
    let (b, needed) = new.at_with_report(&event, &eps, threads, &context)?;
    println!("replayed: numerators {:.2} s, rest {:.2} s, {needed:?}", b.seconds_numerators, b.seconds_reduction);
    let a = old.at(&event, &eps, threads, &context)?;
    println!("recorded: numerators {:.2} s, rest {:.2} s", a.seconds_numerators, a.seconds_reduction);
    let (mut worst, mut stated, mut bad, mut count, mut zeros) = (0.0f64, 0.0f64, 0, 0, 0);
    for n in 0..a.values.len() {
        let size = a.values[n].iter().flatten().flatten().map(|x| x.to_f64().abs()).fold(0.0, f64::max);
        for m in 0..about.masters.len() {
            let (Some(x), Some(y)) = (&a.values[n][m], &b.values[n][m]) else {
                zeros += 1;
                if a.values[n][m].is_some() != b.values[n][m].is_some() {
                    println!("numerator {n}, master {m}: zero in one source only");
                    bad += 1;
                }
                continue;
            };
            for (x, y) in x.iter().zip(y) {
                let d = Float::with_val(400, x - y).to_f64().abs();
                let error = x.to_f64().abs() * (a.relative_errors[n][m] + b.relative_errors[n][m]);
                worst = worst.max(d / size);
                stated = stated.max(error / size);
                count += 1;
                bad += (d > error) as usize;
            }
        }
    }
    println!("{count} numbers, {zeros} zero; largest difference {worst:.1e} of the largest coefficient, largest stated error {stated:.1e}, {bad} outside");
    std::process::exit((bad > 0) as i32)
}
