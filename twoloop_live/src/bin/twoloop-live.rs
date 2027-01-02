//! `twoloop-live < request.json`: charts at an event. The request:
//!
//! ```json
//! {"charts": ["data/charts/NAME"], "momenta": [[E, px, py, pz], ...],
//!  "top_mass": 173.3, "higgs_mass": 125, "threads": 1, "second_start": "D05"}
//! ```
//!
//! `"invariants": ["12", "-147/50", ...]` in units of the top mass squared can stand in
//! place of the momenta. The answer is JSON; a refusal is a line on standard error and exit
//! code 3.
use rug::Rational;
use serde::Deserialize;
use serde_json::{Value, json};
use twoloop_live::loops::Factors;
use twoloop_live::known::{Known, known};
use twoloop_live::{Channel, Chart, Error, Event, Options, Result, RunContext, calculator, sum};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Request {
    #[serde(default)]
    charts: Vec<String>,
    /// Folders of `factor_live`, all of one channel: products and insertions.
    #[serde(default)]
    factors: Vec<String>,
    /// The channel of the parts that need no chart: squared one loop, `n_l^2` and, for the
    /// quarks, `n_l`. They are renormalised and stand apart in the answer.
    known: Option<Channel>,
    #[serde(default = "five")]
    light_flavours: u32,
    momenta: Option<[[f64; 4]; 5]>,
    invariants: Option<[String; 5]>,
    #[serde(default = "top_mass")]
    top_mass: f64,
    #[serde(default = "higgs_mass")]
    higgs_mass: f64,
    #[serde(default = "one")]
    threads: usize,
    integral_digits: Option<u32>,
    start: Option<String>,
    second_start: Option<String>,
    /// For tests of the program only: no test of poles close to the way.
    #[serde(default)]
    unguarded: bool,
    accuracy: Option<f64>,
}

fn top_mass() -> f64 {
    173.3
}

fn higgs_mass() -> f64 {
    125.0
}

fn five() -> u32 {
    5
}

fn one() -> usize {
    1
}

fn series(values: &[rug::Complex], errors: &[f64]) -> Value {
    let order = |(k, (z, e)): (usize, (&rug::Complex, &f64))| {
        json!({"eps": k as i32 - 4, "re": z.real().to_f64(), "im": z.imag().to_f64(), "abs_error": e})
    };
    values.iter().zip(errors).enumerate().map(order).collect()
}

fn run() -> Result<Value> {
    let request: Request = serde_json::from_reader(std::io::stdin().lock())
        .map_err(|e| Error::Unsupported(format!("request: {e}")))?;
    let event = match (&request.momenta, &request.invariants) {
        (Some(momenta), None) => Event::from_momenta(momenta, request.top_mass, request.higgs_mass)?,
        (None, Some(text)) => {
            let fraction = |x: &String| -> Result<Rational> {
                x.parse().map_err(|_| Error::Kinematics(format!("{x:?} is not a fraction")))
            };
            let [a, b, c, d, e] = [0, 1, 2, 3, 4].map(|i| fraction(&text[i]));
            let top = Rational::from_f64(request.top_mass);
            let top = top.ok_or_else(|| Error::Kinematics("the top mass is not finite".into()))?;
            Event::new([a?, b?, c?, d?, e?], top)?
        }
        _ => return Err(Error::Kinematics("give either momenta or invariants".into())),
    };
    let options = Options {
        threads: request.threads,
        start: request.start,
        second_start: request.second_start,
        unguarded: request.unguarded,
        accuracy: request.accuracy.unwrap_or(Options::default().accuracy),
        integral_digits: request.integral_digits.unwrap_or(Options::default().integral_digits),
    };
    let begin = std::time::Instant::now();
    let charts = request.charts.iter().map(Chart::load).collect::<Result<Vec<_>>>()?;
    let load = begin.elapsed().as_secs_f64();
    let context = RunContext::default();
    let mut evaluations = calculator::evaluate(&charts, &event, &options, &context)?;
    if !request.factors.is_empty() {
        let factors = Factors::load(&request.factors)?;
        evaluations.push(factors.evaluate(&event, options.threads, options.accuracy, &context)?);
    }
    let mut apart = Vec::new();
    if let Some(channel) = request.known {
        let light = (channel == Channel::Quarks).then_some((Known::QuarkLight, "n_l"));
        for (part, name) in [(Known::OneLoopSquared, "one_loop_squared"), (Known::LightSquared, "n_l^2")].into_iter().chain(light) {
            let begin = std::time::Instant::now();
            let sums = known(part, channel, &event, request.light_flavours, 10)?;
            let sums = sums.iter().map(|s| json!({"name": s.name, "first_power_of_eps": s.first, "values": s.values, "abs_errors": s.errors}));
            let sums = sums.collect::<Vec<_>>();
            apart.push(json!({"part": name, "sums": sums, "seconds": begin.elapsed().as_secs_f64()}));
        }
    }
    let charts = evaluations.iter().map(|e| {
        let lines = e.lines.iter().map(|l| {
            json!({"line": l.name, "series": series(&l.values, &l.errors),
                   "second_start_difference": l.second_start_difference})
        });
        json!({"chart": e.chart, "channel": e.channel, "guarded": e.guarded, "lines": lines.collect::<Vec<_>>(),
               "transports": e.transports, "seconds": {"numerators": e.seconds_numerators,
               "coefficients": e.seconds_coefficients, "total": e.seconds_total}})
    });
    let charts = charts.collect::<Vec<_>>();
    let sums = sum::by_part(&evaluations);
    let sums = sums.iter().map(|(part, s)| {
        json!({"part": part, "lines": s.lines,
               "series": series(&s.values, &s.errors)})
    });
    Ok(json!({
        "invariants": event.invariants.iter().map(|x| x.to_string()).collect::<Vec<_>>(),
        "meaning": "bare Born projections of single graphs, 2 conj(M0) M2 summed over spins and colours, (alpha_s/(4 pi))^2 and couplings taken out, in GeV^-2; poles of a part do not cancel",
        "load_seconds": load, "charts": charts, "sums": sums.collect::<Vec<_>>(),
        "renormalised_parts": apart,
    }))
}

fn main() {
    match run() {
        Ok(answer) => println!("{answer:#}"),
        Err(error) => {
            eprintln!("twoloop-live: {error}");
            std::process::exit(3);
        }
    }
}
