//! `twoloop-live < request.json`: charts at an event. The request:
//!
//! ```json
//! {"charts": ["data/charts/NAME"], "momenta": [[E, px, py, pz], ...],
//!  "top_mass": 173.3, "higgs_mass": 125, "threads": 1, "second_start": "D05"}
//! ```
//!
//! `"charts"` are folders, or, with `"records": "FOLDER"` for the eliminations that are made on
//! the way, charts of the data folder by channel and name: `"qqbar/NAME"`. `"qqbar"` alone
//! stands for all charts of the channel that have a line without closed loops, `"qqbar/*"` for all
//! charts of this folder. Charts of the channel that are not taken (also those of `qqbar-top` or
//! `gg-light`) are listed in the answer as `"left_out"`. The data folder is `"data"`, or else the
//! usual place.
//!
//! `"invariants": ["12", "-147/50", ...]` in units of the top mass squared can stand in
//! place of the momenta. The answer is JSON; a refusal is a line on standard error and exit
//! code 3.
use rug::Rational;
use serde::Deserialize;
use serde_json::{Value, json};
use twoloop_live::known::{Known, known};
use twoloop_live::loops::Factors;
use twoloop_live::stored::Library;
use twoloop_live::{Channel, Chart, Error, Event, Options, Result, RunContext, calculator, poles, sum};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Request {
    #[serde(default)]
    charts: Vec<String>,
    data: Option<String>,
    records: Option<String>,
    /// GiB, for the jobs side by side.
    memory: Option<u64>,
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
    /// Compare the poles of the sums with the prediction, and give the finite remainders; only a
    /// complete part can pass.
    #[serde(default)]
    poles: bool,
    accuracy: Option<f64>,
    /// For tests: a refusal ends one chart only, and the sums lack it.
    #[serde(default)]
    keep_going: bool,
    /// Errors of the stored integrals carried in full.
    #[serde(default)]
    check: bool,
    /// Eight values of eps for every chart of the data folder and not sixteen: `smaller` or
    /// `larger` ones where the data have both.
    one_set: Option<OneSet>,
    /// A line on standard error after every job.
    #[serde(default)]
    log: bool,
    /// Only list the jobs with their expected time and memory.
    #[serde(default)]
    plan: bool,
}

#[derive(Deserialize, Clone, Copy, PartialEq)]
#[serde(rename_all = "lowercase")]
enum OneSet {
    Smaller,
    Larger,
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

/// The charts, and the names of those of the same channels that were not asked for.
/// CPU seconds of the program so far and the largest memory in GiB, as Linux tells them.
fn used() -> (f64, f64) {
    let read = |name: &str| std::fs::read_to_string(format!("/proc/self/{name}")).unwrap_or_default();
    let stat = read("stat");
    // User and system time in hundredths of a second, after the name in brackets.
    let ticks = stat.rsplit(')').next().unwrap_or_default().split_whitespace().skip(11).take(2);
    let cpu = ticks.filter_map(|x| x.parse::<f64>().ok()).sum::<f64>() / 100.0;
    let status = read("status");
    let peak = status.lines().find_map(|l| l.strip_prefix("VmHWM:")?.split_whitespace().next()?.parse::<f64>().ok());
    (cpu, peak.unwrap_or(0.0) / 1048576.0)
}

/// CPU seconds by step. The transports and charts are measured by thread, all others as a
/// difference of the whole program.
fn steps(evaluations: &[twoloop_live::chart::Evaluation], [load, work, factors, known]: [f64; 4]) -> Value {
    let mut seen = std::collections::HashSet::new();
    let transports = evaluations.iter().flat_map(|e| &e.transports);
    // Charts share transports.
    let transports = transports.filter(|t| seen.insert((t.start.clone(), t.cpu_seconds.to_bits())));
    let (count, transports) = transports.fold((0, 0.0), |(n, s), t| (n + 1, s + t.cpu_seconds));
    let charts = evaluations.iter().filter(|e| !e.chart.ends_with("-factors")).map(|e| e.cpu_seconds).sum::<f64>();
    json!({"load": load, "transports": transports, "different_transports": count, "charts": charts,
           "not_assigned": work - transports - charts, "factors": factors, "known": known})
}

fn charts(request: &Request) -> Result<(Vec<Chart>, Vec<String>)> {
    let Some(records) = &request.records else {
        return Ok((request.charts.iter().map(Chart::load).collect::<Result<_>>()?, vec![]));
    };
    let place = twoloop_data::place::directory(request.data.as_ref().map(|d| d.as_ref()))?;
    let mut library = Library::open(&place, records.as_ref())?;
    if let Some(set) = request.one_set {
        library.one_set(set == OneSet::Larger)?;
    }
    let library = library;
    let mut names: Vec<(String, String)> = vec![];
    for asked in &request.charts {
        match asked.split_once('/') {
            Some((channel, "*")) => {
                names.extend(library.names().filter(|n| n.0 == channel).map(|(c, n)| (c.to_string(), n.to_string())));
            }
            Some((channel, name)) => names.push((channel.into(), name.into())),
            None => {
                for (channel, name) in library.names().filter(|n| n.0 == asked) {
                    let chart = library.entry(channel, name)?;
                    if chart.lines.iter().any(|l| l.heavy_loops == 0 && l.light_loops == 0) {
                        names.push((channel.into(), name.into()));
                    }
                }
            }
        }
    }
    if names.is_empty() {
        return Err(Error::Unsupported("no chart of this name".into()));
    }
    names.sort();
    names.dedup();
    let whole = |channel: &str| channel.split('-').next().unwrap_or_default().to_string();
    let left_out = library.names().filter(|(channel, name)| {
        names.iter().any(|n| whole(&n.0) == whole(channel)) && !names.iter().any(|n| n.0 == *channel && n.1 == *name)
    });
    let left_out = left_out.map(|(channel, name)| format!("{channel}/{name}")).collect();
    // Side by side: a few charts need an elimination here.
    let next = std::sync::atomic::AtomicUsize::new(0);
    let made: Vec<std::sync::OnceLock<Result<Chart>>> = names.iter().map(|_| Default::default()).collect();
    std::thread::scope(|scope| {
        for _ in 0..request.threads.clamp(1, names.len()) {
            scope.spawn(|| {
                loop {
                    let place = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    let Some((channel, name)) = names.get(place) else { return };
                    let _ = made[place].set(library.chart(channel, name));
                }
            });
        }
    });
    let charts = made.into_iter().map(|c| c.into_inner().unwrap_or_else(|| Err(Error::Internal("a chart was not read".into())))).collect::<Result<_>>()?;
    Ok((charts, left_out))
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
        start: request.start.clone(),
        second_start: request.second_start.clone(),
        unguarded: request.unguarded,
        check: request.check,
        accuracy: request.accuracy.unwrap_or(Options::default().accuracy),
        integral_digits: request.integral_digits.unwrap_or(Options::default().integral_digits),
        memory: request.memory.map_or(Options::default().memory, |m| m << 30),
        log: request.log,
    };
    let begin = std::time::Instant::now();
    let (charts, left_out) = charts(&request)?;
    let load = begin.elapsed().as_secs_f64();
    if request.plan {
        return Ok(json!({"load_seconds": load, "jobs": calculator::plan(&charts, &event, &options)?}));
    }
    let loaded = used().0;
    let context = RunContext::default();
    let mut refused = vec![];
    let mut evaluations = vec![];
    if request.keep_going {
        for (chart, found) in charts.iter().zip(calculator::evaluate_each(&charts, &event, &options, &context)?) {
            match found {
                Ok(found) => evaluations.push(found),
                Err(error) => refused.push(json!({"chart": chart.description().name, "why": error.to_string()})),
            }
        }
    } else {
        evaluations = calculator::evaluate(&charts, &event, &options, &context)?;
    }
    let worked = used().0;
    if !request.factors.is_empty() {
        let factors = Factors::load(&request.factors)?;
        evaluations.push(factors.evaluate(&event, options.threads, options.accuracy, &context)?);
    }
    if !request.keep_going {
        sum::judge(&evaluations, options.accuracy)?;
    }
    let multiplied = used().0;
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
    let steps = steps(&evaluations, [loaded, worked - loaded, multiplied - worked, used().0 - multiplied]);
    let charts = evaluations.iter().map(|e| {
        let lines = e.lines.iter().map(|l| {
            json!({"line": l.name, "series": series(&l.values, &l.errors),
                   "second_start_difference": l.second_start_difference})
        });
        json!({"chart": e.chart, "channel": e.channel, "guarded": e.guarded, "lines": lines.collect::<Vec<_>>(),
               "transports": e.transports, "seconds": {"numerators": e.seconds_numerators,
               "coefficients": e.seconds_coefficients, "total": e.seconds_total, "cpu": e.cpu_seconds}})
    });
    let charts = charts.collect::<Vec<_>>();
    let sums = sum::by_part(&evaluations);
    let sums = sums.iter().map(|(part, s)| {
        json!({"part": part, "lines": s.lines,
               "series": series(&s.values, &s.errors)})
    });
    let (mut poles, mut finite) = (vec![], vec![]);
    for channel in [Channel::Gluons, Channel::Quarks] {
        if request.poles && evaluations.iter().any(|e| e.channel == channel) {
            let found = poles::compare(channel, &event, &evaluations)?;
            let good = found.iter().all(|p| p.agrees());
            poles.push(json!({"channel": channel, "agree": good, "poles": found}));
            // A sum that lacks a power of N has no remainder; the lines are still good.
            finite.push(match poles::finite(channel, &event, &evaluations) {
                Ok(found) => {
                    let mut parts = std::collections::BTreeMap::<u8, [f64; 2]>::new();
                    let rows = found.0.iter().map(|(row, v)| {
                        let (v, factor) = (v[4], 3f64.powi(row.power_of_n));
                        let part = parts.entry(row.n_l).or_default();
                        part[0] += factor * v.re;
                        part[1] += factor * v.error;
                        json!({"light_loops": row.n_l, "heavy_loops": row.n_h, "power_of_n": row.power_of_n, "born_order": row.born_order, "re": v.re, "im": v.im, "abs_error": v.error})
                    });
                    let rows = rows.collect::<Vec<_>>();
                    let parts = parts.iter().map(|(n, [re, error])| json!({"power_of_n_l": n, "re": re, "abs_error": error}));
                    json!({"channel": channel, "at_three_colours": parts.collect::<Vec<_>>(), "rows": rows})
                }
                Err(error) => json!({"channel": channel, "refused": error.to_string()}),
            });
        }
    }
    let (cpu, peak) = used();
    Ok(json!({
        "cost": {"cpu_seconds": cpu, "elapsed_seconds": begin.elapsed().as_secs_f64(), "peak_gib": peak, "threads": options.threads, "cpu_by_step": steps},
        "refused": refused, "left_out": left_out, "poles": poles, "finite_remainders": finite, "invariants": event.invariants.iter().map(|x| x.to_string()).collect::<Vec<_>>(),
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
