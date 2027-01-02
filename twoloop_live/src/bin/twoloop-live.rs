//! `twoloop-live < request.json`: charts at an event. The request:
//!
//! ```json
//! {"charts": ["data/charts/NAME"], "momenta": [[E, px, py, pz], ...],
//!  "top_mass": 173.3, "higgs_mass": 125, "threads": 1, "second_start": "D05"}
//! ```
//!
//! `"charts"` are folders, or, with `"records": "FOLDER"` for the eliminations that are made on
//! the way, charts of the data folder by channel and name: `"qqbar/NAME"`. `"qqbar"` or
//! `"gg"` alone is the whole channel: all charts, products of loops, squares of one loop, closed
//! top and light loops, and the test of the poles. Parts:
//! `"qqbar/*"` for all charts, `"qqbar/no-closed-loops"` for those that have a line without closed
//! loops. Charts of the channel that are not taken are listed in the answer as `"left_out"`. The data folder is `"data"`, or else the
//! usual place.
//!
//! `"invariants": ["12", "-147/50", ...]` in units of the top mass squared can stand in
//! place of the momenta. Every file of the data folder is compared with the index of the
//! installation before its use; `"own_data": true` is for folders with own files. What each word of the answer means stands in `FORMAT-ANSWER.md`. The answer is JSON; a refusal is a line on standard error and exit
//! code 3. If a chart is refused, a channel misses the accuracy or the poles are wrong, the answer comes with exit code 4,
//! and `"not_met"` says what cannot be used.
use rug::Rational;
use serde::Deserialize;
use serde_json::{Value, json};
use twoloop_live::known::{Known, KnownSum, known};
use twoloop_live::loops::Factors;
use twoloop_live::paths::Paths;
use twoloop_live::stored::Library;
use twoloop_data::compared::Version;
use twoloop_live::whole::{Ask, used};
use twoloop_live::{Channel, Chart, Error, Event, Options, Result, RunContext, calculator, poles, sum, version, whole};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Request {
    #[serde(default)]
    charts: Vec<String>,
    data: Option<String>,
    records: Option<String>,
    /// The data folder holds files of the user: they are not compared with the index of the
    /// installation, and the answer says so.
    #[serde(default)]
    own_data: bool,
    /// GiB, for the jobs side by side.
    memory: Option<u64>,
    /// A folder for finished transports: a repeated call takes what is there.
    save: Option<String>,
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
    /// For tests: give an answer also over a way that is known to be bad.
    #[serde(default)]
    unguarded: bool,
    /// Refuse an answer over ways that were not tested for singular points.
    #[serde(default)]
    require_guarded: bool,
    /// Compare the poles of the sums with the prediction, and give the finite remainders; only a
    /// complete part can pass.
    #[serde(default)]
    poles: bool,
    accuracy: Option<f64>,
    /// Without effect and for old requests: a refused chart never stops the others.
    #[serde(default, rename = "keep_going")]
    _keep_going: bool,
    /// Errors of the stored integrals carried in full.
    #[serde(default)]
    check: bool,
    /// All values of eps that the data have, for every chart from the start. Without it every
    /// chart has one set of eight.
    #[serde(default)]
    all_sets: bool,
    /// `auto`, the usual way: charts whose error is too large for the sum take their other values
    /// of eps as well. `never`: they keep their error.
    second_set: Option<SecondSet>,
    /// For tests: one set of eight values and no other, the `smaller` or the `larger` ones where
    /// the data have both.
    one_set: Option<OneSet>,
    /// A line on standard error after every job.
    #[serde(default)]
    log: bool,
    /// Writes the values of every line at the values of eps into the answer, with 60 digits.
    #[serde(default)]
    points: bool,
    /// Only list the jobs with their expected time and memory.
    #[serde(default)]
    plan: bool,
}

#[derive(Deserialize, Clone, Copy, PartialEq)]
#[serde(rename_all = "lowercase")]
enum SecondSet {
    Never,
    Auto,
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

/// CPU seconds of the transports and charts, measured by thread.
fn steps(evaluations: &[twoloop_live::chart::Evaluation]) -> Value {
    let mut seen = std::collections::HashSet::new();
    let transports = evaluations.iter().flat_map(|e| &e.transports).filter(|t| !t.saved);
    // Charts share transports.
    let transports = transports.filter(|t| seen.insert((t.start.clone(), t.cpu_seconds.to_bits())));
    let (count, transports) = transports.fold((0, 0.0), |(n, s), t| (n + 1, s + t.cpu_seconds));
    let charts = evaluations.iter().filter(|e| !e.chart.ends_with("-factors")).map(|e| e.cpu_seconds).sum::<f64>();
    json!({"transports": transports, "different_transports": count, "charts": charts})
}

/// What a request asks for.
#[derive(Default)]
struct Asked {
    charts: Vec<Chart>,
    /// Channels of which everything was asked; their charts are not in `charts`.
    whole: Vec<Channel>,
    /// For the whole channels.
    library: Option<Library>,
    /// Charts of the same channels that were not asked for.
    left_out: Vec<String>,
    /// `None`: no data folder was used.
    data: Option<Version>,
    /// Names and digests of the stored points.
    nodes: Vec<(String, String)>,
    /// The data with all values of eps, if the charts have a part of them.
    fuller: Option<Library>,
}

/// What the answer says about the data.
fn about_data(asked: Option<Version>, request: &Request) -> Value {
    let Some(mut version) = asked else {
        return json!({"compared": false, "statement": "data not compared with the index: folders of the request, no data folder"});
    };
    if version.compared && !request.factors.is_empty() {
        version.compared = false;
        version.statement = "data not compared with the index: \"factors\" are folders of the request";
    }
    json!(version)
}

fn asked(request: &Request) -> Result<Asked> {
    if request.charts.is_empty() && request.factors.is_empty() && request.known.is_none() {
        return Err(Error::Unsupported("nothing was asked for: \"charts\" is empty".into()));
    }
    let Some(records) = &request.records else {
        return Ok(Asked { charts: request.charts.iter().map(Chart::load).collect::<Result<_>>()?, ..Default::default() });
    };
    let place = twoloop_data::place::directory(request.data.as_ref().map(|d| d.as_ref()))?;
    let mut library = if request.own_data { Library::open_own(&place, records.as_ref())? } else { Library::open(&place, records.as_ref())? };
    if [request.all_sets, request.one_set.is_some(), request.second_set == Some(SecondSet::Auto)].into_iter().filter(|x| *x).count() > 1 {
        return Err(Error::Unsupported("\"all_sets\", \"one_set\" and \"second_set\": \"auto\" exclude each other".into()));
    }
    let second = !request.all_sets && request.one_set.is_none() && request.second_set != Some(SecondSet::Never);
    let fuller = second.then(|| library.clone());
    if !request.all_sets {
        library.one_set(request.one_set == Some(OneSet::Larger))?;
    }
    let library = library;
    let mut names: Vec<(String, String)> = vec![];
    let mut whole = vec![];
    for asked in &request.charts {
        let (channel, name) = asked.split_once('/').unwrap_or((asked, "everything"));
        let all = library.names().filter(|n| n.0 == channel);
        let before = names.len();
        match name {
            "everything" | "*" => names.extend(all.map(|(c, n)| (c.to_string(), n.to_string()))),
            "no-closed-loops" => {
                for (channel, name) in all {
                    if library.entry(channel, name)?.lines.iter().any(|l| l.heavy_loops == 0 && l.light_loops == 0) {
                        names.push((channel.into(), name.into()));
                    }
                }
            }
            _ => names.push((channel.into(), name.into())),
        }
        if names.len() == before {
            return Err(Error::Unsupported(format!("no chart {asked:?}")));
        }
        if name == "everything" {
            whole.push(if channel == "gg" { Channel::Gluons } else { Channel::Quarks });
        }
    }
    if !whole.is_empty() && (!request.factors.is_empty() || request.known.is_some()) {
        return Err(Error::Unsupported("a channel by its name alone is the whole channel: no \"factors\" and no \"known\" beside it".into()));
    }
    names.sort();
    names.dedup();
    whole.sort();
    whole.dedup();
    let left_out = library.names().filter(|(channel, name)| {
        names.iter().any(|n| n.0 == *channel) && !names.iter().any(|n| n.0 == *channel && n.1 == *name)
    });
    let left_out = left_out.map(|(channel, name)| format!("{channel}/{name}")).collect();
    // Those of the whole channels are read with them, and here only for a plan.
    names.retain(|n| request.plan || !whole.iter().any(|c| n.0 == c.name()));
    if !names.is_empty() {
        library.check_nodes()?;
    }
    let charts = whole::load(&library, &names, request.threads)?;
    Ok(Asked {
        data: Some(library.version().clone()),
        nodes: library.node_digests().map(|(name, digest)| (name.to_owned(), digest)).collect(),
        left_out,
        charts,
        library: Some(library),
        fuller,
        whole,
    })
}

fn run() -> Result<Value> {
    let mut request: Request = serde_json::from_reader(std::io::stdin().lock())
        .map_err(|e| Error::Unsupported(format!("request: {e}")))?;
    let (threads, line) = twoloop_live::threads(request.threads);
    request.threads = threads;
    if let Some(line) = line {
        eprintln!("twoloop-live: {line}");
    }
    let event = match (&request.momenta, &request.invariants) {
        (Some(momenta), None) => Event::from_momenta(momenta, request.top_mass, request.higgs_mass)?,
        (None, Some(text)) => {
            twoloop_live::kinematics::known_masses(request.top_mass, request.higgs_mass)?;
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
        require_guarded: request.require_guarded,
        check: request.check,
        accuracy: request.accuracy.unwrap_or(Options::default().accuracy),
        integral_digits: request.integral_digits.unwrap_or(Options::default().integral_digits),
        memory: request.memory.map_or(Options::default().memory, |m| m << 30),
        log: request.log,
        save: request.save.as_ref().map(Into::into),
        ..Options::default()
    };
    let begin = std::time::Instant::now();
    let Asked { charts, whole, library, fuller, left_out, data, nodes } = asked(&request)?;
    let data = about_data(data, &request);
    let load = begin.elapsed().as_secs_f64();
    if request.plan {
        let version = json!({"program": version::program(), "data": data});
        return Ok(json!({"version": version, "load_seconds": load, "jobs": calculator::plan(&charts, &event, &options)?}));
    }
    // A stored point or an integral that is missing is found here and not after the other work.
    calculator::plan(&charts, &event, &options)?;
    let loaded = used().0;
    let context = RunContext::default();
    // The cheap parts first: if one of them is refused, nothing dear is lost.
    let mut products_done = vec![];
    if !request.factors.is_empty() {
        let factors = Factors::load(&request.factors)?;
        products_done.push(factors.evaluate(&event, options.threads, options.accuracy, &context)?);
    }
    let multiplied = used().0;
    let mut apart = Vec::new();
    let mut add = |channel: Channel, part: Known, found: &[KnownSum]| {
        let name = match part {
            Known::OneLoopSquared => "one_loop_squared",
            Known::LightSquared => "n_l^2",
            Known::QuarkLight => "n_l",
        };
        let sums = found.iter().map(|s| json!({"name": s.name, "first_power_of_eps": s.first, "values": s.values, "abs_errors": s.errors}));
        apart.push(json!({"channel": channel, "part": name, "sums": sums.collect::<Vec<_>>()}));
    };
    for channel in request.known.into_iter().chain(whole.iter().copied()) {
        // The other parts of a whole channel come with it.
        let light = (channel == Channel::Quarks).then_some(Known::QuarkLight);
        let others = [Known::LightSquared].into_iter().chain(light).filter(|_| request.known.is_some());
        for part in [Known::OneLoopSquared].into_iter().chain(others) {
            add(channel, part, &known(part, channel, &event, request.light_flavours, 10)?);
        }
    }
    let known_done = used().0;
    // For the charts that were asked for by name; a whole channel has a call of its own.
    let mut call = calculator::Call::new(&event, &options, &context)?;
    call.fuller = fuller.as_ref();
    let mut again = vec![];
    let mut refused = vec![];
    let mut evaluations = vec![];
    // The charts that have a result.
    let mut kept: Vec<&Chart> = vec![];
    // Channels of which a chart was refused: their sums are no result.
    let mut incomplete: std::collections::BTreeMap<Channel, usize> = Default::default();
    if request.require_guarded {
        // What is refused for its ways is refused for all charts alike, so the first one ends it.
        evaluations = calculator::evaluate_once(&charts, &call)?;
        kept.extend(&charts);
    } else {
        for (chart, found) in charts.iter().zip(calculator::evaluate_once_each(&charts, &call)?) {
            match found {
                Ok(found) => {
                    kept.push(chart);
                    evaluations.push(found);
                }
                // Without a single chart there is no answer.
                Err(error) if refused.len() + 1 == charts.len() => return Err(error),
                Err(error) => {
                    let chart = chart.description();
                    *incomplete.entry(chart.channel).or_default() += 1;
                    refused.push(json!({"chart": chart.name, "channel": chart.channel, "why": error.to_string()}));
                }
            }
        }
    }
    evaluations.extend(products_done);
    if !evaluations.is_empty() {
        let charts = kept.len();
        again = calculator::repeat(&kept, &call, &mut evaluations[..charts], &|_, sum| options.accuracy * sum::size(sum))?;
    }
    let mut not_met = sum::misses(&evaluations, options.accuracy).iter().map(ToString::to_string).collect::<Vec<_>>();
    for (channel, count) in &incomplete {
        let of = charts.iter().filter(|c| c.description().channel == *channel).count();
        not_met.push(format!("{count} of {of} charts of {channel:?} gave no result, so its sums are not complete; the reasons stand under \"refused\""));
    }
    let parts_done = used().0;
    let mut cost = json!({"load": loaded, "factors": multiplied - loaded, "known": known_done - multiplied, "charts": parts_done - known_done});
    // Every whole channel in one call, measured by its finite remainder.
    let of_result = request.accuracy.unwrap_or(1e-5);
    let mut wholes = vec![];
    for channel in &whole {
        let library = library.as_ref().ok_or_else(|| Error::Internal("no data for a whole channel".into()))?;
        let options = Options { accuracy: of_result, ..options.clone() };
        let found = whole::evaluate(library, &Ask { channel: *channel, loops: &whole::ALL.into(), fuller: fuller.as_ref() }, &event, &options, &context)?;
        refused.extend(found.refused.iter().map(|(chart, why)| json!({"chart": chart, "channel": channel, "why": why})));
        if !found.refused.is_empty() {
            incomplete.insert(*channel, found.refused.len());
        }
        found.known.iter().for_each(|(part, sums)| add(*channel, *part, sums));
        cost[channel.name()] = json!(found.cost);
        not_met.extend(found.unsound.iter().chain(&found.not_met).cloned());
        again.extend(found.again.iter().cloned());
        evaluations.extend(found.evaluations.iter().cloned());
        wholes.push(found);
    }
    let weak = sum::weak_parts(&evaluations, options.accuracy);
    let whole_sums = sum::by_channel(&evaluations);
    cost["transports_and_charts"] = steps(&evaluations);
    let from_neighbours = evaluations.iter().filter_map(|e| Some(json!({"chart": e.chart, "channel": e.channel, "how": e.around.as_ref()?})));
    let from_neighbours = from_neighbours.collect::<Vec<_>>();
    let charts = evaluations.iter().map(|e| {
        let lines = e.lines.iter().map(|l| {
            let mut line = json!({"line": l.name, "series": series(&l.values, &l.errors),
                   "second_start_difference": l.second_start_difference});
            if request.points {
                let digits = |x: &rug::Float| x.to_string_radix(10, Some(60));
                line["points"] = l.points.iter().flat_map(|p| p.fits.eps.iter().zip(&p.values).zip(&p.errors)).map(|((eps, z), e)| json!([eps.to_string(), digits(z.real()), digits(z.imag()), e])).collect();
                line["series_in_full"] = l.values.iter().map(|z| json!([digits(z.real()), digits(z.imag())])).collect();
            }
            line
        });
        json!({"chart": e.chart, "channel": e.channel, "guarded": e.guarded, "lines": lines.collect::<Vec<_>>(),
               "transports": e.transports, "doubles": e.doubles, "seconds": {"numerators": e.seconds_numerators,
               "coefficients": e.seconds_coefficients, "total": e.seconds_total, "cpu": e.cpu_seconds}})
    });
    let charts = charts.collect::<Vec<_>>();
    let sums = sum::by_part(&evaluations);
    let sums = sums.iter().map(|(part, s)| {
        json!({"part": part, "lines": s.lines, "complete": !incomplete.contains_key(&part.channel),
               "series": series(&s.values, &s.errors)})
    });
    let (mut poles, mut remainders) = (vec![], vec![]);
    for channel in [Channel::Gluons, Channel::Quarks] {
        let whole = wholes.iter().find(|w| w.channel == channel);
        if (request.poles || whole.is_some()) && evaluations.iter().any(|e| e.channel == channel) {
            let mut found = whole.map_or_else(|| poles::compare(channel, &event, &evaluations), |w| Ok(w.poles.clone()))?;
            let good = found.iter().all(|p| p.agrees(of_result));
            let factor = poles::raise(&found, of_result);
            found.iter_mut().for_each(|p| p.error *= factor);
            poles.push(json!({"channel": channel, "agree": good, "errors_raised_by": factor, "poles": found}));
            // A sum that lacks a power of N has no remainder; the lines are still good.
            if whole.is_some_and(|w| !w.unsound.is_empty()) {
                remainders.push(json!({"channel": channel, "refused": "the channel is not complete or its poles are wrong"}));
                continue;
            }
            let raise = factor;
            remainders.push(match poles::finite(channel, &event, &evaluations) {
                Ok(found) => {
                    let mut parts = std::collections::BTreeMap::<u8, [f64; 2]>::new();
                    let rows = found.0.iter().map(|(row, v)| {
                        let (v, factor) = (v[4], 3f64.powi(row.power_of_n));
                        let part = parts.entry(row.n_l).or_default();
                        part[0] += factor * v.re;
                        let error = v.error * raise;
                        part[1] += factor * error;
                        json!({"light_loops": row.n_l, "heavy_loops": row.n_h, "power_of_n": row.power_of_n, "born_order": row.born_order, "re": v.re, "im": v.im, "abs_error": error})
                    });
                    let rows = rows.collect::<Vec<_>>();
                    let parts = parts.iter().map(|(n, [re, error])| json!({"power_of_n_l": n, "re": re, "abs_error": error}));
                    json!({"channel": channel, "at_three_colours": parts.collect::<Vec<_>>(), "rows": rows})
                }
                Err(error) => json!({"channel": channel, "refused": error.to_string()}),
            });
        }
    }
    // A number for the user only from a channel that is complete and has the right poles.
    let mut results = vec![];
    for whole in wholes.iter().filter(|w| w.unsound.is_empty()) {
        let found = whole.finite(request.light_flavours)?;
        let factor = whole.raised;
        let (goal, near_a_zero) = found.goal(of_result);
        let mut found = json!(found);
        found["allowed_error"] = json!(goal);
        found["errors_raised_by"] = json!(factor);
        if factor > 1.0 {
            found["about_the_error"] = json!(format!("errors raised by {factor:.1} from the poles: these are known exactly, and one differs by so many errors"));
        }
        found["near_a_zero"] = json!(near_a_zero);
        results.push(found);
    }
    let paths = Paths::of(&evaluations);
    let way = paths.warning();
    let mut in_full = vec![];
    if request.points {
        for channel in &whole {
            in_full.push(json!({"channel": channel, "two_ways": poles::text_in_full(*channel, &event)?}));
        }
    }
    let (cpu, peak) = used();
    let starts = version::stored_points(evaluations.iter().flat_map(|e| &e.transports).map(|t| t.start.as_str()), &nodes);
    let mut answer = json!({
        "version": {"program": version::program(), "data": data, "stored_points": starts},
        "guarded": evaluations.iter().all(|e| e.guarded), "path_check": paths.check(), "paths": paths,
        "results": results,
        "not_met": not_met, "weak_parts": weak,
        "channels_at_n_3_with_5_light_flavours": whole_sums.iter().map(|(c, s)| json!({"channel": c, "complete": !incomplete.contains_key(c), "series": series(&s.values, &s.errors)})).collect::<Vec<_>>(),
        "cost": {"cpu_seconds": cpu, "elapsed_seconds": begin.elapsed().as_secs_f64(), "peak_gib": peak, "threads": options.threads, "cpu_by_step": cost},
        "predicted_poles_in_full": in_full, "calculated_again": again, "from_neighbours": from_neighbours, "refused": refused, "left_out": left_out, "poles": poles, "finite_remainders": remainders, "invariants": event.invariants.iter().map(|x| x.to_string()).collect::<Vec<_>>(),
        "meaning": "bare Born projections of single graphs, 2 conj(M0) M2 summed over spins and colours, in GeV^-2; g_s^8 (g_s^4 of the Born square and g_s^4 of two loops) and the Yukawa coupling squared are taken out, the factor (16 pi^2)^-2 of two loops is inside; poles of a part do not cancel",
        "load_seconds": load, "charts": charts, "sums": sums.collect::<Vec<_>>(),
        "renormalised_parts": apart,
    });
    if let Some(way) = way {
        // Capitals come first in the answer.
        answer["WARNING"] = json!(way);
    }
    Ok(answer)
}

fn main() {
    match run() {
        Ok(answer) => {
            println!("{answer:#}");
            if let Some(warning) = answer["WARNING"].as_str() {
                eprintln!("twoloop-live: WARNING: {warning}");
            }
            let data = &answer["version"]["data"];
            if data["compared"] == json!(false) {
                eprintln!("twoloop-live: {}", data["statement"].as_str().unwrap_or_default());
            }
            if let Some(check) = answer["path_check"].as_str() {
                eprintln!("twoloop-live: {check}");
            }
            let not_met = answer["not_met"].as_array().map_or(&[][..], |v| v);
            for miss in not_met {
                eprintln!("twoloop-live: NOT MET: {miss}");
            }
            if !not_met.is_empty() {
                std::process::exit(4);
            }
        }
        Err(error) => {
            eprintln!("twoloop-live: {error}");
            std::process::exit(3);
        }
    }
}
