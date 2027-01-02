//! The package `twoloop_live` behind [`TwoLoop`]: an event to its types, and its parts to terms. Only with the feature `two-loop`.
use crate::error::{Error, Result};
use crate::monitor::{Forecast, Monitor};
use crate::parameters::nearest;
use crate::terms::{Channel, Scheme, Term};
use crate::two_loop::{Coefficient, Report, Request, SecondSet, Settings, State, TwoLoop};
use oneloop_live::num::{Real, Wide};
use rug::Rational;
use std::collections::BTreeSet;
use std::path::PathBuf;
use std::sync::{Arc, Mutex};
use twoloop_live::calculator::{Job, Watch, Watching};
use twoloop_live::stored::Library;
use twoloop_live::whole::{self, Ask, Form, Loops, ORDERS, Part, Whole};
use twoloop_live::{self as live, CancellationToken, Event, Options, RunContext, grid};

/// The top mass of `twoloop_live`; at fixed invariants everything is proportional to m_t^-2.
const TOP: (i32, i32) = (1733, 10);

/// The last results: another scheme, scale or part of the same point costs nothing more.
const KEPT: usize = 8;

pub struct Trunk {
    last: Mutex<Vec<(String, Arc<Whole>)>>,
}

impl TwoLoop for Trunk {
    fn state(&self, term: &Term, channel: Channel, _: Scheme) -> State {
        if term.colours.is_some() && !term.poles && loops(term).any(|l| !has_powers_of_n(channel, l)) {
            let which = if channel == Channel::Gluons { "nl^0 or nl^1" } else { "nl^0" };
            return State::NotThere(format!("{} for {}: single powers of N are known only together with {which} in the bracket", term.name(), channel.name()));
        }
        State::There
    }

    fn evaluate(&self, r: &Request, monitor: &Monitor) -> Result<(Vec<Vec<Coefficient>>, Option<Report>)> {
        let p = r.parameters;
        if Rational::from(&p.mh / &p.mt) != Rational::from((1250, 1733)) {
            return Err(Error::Unsupported("the complete two-loop part exists only for m_H/m_t = 1250/1733 (125 and 173.3 GeV)".into()));
        }
        let channel = if r.channel == Channel::Gluons { live::Channel::Gluons } else { live::Channel::Quarks };
        let event = Event::new(r.invariants.clone(), Rational::from(TOP)).map_err(refused)?;
        let form = match r.scheme {
            Scheme::Bare => Form::Bare,
            Scheme::Renormalised => Form::Renormalised,
            Scheme::Subtracted => Form::Subtracted,
        };
        // The scale that has the same place beside the top mass of the library.
        let mu = nearest(&Rational::from(r.mu_squared / Rational::from(&p.mt * &p.mt))).sqrt() * nearest(&Rational::from(TOP));
        // The poles alone follow from one loop.
        monitor.forecast().step("predicted poles");
        let poles = whole::predicted_poles(channel, &event, form, mu).map_err(refused)?;
        let wanted: BTreeSet<Loops> = r.terms.iter().filter(|t| !t.poles).flat_map(loops).collect();
        let (mut parts, mut report) = (vec![], None);
        if !wanted.is_empty() {
            let (found, settings) = self.whole(channel, &wanted, &event, r, monitor)?;
            parts = found.parts(form, mu).map_err(refused)?;
            report = Some(said(&found, live::threads(r.threads).0, &settings));
        }
        let mass = Rational::from(TOP) / &p.mt;
        let scale = nearest(&Rational::from(&mass * &mass));
        let terms = r.terms.iter().map(|t| combine(if t.poles { &poles } else { &parts }, &poles, t, r.scheme, p.n_light, scale)).collect::<Result<_>>()?;
        Ok((terms, report))
    }
}

impl Trunk {
    pub const fn new() -> Self {
        Self { last: Mutex::new(vec![]) }
    }

    /// The parts with these closed loops, from memory or calculated; and where finished parts are kept.
    fn whole(&self, channel: live::Channel, wanted: &BTreeSet<Loops>, event: &Event, r: &Request, monitor: &Monitor) -> Result<(Arc<Whole>, String)> {
        let Settings { data, save, memory, start, second_start, all_sets, second_set, unguarded, require_guarded } = r.settings;
        if !(*memory > 0.0 && memory.is_finite()) {
            return Err(Error::InvalidInput(format!("the memory must be a positive number of GiB, not {memory}")));
        }
        let save = save.clone().map_or_else(place_of_parts, Ok)?;
        let data = twoloop_data::place::directory(data.as_deref()).map_err(|e| Error::MissingData(e.to_string()))?;
        // Without a key one thread, and a line that says so.
        let (threads, line) = live::threads(r.threads);
        let options = Options {
            threads,
            start: start.clone(),
            second_start: second_start.then(|| if start.is_some() { grid::NEAREST } else { grid::NEXT_NEAREST }.to_owned()),
            unguarded: *unguarded,
            require_guarded: *require_guarded,
            memory: (memory * (1u64 << 30) as f64) as u64,
            save: Some(save.join("parts")),
            watch: Some(Watching(Arc::new(Watcher(monitor.forecast().clone())))),
            accuracy: r.precision,
            ..Options::default()
        };
        let key = format!("{channel:?} {all_sets} {second_set:?} {unguarded} {require_guarded} {:?} {:e} {} {:?} {:?}", event.invariants, options.accuracy, data.display(), options.start, options.second_start);
        let last = || self.last.lock().unwrap_or_else(|e| e.into_inner());
        if let Some((_, found)) = last().iter().find(|x| x.0 == key && x.1.loops.is_superset(wanted)) {
            return Ok((found.clone(), save.display().to_string()));
        }
        let name = channel.name();
        let missing = |why: String| Error::MissingData(format!("{why}. The two-loop part of {name} needs the data of `pp_tth data fetch --channel {name}`; looked for them in {}", data.display()));
        if !data.join("charts").is_dir() {
            return Err(missing("no data".into()));
        }
        if let Some(line) = line { monitor.say(line); }
        let mut library = Library::open(&data, &save.join("records")).map_err(|e| missing(e.to_string()))?;
        // For families whose error is too large with one set.
        let fuller = (!all_sets && *second_set == SecondSet::Auto).then(|| library.clone());
        if !all_sets {
            library.one_set(false).map_err(refused)?;
        }
        if !library.names().any(|n| n.0 == name) {
            return Err(missing("the data of this channel are not installed".into()));
        }
        let context = RunContext { cancellation: CancellationToken::from_flag(monitor.flag().clone()), ..RunContext::default() };
        let found = whole::evaluate(&library, &Ask { channel, loops: wanted, fuller: fuller.as_ref() }, event, &options, &context).map_err(|e| match e {
            live::Error::Data(why) => missing(why),
            e => refused(e),
        })?;
        let found = Arc::new(found);
        let mut last = last();
        if last.len() == KEPT { last.remove(0); }
        last.push((key, found.clone()));
        Ok((found, save.display().to_string()))
    }
}

/// `$XDG_CACHE_HOME/pp_tth`, else `~/.cache/pp_tth`.
fn place_of_parts() -> Result<PathBuf> {
    let variable = |name: &str| std::env::var_os(name).filter(|v| !v.is_empty()).map(PathBuf::from);
    let folder = variable("XDG_CACHE_HOME").or_else(|| variable("HOME").map(|h| h.join(".cache")));
    folder.map(|f| f.join("pp_tth")).ok_or_else(|| Error::InvalidInput("no place for finished parts: give the folder `save`".into()))
}

/// Passes on what the library tells about its jobs.
struct Watcher(Arc<Forecast>);

impl Watch for Watcher {
    fn step(&self, name: &str) {
        self.0.step(name);
    }
    fn planned(&self, jobs: &[Job]) {
        self.0.planned(jobs.iter().map(|j| (j.kind, if j.saved { 0.0 } else { j.cpu_seconds })).collect(), || whole::used().0);
    }
    fn finished(&self, job: usize, cpu_seconds: f64) {
        self.0.finished(job, cpu_seconds);
    }
}

fn said(x: &Whole, threads: usize, save: &str) -> Report {
    let (ways, paths) = (x.ways(), x.paths());
    let ways_saved = x.evaluations.iter().flat_map(|e| &e.transports).filter(|t| t.steps > 0 && t.saved).map(|t| &t.start).collect::<BTreeSet<_>>().len();
    Report {
        start: x.starts().into_iter().map(Into::into).collect(),
        guarded: x.evaluations.iter().all(|e| e.guarded),
        warn: paths.warning().is_some(),
        way: match ([paths.warning(), paths.check()].into_iter().flatten().collect::<Vec<_>>().join("; "), ways) {
            (text, _) if !text.is_empty() => text,
            (_, 0) => "nothing had to be carried from a stored event".into(),
            _ => "every path from a stored event was checked for singular points".into(),
        },
        not_met: x.not_met.clone(),
        poles_compared: x.poles.len(),
        errors_raised_by: x.raised,
        cpu_seconds: x.cost.cpu_seconds(),
        elapsed_seconds: x.cost.elapsed_seconds,
        peak_gib: x.cost.peak_gib,
        threads,
        ways,
        ways_saved,
        charts: x.evaluations.iter().filter(|e| !e.chart.ends_with("-factors")).count(),
        repeated: x.again.iter().map(|a| a.chart.clone()).collect::<BTreeSet<_>>().into_iter().collect(),
        from_neighbours: x.evaluations.iter().filter_map(|e| e.around.as_ref().map(|a| format!("{}: {} points, difference {:.0e} of the chart", e.chart, a.neighbours, a.difference))).collect(),
        data: x.data.as_ref().map_or_else(String::new, |d| format!("{}; digest {}", d.statement, d.sha256.as_deref().unwrap_or("none"))),
        program: live::version::program().commit.map_or_else(String::new, |c| format!("{c}{}", if live::version::program().changed { ", changed" } else { "" })),
        save: save.into(),
    }
}

/// The parts that a term adds up.
fn loops(term: &Term) -> impl Iterator<Item = Loops> + use<> {
    let (light, heavy) = (term.light, term.heavy);
    whole::ALL.into_iter().filter(move |l| light.is_none_or(|n| n == l.0) && heavy.is_none_or(|n| n == l.1))
}

fn has_powers_of_n(channel: Channel, loops: Loops) -> bool {
    loops.0 == 0 || channel == Channel::Gluons && loops.0 == 1
}

/// A term from the parts: N = 3, `n_light` flavours and one top loop put in where the term does not ask for a power.
/// `1/(16 pi^2)` per loop, which the parts contain, is taken out; `scale` goes from the top mass of the library to the one asked for.
fn combine(parts: &[Part], poles: &[Part], term: &Term, scheme: Scheme, n_light: u32, scale: f64) -> Result<Vec<Coefficient>> {
    let pi = <Wide as Real>::pi();
    let unit = pi * pi * Wide::from_i64(16);
    let unit = unit * unit * Wide::from_f64_any(scale);
    let (low, high) = term.powers();
    let mut sums: Vec<(Wide, f64)> = vec![(Wide::from_i64(0), 0.0); (high - low + 1) as usize];
    let mut found = false;
    let wanted: BTreeSet<Loops> = loops(term).collect();
    let belongs = |p: &&Part| wanted.contains(&p.loops) && term.colours.is_none_or(|c| p.power_of_n == Some(c.into()));
    let weight = |p: &Part| {
        let colours = if term.colours.is_none() { p.power_of_n.map_or(1.0, |n| 3f64.powi(n)) } else { 1.0 };
        if term.light.is_none() { colours * f64::from(n_light.pow(p.loops.0.into())) } else { colours }
    };
    // A pole that the prediction does not have is zero by theory; rounding leaves something.
    let predicted = |k: usize| poles.iter().filter(belongs).map(|p| p.values[k].re * weight(p)).sum::<f64>();
    let largest = poles.iter().flat_map(|p| p.values).map(|v| v.re.abs()).fold(0.0, f64::max);
    for part in parts.iter().filter(belongs) {
        found = true;
        let weight = weight(part);
        for (k, (sum, error)) in sums.iter_mut().enumerate() {
            let v = part.values[(low + k as i32 + ORDERS as i32 - 1) as usize];
            *sum = *sum + Wide::from_f64_any(v.re * weight);
            *error += (v.error + f64::EPSILON * v.re.abs()) * weight;
        }
    }
    if !found {
        return Err(Error::Unsupported(format!("no graph contributes to {}", term.name())));
    }
    Ok(sums.into_iter().enumerate().map(|(k, (x, error))| {
        let power = low + k as i32;
        // The subtraction takes the poles out.
        let zero = power < 0 && (scheme == Scheme::Subtracted || predicted((power + ORDERS as i32 - 1) as usize).abs() <= 1e-12 * largest);
        Coefficient { power, value: if zero { Wide::from_i64(0) } else { x * unit }, error: if zero { 0.0 } else { error * unit.to_f64() }, zero }
    }).collect())
}

fn refused(e: live::Error) -> Error {
    match e {
        live::Error::Kinematics(m) => Error::Kinematics(m),
        live::Error::Unsupported(m) => Error::Unsupported(m),
        live::Error::Accuracy(m) => Error::Accuracy(m),
        live::Error::Data(m) => Error::MissingData(m),
        live::Error::Interrupted => Error::Cancelled,
        live::Error::Internal(m) => Error::Internal(m),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use twoloop_live::whole::Value;

    fn part(loops: Loops, power_of_n: Option<i32>, size: f64) -> Part {
        // eps^-4 ... eps^0: size, 2 size, ... with an imaginary part that must not be seen
        Part { loops, power_of_n, values: std::array::from_fn(|k| Value { re: size * (k + 1) as f64, im: 1e9, error: 1e-10 * size }) }
    }

    #[test]
    fn terms_are_the_right_sums_of_parts() {
        let parts = [
            part((0, 0), Some(2), 1.0), part((0, 0), Some(-2), 9.0), part((0, 1), Some(0), 100.0),
            part((1, 0), Some(1), 1000.0), part((2, 0), None, 1e4),
        ];
        let unit = (16.0 * std::f64::consts::PI.powi(2)).powi(2);
        for (term, powers, first) in [
            ("2Re(2loop tree*)[nl^0 nh^0 N^2]", (-4, 0), 1.0),
            ("2Re(2loop tree*)[nl^0 nh^0 N^-2]", (-4, 0), 9.0),
            ("2Re(2loop tree*)[nl^0 nh^0]", (-4, 0), 9.0 + 1.0),
            ("2Re(2loop tree*)[nl^0]", (-4, 0), 10.0 + 100.0),
            ("2Re(2loop tree*)[nl^0 poles]", (-4, -1), 110.0),
            ("2Re(2loop tree*)", (-4, 0), 110.0 + 5.0 * 3000.0 + 25.0 * 1e4),
        ] {
            let term = Term::parse(term).unwrap();
            // Half the top mass: four times the number.
            let x = combine(&parts, &parts, &term, Scheme::Bare, 5, 4.0).unwrap();
            assert_eq!((x[0].power, x.last().unwrap().power), powers, "{term:?}");
            for (k, v) in x.iter().enumerate() {
                let expected = 4.0 * first * (k + 1) as f64 * unit;
                assert!((v.value.to_f64() - expected).abs() < 1e-14 * expected && !v.zero, "{term:?}: {} and {expected}", v.value.to_f64());
                assert!((v.error - 4e-10 * first * unit).abs() < 1e-14 * expected, "{term:?}");
            }
            let hard = combine(&parts, &parts, &term, Scheme::Subtracted, 5, 4.0).unwrap();
            assert!(hard.iter().all(|v| v.zero == (v.power < 0)));
        }
        // A power that no graph has is no silent zero.
        assert!(combine(&parts, &parts, &Term::parse("2Re(2loop tree*)[nl^0 nh^0 N^4]").unwrap(), Scheme::Bare, 5, 1.0).is_err());
    }

    #[test]
    fn powers_of_n_are_there_where_they_are_known() {
        let state = |t: &str, c| Trunk::new().state(&Term::parse(t).unwrap(), c, Scheme::Bare);
        for channel in [Channel::Gluons, Channel::Quarks] {
            assert_eq!(state("loop2_tree", channel), State::There);
            assert_eq!(state("2Re(2loop tree*)[nl^0 N^1]", channel), State::There);
            assert!(matches!(state("2Re(2loop tree*)[N^1]", channel), State::NotThere(_)));
        }
        assert_eq!(state("2Re(2loop tree*)[nl^1 N^1]", Channel::Gluons), State::There);
        assert!(matches!(state("2Re(2loop tree*)[nl^1 N^1]", Channel::Quarks), State::NotThere(_)));
    }
}
