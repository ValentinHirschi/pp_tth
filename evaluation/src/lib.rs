//! One call for everything that the library calculates: points, terms and a relative goal in, numbers with errors out.
//!
//! The Python module and the command line are thin layers over this module. The terms of one point that come from the same
//! calculation share it. The complete two-loop part has its place in [`two_loop`].
pub mod command;
pub mod error;
pub mod licence;
pub mod monitor;
pub mod parameters;
pub mod terms;
#[cfg(feature = "two-loop")]
pub mod trunk;
pub mod two_loop;

pub use error::{Error, Result};
pub use monitor::{Monitor, Snapshot};
pub use parameters::{Parameters, exact, nearest, plain, shortest};
pub use terms::{Channel, Scheme, Term};

use oneloop_live::digits::{self, Contribution, Given};
use oneloop_live::kinematics::{Channel as Partons, mdot};
use oneloop_live::num::{Real, Wide};
pub use oneloop_live::point::Number;
use oneloop_live::point::{Point, certified};
use oneloop_live::{api::Refusal, stop};
use parameters::fraction;
pub use two_loop::{Report, SecondSet, Settings};
pub use rug::Rational;
use std::collections::BTreeMap;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;
use terms::{Calculation, Found};

/// Smallest relative goal: what the longest number type can be tested for.
pub const FINEST: f64 = 1e-130;

/// Phase-space points.
#[derive(Clone, Debug)]
pub enum Points {
    /// `[E, px, py, pz]` in GeV of beam, beam, top, antitop, Higgs; the energies of all are positive.
    Momenta(Vec<[[Number; 4]; 5]>),
    /// `s12, t13, t14, t23, t24` in units of m_t^2, with `s12 = (p1+p2)^2` and `tij = (pi-pj)^2`.
    Invariants(Vec<[Rational; 5]>),
}

impl Points {
    pub fn len(&self) -> usize {
        match self {
            Self::Momenta(x) => x.len(),
            Self::Invariants(x) => x.len(),
        }
    }
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

/// The unit of the results.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Normalization {
    /// Coefficient of `g_s^4 (m_t/v)^2 (alpha_s/(4 pi))^loops`, summed over the spins and colours of all particles; GeV^-2.
    #[default]
    Coefficient,
    /// Coefficient of `g_s^(4 + 2 loops) (m_t/v)^2`, averaged over the spins and colours of the beams; GeV^-2. The finite remainder of
    /// two loops is published like this: `1/(16 pi^2)` per loop is inside.
    Averaged,
    /// With the couplings of the parameters, averaged over the spins and colours of the beams; GeV^-2, without flux factor.
    MatrixElement,
}

impl Normalization {
    pub fn parse(text: &str) -> Result<Self> {
        match text {
            "coefficient" => Ok(Self::Coefficient),
            "averaged" => Ok(Self::Averaged),
            "matrix-element" => Ok(Self::MatrixElement),
            _ => Err(Error::InvalidInput(format!("unknown normalization {text:?}: coefficient, averaged or matrix-element expected"))),
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            Self::Coefficient => "coefficient",
            Self::Averaged => "averaged",
            Self::MatrixElement => "matrix-element",
        }
    }
}

/// What to calculate.
#[derive(Clone, Debug)]
pub struct Request {
    pub points: Points,
    pub channel: Channel,
    pub terms: Vec<Term>,
    pub scheme: Scheme,
    /// Renormalisation scale in GeV: none for m_t, one for all points, or one per point.
    pub mu_r: Vec<Rational>,
    pub normalization: Normalization,
}

/// The coefficient of one power of eps.
#[derive(Clone, Debug)]
pub struct Value {
    /// NaN if the calculation failed.
    pub value: f64,
    /// Estimate of the absolute error, with the effect of the rounding of given momenta. Infinite if the calculation failed.
    pub error: f64,
    /// All digits that the error leaves, and two more.
    pub text: String,
    /// Zero by theory.
    pub zero: bool,
    /// Whether the error is within the goal.
    pub met: bool,
}

/// One term at all points.
#[derive(Clone, Debug)]
pub struct TermValues {
    pub term: Term,
    /// First and last power of eps.
    pub powers: (i32, i32),
    /// `[point][power]`
    pub values: Vec<Vec<Value>>,
    /// Seconds of the calculation that gave the term, over all points. Terms of the same calculation share them.
    pub seconds: f64,
    pub calculation: Calculation,
}

#[derive(Clone, Debug)]
pub struct Evaluation {
    pub terms: Vec<TermValues>,
    /// `s12, t13, t14, t23, t24` in units of m_t^2; NaN for a point that is none.
    pub invariants: Vec<[f64; 5]>,
    /// Scale of each point in GeV.
    pub mu_r: Vec<f64>,
    /// Per point, which term failed and why.
    pub failures: Vec<Vec<(usize, Error)>>,
    /// Per point what the complete two-loop part says about its calculation, if it was asked for one.
    pub reports: Vec<Option<Report>>,
    pub seconds: f64,
}

impl Evaluation {
    /// What a caller must hear beside the numbers: ways to a point of which nothing is known, or that are bad. Ways
    /// that only converged are named in [`Report::way`].
    pub fn warnings(&self) -> Vec<String> {
        let open = self.reports.iter().enumerate().filter_map(|(i, r)| r.as_ref().filter(|r| r.warn).map(|r| (i, r)));
        open.map(|(i, r)| format!("point {i}: {}", r.way)).collect()
    }
    /// What a caller without an eye for failures must hear: the first failure, and a coefficient without a correct digit.
    pub fn first_failure(&self) -> Option<Error> {
        let n = self.failures.len();
        let place = |i: usize| format!("point {i} of {n}");
        if let Some((i, x)) = self.failures.iter().enumerate().find(|x| !x.1.is_empty()) {
            return Some(x[0].1.clone().at(&place(i)));
        }
        self.each_value().find(|(_, _, _, v)| !v.zero && v.error >= v.value.abs()).map(|(i, t, power, v)| {
            Error::Accuracy(format!("{}: {} at eps^{power} has no correct digit: {:.3e} with error {:.1e}; `detailed` returns it all the same", place(i), t.term.name(), v.value, v.error))
        })
    }
    /// The coefficients that miss the goal, as one sentence.
    pub fn shortfall(&self, precision: f64) -> Option<String> {
        let missed: Vec<_> = self.each_value().filter(|x| !x.3.met).collect();
        let worst = missed.iter().max_by(|a, b| (a.3.error / a.3.value.abs()).total_cmp(&(b.3.error / b.3.value.abs())))?;
        Some(format!(
            "{} of {} coefficients miss the relative precision {precision:.0e}; worst {} at eps^{}, point {}: {:.1e}",
            missed.len(),
            self.each_value().count(),
            worst.1.term.name(),
            worst.2,
            worst.0,
            worst.3.error / worst.3.value.abs()
        ))
    }
    /// Point, term, power and value.
    pub fn each_value(&self) -> impl Iterator<Item = (usize, &TermValues, i32, &Value)> {
        self.terms.iter().flat_map(|t| {
            t.values.iter().enumerate().flat_map(move |(i, v)| v.iter().enumerate().map(move |(k, v)| (i, t, t.powers.0 + k as i32, v)))
        })
    }
}

/// Whether a term can be calculated, without calculating it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Availability {
    There,
    OtherScheme(Scheme),
    NotThere(String),
}

pub fn availability(term: &Term, channel: Channel, scheme: Scheme) -> Availability {
    let order = if channel == Channel::QuarksExchanged { Channel::Quarks } else { channel };
    match term.find(order, scheme) {
        Found::There(..) => Availability::There,
        other => match (two_loop::provider().state(term, order, scheme), other) {
            (two_loop::State::There, _) => Availability::There,
            (_, Found::OtherScheme(s)) => Availability::OtherScheme(s),
            (two_loop::State::NotThere(why), _) => Availability::NotThere(why),
        },
    }
}

/// Parameters, a goal and a number of threads. Every call is independent of the others.
#[derive(Clone, Debug)]
pub struct Calculator {
    pub parameters: Parameters,
    /// Relative goal for every coefficient.
    pub precision: f64,
    pub threads: usize,
    /// Only for the complete two-loop part.
    pub settings: Settings,
}

/// A point, ready for the programs for one event.
struct Event {
    given: Given,
    point: Point,
    /// Set if the point was given by them.
    invariants: Option<[Rational; 5]>,
    mu: Rational,
}

type Coefficients = Vec<two_loop::Coefficient>;
/// Per term, and what the complete two-loop part says about itself.
type Answer = (Vec<Coefficients>, Option<Report>);

impl Calculator {
    pub fn new(parameters: Parameters, precision: f64, threads: usize) -> Result<Self> {
        parameters.validate()?;
        if !(precision >= FINEST && precision < 1.0) {
            return Err(Error::InvalidInput(format!("precision must be below 1 and at least {FINEST:.0e}, not {precision:e}")));
        }
        if threads == 0 {
            return Err(Error::InvalidInput("threads must be at least 1".into()));
        }
        Ok(Self { parameters, precision, threads, settings: Settings::default() })
    }

    /// Refuses what cannot be calculated at any point.
    pub fn check(&self, r: &Request) -> Result<()> {
        if r.terms.is_empty() {
            return Err(Error::InvalidInput("no term is asked for".into()));
        }
        if r.points.is_empty() {
            return Err(Error::InvalidInput("no point is given".into()));
        }
        if r.mu_r.len() > 1 && r.mu_r.len() != r.points.len() {
            return Err(Error::InvalidInput(format!("mu_r has {} values for {} points", r.mu_r.len(), r.points.len())));
        }
        if r.mu_r.iter().any(|x| *x <= 0) {
            return Err(Error::InvalidInput("mu_r must be positive".into()));
        }
        for t in &r.terms {
            match availability(t, r.channel, r.scheme) {
                Availability::There => {}
                Availability::OtherScheme(s) => {
                    return Err(Error::Unsupported(format!("{} for {} exists only in the scheme {:?}, not in {:?}", t.name(), r.channel.name(), s.name(), r.scheme.name())));
                }
                Availability::NotThere(why) => return Err(Error::Unsupported(why)),
            }
            let Found::There(calculation, _) = self.find(t, r) else { continue };
            if calculation == Calculation::GluonPoles && self.parameters.n_light != 5 {
                return Err(Error::Unsupported(format!("{} exists only for n_light = 5", t.name())));
            }
            if calculation == Calculation::LightFinite {
                if Rational::from(&self.parameters.mh / &self.parameters.mt) != Rational::from((1250, 1733)) {
                    return Err(Error::Unsupported(format!("{} exists only for m_H/m_t = 1250/1733 (125 and 173.3 GeV)", t.name())));
                }
                if r.mu_r.iter().any(|x| *x != self.parameters.mt) {
                    return Err(Error::Unsupported(format!("{} exists only for mu_r = m_t", t.name())));
                }
                if self.precision < 1e-64 {
                    return Err(Error::Unsupported(format!("{} exists only to 64 digits", t.name())));
                }
            }
        }
        Ok(())
    }

    /// The calculation for a term. What the cheaper ones cannot do is done by the complete two-loop part, if it can.
    fn find(&self, t: &Term, r: &Request) -> Found {
        let found = t.find(r.channel, r.scheme);
        let narrow = match found {
            Found::OtherScheme(_) => true,
            Found::There(Calculation::LightFinite, _) => r.mu_r.iter().any(|x| *x != self.parameters.mt),
            Found::There(Calculation::GluonPoles, _) => self.parameters.n_light != 5,
            _ => false,
        };
        if narrow && two_loop::provider().state(t, r.channel, r.scheme) == two_loop::State::There { Found::Complete } else { found }
    }

    /// All terms at all points. What fails at a point is listed in `failures`; a request that cannot work at any point is an error.
    pub fn evaluate(&self, r: &Request, monitor: &Monitor) -> Result<Evaluation> {
        self.check(r)?;
        let start = Instant::now();
        let n = r.points.len();
        // The calculations that are needed, each with its terms.
        let mut plan: BTreeMap<Calculation, Vec<(usize, &'static str)>> = BTreeMap::new();
        for (i, t) in r.terms.iter().enumerate() {
            match self.find(t, r) {
                Found::There(c, sum) => plan.entry(c).or_default().push((i, sum)),
                _ => plan.entry(Calculation::Complete).or_default().push((i, "")),
            }
        }
        // The tree comes with most of the others.
        if let Some(c) = plan.keys().copied().find(|c| !matches!(c, Calculation::Tree | Calculation::LightFinite | Calculation::Complete)) {
            if let Some(tree) = plan.remove(&Calculation::Tree) {
                plan.get_mut(&c).expect("found above").extend(tree);
            }
        }
        // One light-quark loop comes with the complete sum.
        let whole = |rows: &Vec<(usize, &'static str)>| rows.iter().any(|(i, _)| !r.terms[*i].poles && matches!(r.terms[*i].light, None | Some(1)));
        if plan.get(&Calculation::Complete).is_some_and(whole) {
            if let Some(rows) = plan.remove(&Calculation::LightFinite) {
                plan.entry(Calculation::Complete).or_default().extend(rows);
            }
        }
        let events: Vec<Result<Event>> = (0..n).map(|i| self.event(r, i)).collect();
        // Long calculations first, so that the threads end together.
        let jobs: Vec<(Calculation, usize)> = plan.keys().rev().flat_map(|c| (0..n).filter(|i| events[*i].is_ok()).map(|i| (*c, i))).collect();
        monitor.plan(n, jobs.len());
        type Done = (Calculation, usize, f64, Result<Answer>);
        let done: Mutex<Vec<Done>> = Mutex::default();
        let work = |jobs: &[(Calculation, usize)], next: &AtomicUsize| {
            while let Some(&(c, i)) = jobs.get(next.fetch_add(1, Ordering::Relaxed)) {
                if monitor.is_cancelled() {
                    return;
                }
                monitor.started(format!("{}, point {i}", c.name()));
                let begin = Instant::now();
                let event = events[i].as_ref().expect("only good points are planned");
                let caught = catch_unwind(AssertUnwindSafe(|| stop::run(monitor.flag(), || self.calculate(c, r, event, &plan[&c], monitor))));
                let result = match caught {
                    Ok(Ok(x)) => x,
                    Ok(Err(stop::Stopped)) => return,
                    Err(e) => {
                        let why = e.downcast_ref::<String>().cloned().or_else(|| e.downcast_ref::<&str>().map(|s| s.to_string()));
                        Err(Error::Internal(why.unwrap_or_else(|| "a calculation failed without a message".into())))
                    }
                };
                done.lock().unwrap_or_else(|e| e.into_inner()).push((c, i, begin.elapsed().as_secs_f64(), result));
                monitor.finished_one();
            }
        };
        // Always on threads of their own: what a stopped calculation leaves in thread-local state goes with them.
        // The complete two-loop part uses all threads itself and comes last, one point after the other.
        let (long, short): (Vec<_>, Vec<_>) = jobs.iter().copied().partition(|j| j.0 == Calculation::Complete);
        for (jobs, workers) in [(short, self.threads), (long, 1)] {
            let next = AtomicUsize::new(0);
            std::thread::scope(|s| (0..workers.min(jobs.len())).for_each(|_| { s.spawn(|| work(&jobs, &next)); }));
        }
        if monitor.is_cancelled() {
            return Err(Error::Cancelled);
        }

        let mut failures: Vec<Vec<(usize, Error)>> = vec![vec![]; n];
        let mut terms: Vec<TermValues> = r.terms.iter().map(|t| {
            let (a, b) = t.powers();
            let empty = Value { value: f64::NAN, error: f64::INFINITY, text: "nan".into(), zero: false, met: false };
            TermValues { term: *t, powers: (a, b), values: vec![vec![empty; (b - a + 1) as usize]; n], seconds: 0.0, calculation: Calculation::Tree }
        }).collect();
        for (c, rows) in &plan {
            for (i, _) in rows { terms[*i].calculation = *c; }
        }
        for (i, e) in events.iter().enumerate() {
            if let Err(e) = e {
                failures[i].extend((0..terms.len()).map(|k| (k, e.clone())));
            }
        }
        let mut reports = vec![None; n];
        for (c, i, seconds, mut result) in done.into_inner().unwrap_or_else(|e| e.into_inner()) {
            if let Ok((_, report @ Some(_))) = &mut result { reports[i] = report.take(); }
            for (k, (t, _)) in plan[&c].iter().enumerate() {
                terms[*t].seconds += seconds;
                match &result {
                    Ok((x, _)) => {
                        let factor = self.factor(r, &r.terms[*t]);
                        let powers = terms[*t].powers;
                        for v in x[k].iter().filter(|v| (powers.0..=powers.1).contains(&v.power)) {
                            terms[*t].values[i][(v.power - powers.0) as usize] = self.value(v, factor);
                        }
                    }
                    Err(e) => failures[i].push((*t, e.clone())),
                }
            }
        }
        failures.iter_mut().for_each(|f| f.sort_by_key(|x| x.0));
        let (invariants, mu_r) = events.iter().enumerate().map(|(i, e)| match e {
            Ok(e) => (invariants(&e.point, r.channel), nearest(&e.mu)),
            Err(_) => ([f64::NAN; 5], nearest(scale(r, i).unwrap_or(&self.parameters.mt))),
        }).unzip();
        Ok(Evaluation { terms, invariants, mu_r, failures, reports, seconds: start.elapsed().as_secs_f64() })
    }

    /// The factor of the normalisation, apart from the powers of 16 pi^2 that `calculate` has taken out.
    fn factor(&self, r: &Request, t: &Term) -> f64 {
        match r.normalization {
            Normalization::Coefficient => 1.0,
            Normalization::Averaged => (16.0 * std::f64::consts::PI.powi(2)).powi(-t.base.loops()) / r.channel.average(),
            Normalization::MatrixElement => {
                let (p, pi) = (&self.parameters, std::f64::consts::PI);
                let alpha = nearest(&p.alpha_s);
                let yukawa = nearest(&p.mt) / p.vev();
                (4.0 * pi * alpha).powi(2) * yukawa * yukawa * (alpha / (4.0 * pi)).powi(t.base.loops()) / r.channel.average()
            }
        }
    }

    fn value(&self, v: &two_loop::Coefficient, factor: f64) -> Value {
        if v.zero {
            return Value { value: 0.0, error: 0.0, text: "0".into(), zero: true, met: true };
        }
        let x = if factor == 1.0 { v.value } else { v.value * Wide::from_f64_any(factor) };
        let error = v.error * factor.abs();
        let value = x.to_f64();
        // The digits in the text end at the error; those of the couplings end at the double they are multiplied as.
        let shown = if factor == 1.0 { error } else { error.max(value.abs() * 1e-15) };
        Value { value, error, text: certified(&x, shown), zero: false, met: error <= self.precision * value.abs() }
    }

    fn event(&self, r: &Request, i: usize) -> Result<Event> {
        let (top, higgs) = (number(&self.parameters.mt)?, number(&self.parameters.mh)?);
        let exchange = r.channel == Channel::QuarksExchanged;
        let mu = scale(r, i).unwrap_or(&self.parameters.mt).clone();
        match &r.points {
            Points::Momenta(p) => {
                let mut p = p[i].clone();
                if let Some(k) = p.iter().position(|v| !v[0].value.is_pos()) {
                    return Err(Error::Kinematics(format!("the energy of momentum {} is not positive; beams are incoming, top, antitop and Higgs outgoing", k + 1)));
                }
                if exchange { p.swap(0, 1); }
                let point = Point::new(&p, &top, &higgs).map_err(Error::Kinematics)?;
                Ok(Event { given: Given::Momenta(Box::new(p)), point, invariants: None, mu })
            }
            Points::Invariants(x) => {
                let mut x = x[i].clone();
                if exchange {
                    x.swap(1, 3);
                    x.swap(2, 4);
                }
                // The orientation does not matter for sums over spins.
                let line = format!("NL1v1 {} 1", x.each_ref().map(fraction).join(" "));
                let point = Point::from_line(&line, &top, &higgs).map_err(|e| Error::Kinematics(e.replace("event line: ", "")))?;
                Ok(Event { given: Given::Line(line), point, invariants: Some(x), mu })
            }
        }
    }

    /// One calculation at one point: the coefficients of `rows`, in units of (alpha_s/(4 pi))^loops.
    fn calculate(&self, c: Calculation, r: &Request, event: &Event, rows: &[(usize, &'static str)], monitor: &Monitor) -> Result<Answer> {
        let digits = (-self.precision.log10()).ceil().max(1.0) as u32;
        let gluons = r.channel == Channel::Gluons;
        let mu_squared = Rational::from(&event.mu * &event.mu);
        let contribution = match c {
            Calculation::Tree => Contribution::BornAndPoles,
            Calculation::OneLoop => Contribution::FullVirtual,
            Calculation::OneLoopSquared => Contribution::OneLoopSquared,
            Calculation::LightSquared => Contribution::LightSquared,
            Calculation::GluonPoles => Contribution::GluonPoles,
            Calculation::LightPoles => Contribution::LightPoles,
            Calculation::LightFinite => return Ok((self.light_finite(event, rows, digits)?, None)),
            Calculation::Complete => {
                let terms: Vec<Term> = rows.iter().map(|x| r.terms[x.0]).collect();
                let invariants = event.invariants.clone().map_or_else(|| exact_invariants(&event.point, digits), Ok)?;
                let x = two_loop::provider().evaluate(&two_loop::Request {
                    channel: if gluons { Channel::Gluons } else { Channel::Quarks },
                    scheme: r.scheme, invariants: &invariants, parameters: &self.parameters, mu_squared: &mu_squared, precision: self.precision, threads: self.threads,
                    settings: &self.settings, terms: &terms,
                }, monitor)?;
                return if x.0.len() == rows.len() { Ok(x) } else { Err(Error::Internal("the two-loop part gave another number of terms than asked for".into())) };
            }
        };
        let n_light = if c == Calculation::LightPoles { 1 } else { self.parameters.n_light };
        let mut ask = digits::Request::new(
            if gluons { Partons::Gg } else { Partons::Qqbar }, contribution, event.given.clone(),
            number(&self.parameters.mt)?, number(&self.parameters.mh)?, number(&mu_squared)?,
            n_light.into(), if contribution == Contribution::FullVirtual { 1 } else { 0 }, digits,
        );
        ask.summed = true;
        if c == Calculation::Tree {
            let (value, error, input) = digits::tree(&ask).map_err(refused)?;
            return Ok((rows.iter().map(|_| vec![two_loop::Coefficient { power: 0, value, error: error + input, zero: false }]).collect(), None));
        }
        let answer = digits::evaluate(&ask).map_err(refused)?;
        // The poles of two loops are in units of alpha_s/(4 pi) already, the others contain 1/(16 pi^2) per loop.
        let unit = <Wide as Real>::pi() * <Wide as Real>::pi() * Wide::from_i64(16);
        let found: Result<Vec<Coefficients>> = rows.iter().map(|(t, name)| {
            let loops = if matches!(c, Calculation::GluonPoles | Calculation::LightPoles) { 0 } else { r.terms[*t].base.loops() };
            let factor = (0..loops).fold(Wide::one(), |f, _| f * unit);
            let s = answer.sums.iter().find(|s| s.name == *name).ok_or_else(|| Error::Internal(format!("no sum {name} in the answer")))?;
            Ok((0..s.value.len()).map(|o| two_loop::Coefficient {
                power: s.first + o as i32,
                value: s.value[o].re * factor,
                error: (s.error[o] + s.input[o]) * factor.to_f64(),
                zero: s.zero[o],
            }).collect())
        }).collect();
        Ok((found?, None))
    }

    fn light_finite(&self, event: &Event, rows: &[(usize, &'static str)], digits: u32) -> Result<Vec<Coefficients>> {
        use quark_nl1::api::{self, Refusal as R};
        let line = match &event.given {
            Given::Line(l) => l.clone(),
            Given::Momenta(_) => event.point.line(60.max(digits as usize + 16)).map_err(Error::Kinematics)?,
        };
        // Without digits the program aims at 1e-7.
        let x = api::evaluate(&line, (digits > 7).then_some(digits)).map_err(|e| match e {
            R::Event(m) => Error::Kinematics(m),
            e => Error::Accuracy(e.to_string()),
        })?;
        let pi = <Wide as Real>::pi();
        let unit = pi * pi * Wide::from_i64(16);
        // The program has m_t = 173.3; the result is proportional to m_t^-2 at fixed invariants.
        let mass = Rational::from((1733, 10)) / &self.parameters.mt;
        let factor = unit * unit * number(&Rational::from(&mass * &mass))?.value;
        rows.iter().map(|(_, name)| {
            let q = x.results.iter().find(|q| q.name == *name).ok_or_else(|| Error::Internal(format!("no result {name} in the answer")))?;
            let error: f64 = q.error.parse().map_err(|_| Error::Internal(format!("the error of {name} is not a number")))?;
            // The subtraction takes the poles out.
            let poles = (-4..0).map(|power| two_loop::Coefficient { power, value: Wide::from_i64(0), error: 0.0, zero: true });
            let finite = two_loop::Coefficient { power: 0, value: Wide::parse(&q.value) * factor, error: error * factor.to_f64(), zero: false };
            Ok(poles.chain([finite]).collect())
        }).collect()
    }
}

/// The scale of a point, if one is given.
fn scale(r: &Request, i: usize) -> Option<&Rational> {
    if r.mu_r.len() > 1 { r.mu_r.get(i) } else { r.mu_r.first() }
}

fn number(x: &Rational) -> Result<Number> {
    Number::parse(&fraction(x)).map(|n| Number { half: 0.0, ..n }).map_err(Error::InvalidInput)
}

fn refused(e: Refusal) -> Error {
    match e {
        Refusal::Input(m) => Error::Kinematics(m),
        Refusal::Singular(m) => Error::Kinematics(format!("numerically degenerate: {m}")),
        e => Error::Accuracy(e.to_string()),
    }
}

/// `s12, t13, t14, t23, t24` over m_t^2, with the beams in the order of the request.
fn invariants(p: &Point, channel: Channel) -> [f64; 5] {
    let m2 = p.top * p.top;
    let t = |i: usize, j: usize| (Wide::one() - Wide::from_i64(2) * mdot(&p.momenta[i], &p.momenta[j]) / m2).to_f64();
    let (a, b) = if channel == Channel::QuarksExchanged { (1, 0) } else { (0, 1) };
    [1.0 - t(0, 1), t(a, 2), t(a, 3), t(b, 2), t(b, 3)]
}

/// The same as fractions, from momenta: rounded far below the precision.
fn exact_invariants(p: &Point, digits: u32) -> Result<[Rational; 5]> {
    let line = p.line(60.max(digits as usize + 16)).map_err(Error::Kinematics)?;
    let x: Vec<Rational> = line.split(' ').skip(1).take(5).map(exact).collect::<Result<_>>()?;
    x.try_into().map_err(|_| Error::Internal("an event line has not five invariants".into()))
}

#[cfg(test)]
mod tests;
