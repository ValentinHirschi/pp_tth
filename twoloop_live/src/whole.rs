//! A whole channel at an event in one call, or its parts with chosen closed loops: everything that
//! belongs to it is calculated, compared with the list of its parts and with the predicted poles,
//! and given bare, renormalised or as the finite remainder, at any scale.
use crate::calculator::{self, Again, Call, Watching};
use crate::chart::{Channel, Chart, Evaluation, Options};
use crate::common::parallel;
use crate::error::{Error, Result};
use crate::finite::Finite;
use crate::integrals::TransportReport;
use crate::kinematics::Event;
use crate::known::{Known, KnownSum, known};
use crate::paths::Paths;
use crate::poles::{self, Pole};
use crate::stored::Library;
use crate::{parts, sum};
use rustflow::RunContext;
use std::collections::{BTreeMap, BTreeSet};
use twoloop_data::compared::Version;
use std::time::Instant;
pub use twoloop_scheme::{Form, ORDERS, Value};
use twoloop_scheme::{Interference, LowerOrders, Row};

/// Closed loops of a part: of massless quarks, and of top quarks.
pub type Loops = (u8, u8);

/// All that exist at two loops.
pub const ALL: [Loops; 6] = [(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (2, 0)];

/// The parts that [`known`] gives, renormalised and with the infrared poles subtracted, at
/// `mu = m_t` and as a sum at `N = 3`: loops, which call, and the name there.
fn from_elsewhere(channel: Channel) -> &'static [(Loops, Known, &'static str)] {
    match channel {
        Channel::Gluons => &[((2, 0), Known::LightSquared, "born_two_loop_hard")],
        Channel::Quarks => &[
            ((2, 0), Known::LightSquared, "born_two_loop_hard"),
            ((1, 0), Known::QuarkLight, "interference_light"),
            ((1, 1), Known::QuarkLight, "interference_light_heavy"),
        ],
    }
}

/// CPU seconds of the program by step, and its largest memory.
#[derive(Debug, Clone, Default, serde::Serialize)]
pub struct Cost {
    pub load: f64,
    pub products: f64,
    pub known: f64,
    /// Transports and charts.
    pub charts: f64,
    pub elapsed_seconds: f64,
    pub peak_gib: f64,
}

impl Cost {
    pub fn cpu_seconds(&self) -> f64 {
        self.load + self.products + self.known + self.charts
    }
}

/// What is asked for.
#[derive(Clone, Copy)]
pub struct Ask<'a> {
    pub channel: Channel,
    pub loops: &'a BTreeSet<Loops>,
    /// The library with all its values of eps, if the other one has a part of them ([`Library::one_set`])
    /// and charts that spoil the accuracy may take the rest.
    pub fuller: Option<&'a Library>,
}

/// What a call found.
pub struct Whole {
    pub channel: Channel,
    pub loops: BTreeSet<Loops>,
    /// Charts and products, bare; only lines of the wanted loops.
    pub evaluations: Vec<Evaluation>,
    /// The parts of other crates.
    pub known: Vec<(Known, Vec<KnownSum>)>,
    /// With the errors as estimated, not raised.
    pub poles: Vec<Pole>,
    /// The errors of all numbers are multiplied by this, see [`poles::raise`].
    pub raised: f64,
    /// Names of refused charts, and why: there is no number then, but the finished parts.
    pub refused: Vec<(String, String)>,
    /// Why no number can be used: a part is missing or double, or the poles are wrong.
    pub unsound: Vec<String>,
    /// What was asked for and not reached; the numbers are there with their errors.
    pub not_met: Vec<String>,
    /// Charts that kept the channel from its accuracy and were calculated once more.
    pub again: Vec<Again>,
    /// The data; `None` without a library.
    pub data: Option<Version>,
    pub cost: Cost,
    lower: LowerOrders,
    top_mass: f64,
}

/// Number of light flavours for the measure of the accuracy.
const FLAVOURS: u32 = 5;

/// A part of the two-loop interference `2 sum conj(M0) M2`, summed over spins and colours.
#[derive(Debug, Clone, Copy)]
pub struct Part {
    pub loops: Loops,
    /// `None`: known only as the sum at `N = 3`.
    pub power_of_n: Option<i32>,
    /// From `eps^-4` to `eps^0`, in GeV^-2, with `(16 pi^2)^-2` inside.
    pub values: [Value; ORDERS],
}

/// CPU seconds of the program so far and its largest memory in GiB, as Linux tells them.
pub fn used() -> (f64, f64) {
    let read = |name: &str| std::fs::read_to_string(format!("/proc/self/{name}")).unwrap_or_default();
    let stat = read("stat");
    // User and system time in hundredths of a second, after the name in brackets.
    let ticks = stat.rsplit(')').next().unwrap_or_default().split_whitespace().skip(11).take(2);
    let cpu = ticks.filter_map(|x| x.parse::<f64>().ok()).sum::<f64>() / 100.0;
    let status = read("status");
    let peak = status.lines().find_map(|l| l.strip_prefix("VmHWM:")?.split_whitespace().next()?.parse::<f64>().ok());
    (cpu, peak.unwrap_or(0.0) / 1048576.0)
}

/// Charts by name, read side by side: a few need an elimination here.
pub fn load(library: &Library, names: &[(String, String)], threads: usize) -> Result<Vec<Chart>> {
    parallel(threads.clamp(1, names.len().max(1)), names.len(), |i| library.chart(&names[i].0, &names[i].1)).into_iter().collect()
}

/// Everything of a channel with the wanted closed loops. The cheap parts come first: if one of
/// them is refused, nothing dear is lost. `options.accuracy` is that of the finite remainder
/// ([`Finite::goal`]), which can be much smaller than the bare sum.
///
/// Nothing that was made is thrown away: what is not good is named in `unsound` and `not_met`.
pub fn evaluate(library: &Library, ask: &Ask, event: &Event, options: &Options, context: &RunContext) -> Result<Whole> {
    let Ask { channel, loops, fuller } = *ask;
    let begin = Instant::now();
    let step = |name: &str| {
        if let Some(Watching(watch)) = &options.watch {
            watch.step(name);
        }
        context.cancellation.check()
    };
    let mut cost = Cost::default();
    let mut last = used().0;
    let mut spent = || {
        let now = used().0;
        now - std::mem::replace(&mut last, now)
    };
    let wanted = |light: u8, heavy: u8| loops.contains(&(light, heavy));
    step("reading the data")?;
    let mut names = vec![];
    for (c, name) in library.names().filter(|n| n.0 == channel.name()) {
        if library.entry(c, name)?.lines.iter().any(|l| wanted(l.light_loops, l.heavy_loops)) {
            names.push((c.to_owned(), name.to_owned()));
        }
    }
    // Data that are missing or damaged are found here and not after the other work.
    library.check_nodes()?;
    let charts = load(library, &names, options.threads)?;
    calculator::plan(&charts, event, options)?;
    cost.load = spent();
    let elsewhere = from_elsewhere(channel);
    let mut evaluations = vec![];
    // Only loops that no graph has need no products.
    if loops.iter().any(|l| !elsewhere.iter().any(|e| e.0 == *l)) {
        step("products of one-loop integrals")?;
        evaluations.push(library.factors(channel)?.evaluate(event, options.threads, 0.1 * options.accuracy, context)?);
    }
    cost.products = spent();
    let mut others: Vec<(Known, Vec<KnownSum>)> = vec![];
    for (_, part, _) in elsewhere.iter().filter(|e| loops.contains(&e.0)) {
        if !others.iter().any(|o| o.0 == *part) {
            step(if *part == Known::QuarkLight { "one light-quark loop" } else { "two light-quark loops" })?;
            others.push((*part, known(*part, channel, event, 5, 10)?));
        }
    }
    cost.known = spent();
    step("charts")?;
    let keep = |evaluations: &mut [Evaluation]| {
        for evaluation in evaluations {
            evaluation.lines.retain(|l| wanted(l.name.light_loops, l.name.heavy_loops));
        }
    };
    let mut call = Call::new(event, options, context)?;
    call.fuller = fuller;
    let (mut made, mut kept, mut refused) = (vec![], vec![], vec![]);
    if options.require_guarded {
        // What is refused for its ways is refused for all charts alike, so the first one ends it.
        made = calculator::evaluate_once(&charts, &call)?;
        kept.extend(&charts);
    } else {
        for (chart, found) in charts.iter().zip(calculator::evaluate_once_each(&charts, &call)?) {
            match found {
                Ok(found) => {
                    made.push(found);
                    kept.push(chart);
                }
                // Without a single chart there is no answer.
                Err(error) if refused.len() + 1 == charts.len() => return Err(error),
                Err(error) => refused.push((chart.description().name.clone(), error.to_string())),
            }
        }
        context.cancellation.check()?;
    }
    let single = made.len();
    made.extend(evaluations);
    keep(&mut made);
    let mut all = Whole::of(channel, event, loops, made, others)?;
    all.refused = refused;
    all.data = Some(library.version().clone());
    // Errors that the poles show to be too small have to be smaller by as much.
    let goal = |all: &Whole| -> Result<f64> {
        let raised = poles::raise(&poles::compare(channel, event, &all.evaluations)?, options.accuracy);
        Ok(all.finite(FLAVOURS)?.allowed_in_the_sum(options.accuracy) / raised)
    };
    // Without all charts there is no result, and nothing is repeated.
    if all.refused.is_empty() {
        let goal = goal(&all).ok();
        let allowed = |_, sum: &sum::Series| goal.unwrap_or(options.accuracy * sum::size(sum));
        all.again = calculator::repeat(&kept, &call, &mut all.evaluations[..single], &allowed)?;
        keep(&mut all.evaluations);
    }
    cost.charts = spent();
    step("poles")?;
    if let Some((name, why)) = all.refused.first() {
        all.unsound.push(format!("{} of {} charts of {channel:?} gave no result, so there is no sum; the other charts are finished. The chart {name}: {why}", all.refused.len(), charts.len()));
    }
    let faults = parts::faults_of_graphs(channel, &all.evaluations, &wanted);
    all.unsound.extend(faults.iter().map(|f| format!("the channel {channel:?} is not complete, its sum cannot be used: {f}")));
    if all.evaluations.iter().any(|e| !e.lines.is_empty()) {
        all.poles = poles::compare(channel, event, &all.evaluations)?;
        // Of a channel that is not complete the poles must differ: that says nothing new.
        if let Some(bad) = all.poles.iter().find(|p| !p.agrees(options.accuracy)).filter(|_| all.unsound.is_empty()) {
            all.unsound.push(format!("the poles of the sum are not the predicted ones, no number of this channel can be used: {bad:?}"));
        }
    }
    all.raised = poles::raise(&all.poles, options.accuracy);
    if all.unsound.is_empty() {
        let found = all.finite(FLAVOURS)?;
        let goal = found.goal(options.accuracy).0;
        if !(found.error <= goal) {
            all.not_met.push(format!("the finite remainder of {channel:?} is {:.6e} with an error of {:.1e}, asked for {goal:.1e}{}", found.value, found.error, if found.error > 2.0 * found.cut { inherited(&all.evaluations) } else { String::new() }));
        }
    }
    (cost.elapsed_seconds, cost.peak_gib) = (begin.elapsed().as_secs_f64(), used().1);
    all.cost = cost;
    Ok(all)
}

/// Which charts bring errors that were in the stored values already and grew on the way, and what can help. Empty if
/// the chart with the largest error has it from elsewhere. The end of the series in eps does not count here.
fn inherited(evaluations: &[Evaluation]) -> String {
    let mut all: Vec<(f64, &Evaluation)> = evaluations.iter().map(|e| (sum::cut_and_rest([e]).1, e)).collect();
    all.sort_by(|a, b| b.0.total_cmp(&a.0));
    let old = |e: &Evaluation| {
        let largest = |of: &dyn Fn(&TransportReport) -> f64| e.transports.iter().map(of).fold(0.0, f64::max);
        largest(&|t| t.inherited_error) > largest(&|t| t.own_error)
    };
    let Some((most, _)) = all.first().filter(|x| old(x.1)) else { return String::new() };
    let named: Vec<&Evaluation> = all.iter().filter(|x| x.0 >= 0.1 * most && old(x.1)).map(|x| x.1).take(4).collect();
    let starts: BTreeSet<&str> = named.iter().flat_map(|e| &e.transports).filter_map(|t| t.start.split(' ').next()).collect();
    let list = |x: &mut dyn Iterator<Item = &str>| x.collect::<Vec<_>>().join(", ");
    format!(
        "; most of it is inherited from the stored point ({}) and grew on the way, in the charts {}: another stored point can be better, \
         for example the start \"next nearest\"",
        list(&mut starts.into_iter()), list(&mut named.iter().map(|e| e.chart.as_str()))
    )
}

/// The poles alone, predicted from one loop without any chart: bare or renormalised. `eps^0` is zero
/// there and means nothing.
pub fn predicted_poles(channel: Channel, event: &Event, form: Form, mu: f64) -> Result<Vec<Part>> {
    let lower = poles::lower_orders(channel, event)?;
    let bare = lower.bare_poles(mu).map_err(poles::failed)?;
    let mut found = lower.convert(&bare, (Form::Bare, mu), (form, mu)).map_err(poles::failed)?;
    let added = lower.additions(form, mu).map_err(poles::failed)?;
    for (row, values) in &mut found.0 {
        for k in 0..ORDERS {
            // Both numbers are rounded to doubles before they are added.
            let size = |x: &Interference| x.0.get(row).map_or(0.0, |v| v[k].re.hypot(v[k].im));
            values[k].error = (4.0 * f64::EPSILON + lower.miss()) * (size(&bare) + size(&added));
        }
        values[ORDERS - 1] = Value::default();
    }
    Ok(by_power(&found))
}

/// Both colour orders of the Born amplitude of the gluons added.
fn by_power(x: &Interference) -> Vec<Part> {
    let mut sums: BTreeMap<(Loops, i32), [Value; ORDERS]> = BTreeMap::new();
    for (row, values) in &x.0 {
        let sum = sums.entry(((row.n_l, row.n_h), row.power_of_n)).or_default();
        for (s, v) in sum.iter_mut().zip(values) {
            *s = Value { re: s.re + v.re, im: s.im + v.im, error: s.error + v.error };
        }
    }
    sums.into_iter().map(|((loops, n), values)| Part { loops, power_of_n: Some(n), values }).collect()
}

impl Whole {
    /// From parts that were calculated elsewhere, without a test.
    pub(crate) fn of(channel: Channel, event: &Event, loops: &BTreeSet<Loops>, evaluations: Vec<Evaluation>, known: Vec<(Known, Vec<KnownSum>)>) -> Result<Self> {
        let lower = poles::lower_orders(channel, event)?;
        let (loops, top_mass) = (loops.clone(), event.top_mass.to_f64());
        Ok(Self { channel, loops, evaluations, known, poles: vec![], raised: 1.0, refused: vec![], unsound: vec![], not_met: vec![], again: vec![], data: None, cost: Cost::default(), lower, top_mass })
    }

    /// The number for the user: the finite remainder at the scale `m_t`, averaged, of the parts that were asked for.
    pub fn finite(&self, light_flavours: u32) -> Result<Finite> {
        let mut cut = poles::cut(self.channel, &self.evaluations)?;
        cut.values_mut().for_each(|c| *c *= self.raised);
        Ok(Finite::of(self.channel, light_flavours, &self.parts(Form::Subtracted, self.top_mass)?, &cut))
    }

    /// All parts in a form and at a scale in GeV, or why there is no number.
    pub fn parts(&self, form: Form, mu: f64) -> Result<Vec<Part>> {
        if let Some(why) = self.unsound.first() {
            return Err(Error::Accuracy(why.clone()));
        }
        let bare = poles::interference(self.channel, &self.evaluations)?;
        let top = self.top_mass;
        let mut out = by_power(&self.lower.convert(&bare, (Form::Bare, top), (form, mu)).map_err(poles::failed)?);
        out.iter_mut().flat_map(|p| &mut p.values).for_each(|v| v.error *= self.raised);
        for (loops, part, name) in from_elsewhere(self.channel).iter().filter(|e| self.loops.contains(&e.0)) {
            let sums = self.known.iter().find(|k| k.0 == *part).map(|k| &k.1[..]).unwrap_or_default();
            let (value, error) = finite_order(sums, name)?;
            out.push(Part { loops: *loops, power_of_n: None, values: moved(&self.lower, *loops, value, error, top, form, mu)? });
        }
        Ok(out)
    }

    /// What is known of the ways on which the integrals came to the event.
    pub fn paths(&self) -> Paths {
        Paths::of(&self.evaluations)
    }

    /// Different transports of integrals; at a stored event itself there are none.
    pub fn ways(&self) -> usize {
        let all = self.evaluations.iter().flat_map(|e| &e.transports).filter(|t| t.steps > 0);
        all.map(|t| &t.start).collect::<BTreeSet<_>>().len()
    }

    /// Names of the stored events that the integrals come from.
    pub fn starts(&self) -> BTreeSet<&str> {
        self.evaluations.iter().flat_map(|e| &e.transports).filter_map(|t| t.start.split(' ').next()).collect()
    }
}

/// The value at `eps^0` of one sum of [`known`].
pub(crate) fn finite_order(sums: &[KnownSum], name: &str) -> Result<(f64, f64)> {
    let missing = || Error::Internal(format!("no eps^0 in {name}"));
    let sum = sums.iter().find(|s| s.name == name).ok_or_else(missing)?;
    let place = usize::try_from(-sum.first).map_err(|_| missing())?;
    let (value, error) = sum.values.get(place).zip(sum.errors.get(place)).ok_or_else(missing)?;
    Ok((value[0], error + f64::EPSILON * value[0].abs()))
}

/// A finite remainder at the scale `from`, known as the sum at `N = 3`, in another form or at
/// another scale. What is added follows from the lower orders alone and not from the two-loop number, so
/// it can be calculated for rows that are zero, and summed.
fn moved(lower: &LowerOrders, loops: Loops, value: f64, error: f64, from: f64, form: Form, mu: f64) -> Result<[Value; ORDERS]> {
    let rows = lower.bare_poles(from).map_err(poles::failed)?.0.into_keys();
    let rows = rows.chain(lower.additions(Form::Subtracted, from).map_err(poles::failed)?.0.into_keys());
    let zero: BTreeMap<Row, [Value; ORDERS]> = rows.filter(|r| (r.n_l, r.n_h) == loops).map(|r| (r, Default::default())).collect();
    let change = lower.convert(&Interference(zero), (Form::Subtracted, from), (form, mu)).map_err(poles::failed)?;
    let mut out = [Value::default(); ORDERS];
    for (row, values) in &change.0 {
        let factor = 3f64.powi(row.power_of_n);
        for (sum, v) in out.iter_mut().zip(values) {
            sum.re += factor * v.re;
            sum.im += factor * v.im;
            sum.error += 4.0 * f64::EPSILON * factor * v.re.hypot(v.im);
        }
    }
    out[ORDERS - 1].re += value;
    out[ORDERS - 1].error += error;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rug::Rational;

    fn event() -> Event {
        let invariants = ["12", "-147/50", "-19/5", "-399/100", "-73/25"].map(|x| x.parse().unwrap());
        Event::new(invariants, Rational::from((1733, 10))).unwrap()
    }

    /// The charts whose errors came with the stored values are named, and only if they are the worst.
    #[test]
    fn inherited_errors_are_named() {
        use crate::chart::{Kind, Line, LineName};
        let report = |own: f64, old: f64| -> TransportReport {
            serde_json::from_value(serde_json::json!({
                "start": "N600 M1 Identity e701", "seconds": 0.0, "cpu_seconds": 0.0, "samples": 1, "cells": 1, "steps": 1, "own_error": own,
                "inherited_error": old, "close_poles": "", "error_growth": "", "way": "converged", "start_ways": [], "start_guarded": false,
                "guarded": false, "saved": false
            })).unwrap()
        };
        let chart = |name: &str, error: f64, own: f64, old: f64| Evaluation {
            chart: name.into(),
            channel: Channel::Gluons,
            lines: vec![Line {
                name: LineName { graph: "D1".into(), kind: Kind::TwoLoopTree, power_of_n: 0, heavy_loops: 0, light_loops: 0, born_order: None },
                values: vec![rug::Complex::with_val(100, 1); ORDERS],
                errors: vec![error; ORDERS],
                cut: vec![], second_start_difference: None, points: None,
            }],
            transports: vec![report(own, old)],
            guarded: false,
            seconds_numerators: 0.0,
            seconds_coefficients: 0.0,
            doubles: 3,
            seconds_total: 0.0,
            cpu_seconds: 0.0,
            around: None,
        };
        let (a, b, small) = (chart("A", 1e-3, 1e-30, 1e-16), chart("B", 2e-3, 1e-28, 1e-13), chart("C", 1e-9, 1e-30, 1e-16));
        let text = inherited(&[a.clone(), b, small]);
        assert!(text.contains("stored point (N600)") && text.contains("charts B, A:") && text.contains("next nearest"), "{text}");
        assert!(inherited(&[a, chart("D", 1e-2, 1e-10, 1e-20)]).is_empty());
    }

    /// The part with two light loops is known in every form from another crate, by another way.
    #[test]
    fn a_finite_remainder_gives_back_the_bare_and_the_renormalised_sum() {
        let event = event();
        for channel in [Channel::Gluons, Channel::Quarks] {
            let lower = poles::lower_orders(channel, &event).unwrap();
            let sums = known(Known::LightSquared, channel, &event, 5, 12).unwrap();
            let (value, error) = finite_order(&sums, "born_two_loop_hard").unwrap();
            for (form, name) in [(Form::Bare, "born_two_loop_bare"), (Form::Renormalised, "born_two_loop_renormalized"), (Form::Subtracted, "born_two_loop_hard")] {
                let found = moved(&lower, (2, 0), value, error, 173.3, form, 173.3).unwrap();
                let stored = sums.iter().find(|s| s.name == name).unwrap();
                let size = stored.values.iter().map(|v| v[0].abs()).fold(0.0, f64::max);
                for (k, v) in found.iter().enumerate() {
                    let place = k as i32 - 4 - stored.first;
                    let wanted = usize::try_from(place).ok().and_then(|p| stored.values.get(p)).map_or(0.0, |v| v[0]);
                    assert!((v.re - wanted).abs() < 1e-11 * size, "{channel:?} {name} eps^{}: {} and {wanted}", k as i32 - 4, v.re);
                }
            }
        }
    }

    /// From m_t to another scale and back, and at once or over a scale between.
    #[test]
    fn scales_can_be_changed_in_steps() {
        let event = event();
        for (channel, loops) in [(Channel::Quarks, (1, 0)), (Channel::Quarks, (1, 1)), (Channel::Gluons, (2, 0))] {
            let lower = poles::lower_orders(channel, &event).unwrap();
            let at = |value: f64, from: f64, to: f64| moved(&lower, loops, value, 0.0, from, Form::Subtracted, to).unwrap()[ORDERS - 1].re;
            let far = at(1e-7, 173.3, 346.6);
            assert!((at(far, 346.6, 173.3) - 1e-7).abs() < 1e-18);
            let between = at(at(1e-7, 173.3, 250.0), 250.0, 346.6);
            assert!((between - far).abs() < 1e-17 && (far - 1e-7).abs() > 1e-10, "{far:e} {between:e}");
        }
    }

    /// The predicted poles of the renormalised sum vanish after the subtraction.
    #[test]
    fn predicted_poles_vanish_after_the_subtraction() {
        let event = event();
        for channel in [Channel::Gluons, Channel::Quarks] {
            let size = |form| {
                let parts = predicted_poles(channel, &event, form, 200.0).unwrap();
                parts.iter().flat_map(|p| p.values).map(|v| v.re.abs()).fold(0.0, f64::max)
            };
            assert!(size(Form::Subtracted) < 1e-12 * size(Form::Renormalised));
        }
    }
}
