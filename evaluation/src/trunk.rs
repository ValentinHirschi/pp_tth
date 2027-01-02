//! The package `twoloop_live` behind [`TwoLoop`]: an event to its types, and its lines to terms. Only with the feature `two-loop`.
//!
//! What it gives are bare lines, each the coefficient of a power of N, n_l and n_h; a term is a sum of them.
use crate::error::{Error, Result};
use crate::monitor::Monitor;
use crate::terms::{Base, Channel, Scheme, Term};
use crate::two_loop::{Coefficient, Request, State, TwoLoop};
use oneloop_live::num::{Real, Wide};
use rug::{Float, Rational, float::Constant, ops::Pow};
use std::collections::BTreeMap;
use std::path::PathBuf;
use std::sync::{Arc, Mutex};
use twoloop_live::chart::Kind;
use twoloop_live::sum::{Part, Series, by_part};
use twoloop_live::{self as live, CancellationToken, Chart, Event, Options, RunContext, calculator};

/// The switch: true only when the numbers of complete terms have been compared with the stored results. Before that
/// - `charts` must also know which charts make a channel complete and refuse if one is missing; no list of them exists yet;
/// - the remaining schemes and the squares of one loop need nothing from here.
pub const COMPARED: bool = false;

/// Folder with one folder per chart, each with its `chart.json`.
pub const DATA: &str = "PP_TTH_TWO_LOOP_DATA";

const BITS: u32 = 400;

#[derive(Default)]
pub struct Trunk {
    /// The charts of a channel, read once.
    charts: Mutex<BTreeMap<live::Channel, Arc<Vec<Chart>>>>,
}

impl TwoLoop for Trunk {
    fn state(&self, term: &Term, channel: Channel, scheme: Scheme) -> State {
        if !COMPARED {
            return State::NotThereYet(format!(
                "{} for {} is not there yet: the package twoloop_live is connected, but none of its numbers has been compared with a stored result",
                term.name(),
                channel.name()
            ));
        }
        if scheme != Scheme::Bare || term.base != Base::TwoLoopTree {
            return State::NotThereYet(format!("{} for {} is there only in the scheme \"bare\" so far", term.name(), channel.name()));
        }
        State::There
    }

    fn evaluate(&self, r: &Request, monitor: &Monitor) -> Result<Vec<Vec<Coefficient>>> {
        let p = r.parameters;
        if Rational::from(&p.mh / &p.mt) != Rational::from((1250, 1733)) {
            return Err(Error::Unsupported("the complete two-loop part exists only for m_H/m_t = 1250/1733 (125 and 173.3 GeV)".into()));
        }
        if *r.mu_squared != Rational::from(&p.mt * &p.mt) {
            return Err(Error::Unsupported("the complete two-loop part exists only for mu_r = m_t".into()));
        }
        let charts = self.charts(if r.channel == Channel::Gluons { live::Channel::Gluons } else { live::Channel::Quarks })?;
        let [start, second_start] = nodes(&charts)?;
        let event = Event::new(r.invariants.clone(), p.mt.clone()).map_err(refused)?;
        let options = Options {
            // The fit in eps and the cancellation between the integrals take about 16 digits.
            integral_digits: ((-r.precision.log10()).ceil() as u32 + 18).max(Options::default().integral_digits),
            threads: r.threads,
            start: Some(start),
            second_start: Some(second_start),
            unguarded: false,
            accuracy: (r.precision * 0.1).min(Options::default().accuracy),
        };
        let context = RunContext { cancellation: CancellationToken::from_flag(monitor.flag().clone()), ..RunContext::default() };
        let evaluations = calculator::evaluate(&charts, &event, &options, &context).map_err(refused)?;
        let parts = by_part(&evaluations);
        r.terms.iter().map(|t| combine(&parts, t, p.n_light)).collect()
    }
}

impl Trunk {
    fn charts(&self, channel: live::Channel) -> Result<Arc<Vec<Chart>>> {
        let mut known = self.charts.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(x) = known.get(&channel) {
            return Ok(x.clone());
        }
        let folder = std::env::var_os(DATA).map(PathBuf::from).ok_or_else(|| Error::MissingData(format!("{DATA} does not name the folder with the charts of two loops")))?;
        let missing = |e: std::io::Error| Error::MissingData(format!("{}: {e}", folder.display()));
        let mut names: Vec<PathBuf> = std::fs::read_dir(&folder).map_err(missing)?.filter_map(|x| Some(x.ok()?.path())).filter(|x| x.join("chart.json").is_file()).collect();
        names.sort();
        let all = names.iter().map(Chart::load).collect::<live::Result<Vec<_>>>().map_err(refused)?;
        let charts: Vec<Chart> = all.into_iter().filter(|c| c.description().channel == channel).collect();
        if charts.is_empty() {
            return Err(Error::MissingData(format!("{} has no chart of this channel", folder.display())));
        }
        Ok(known.entry(channel).or_insert(Arc::new(charts)).clone())
    }
}

/// Two stored events that all charts have: the integrals come from both, and must agree.
fn nodes(charts: &[Chart]) -> Result<[String; 2]> {
    let first = charts.first().map_or(&[][..], |c| &c.description().nodes[..]);
    let mut common = first.iter().filter(|n| charts.iter().all(|c| c.description().nodes.contains(n)));
    match (common.next(), common.next()) {
        (Some(a), Some(b)) => Ok([a.clone(), b.clone()]),
        _ => Err(Error::MissingData("the charts have not two stored events in common".into())),
    }
}

/// A term from the parts: N = 3, `n_light` flavours and one top loop put in where the term does not ask for a power.
/// `1/(16 pi^2)` per loop, which the lines contain, is taken out.
fn combine(parts: &BTreeMap<Part, Series>, term: &Term, n_light: u32) -> Result<Vec<Coefficient>> {
    let fits = |asked: Option<u8>, there: u8| asked.is_none_or(|n| n == there);
    let pi = Float::with_val(BITS, Constant::Pi);
    let unit = Float::with_val(BITS, Float::with_val(BITS, pi.square()) * 16).square();
    let (low, high) = term.powers();
    let mut sums: Vec<(Float, f64)> = (low..=high).map(|_| (Float::new(BITS), 0.0)).collect();
    let mut found = false;
    for (part, series) in parts {
        let wanted = part.kind == Kind::TwoLoopTree && fits(term.light, part.light_loops) && fits(term.heavy, part.heavy_loops);
        if !wanted || term.colours.is_some_and(|c| i32::from(c) != part.power_of_n) {
            continue;
        }
        found = true;
        let mut weight = unit.clone();
        if term.colours.is_none() { weight *= Float::with_val(BITS, 3).pow(part.power_of_n); }
        if term.light.is_none() { weight *= n_light.pow(part.light_loops.into()); }
        for (k, (sum, error)) in sums.iter_mut().enumerate() {
            let order = (low + k as i32 - live::laurent::LOWEST) as usize;
            *sum += Float::with_val(BITS, series.values[order].real() * &weight);
            *error += series.errors[order] * weight.to_f64();
        }
    }
    if !found {
        return Err(Error::Unsupported(format!("no graph contributes to {}", term.name())));
    }
    Ok(sums.iter().enumerate().map(|(k, (x, error))| Coefficient { power: low + k as i32, value: Wide::parse(&x.to_string_radix(10, Some(110))), error: *error, zero: false }).collect())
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
    use rug::Complex;

    fn part(kind: Kind, heavy_loops: u8, light_loops: u8, power_of_n: i32, size: f64) -> (Part, Series) {
        // eps^-4 ... eps^0: size, 2 size, ... with an imaginary part that must not be seen
        let values = (1..=5).map(|k| Complex::with_val(BITS, (size * f64::from(k), 1e9))).collect();
        (Part { channel: live::Channel::Gluons, kind, heavy_loops, light_loops, power_of_n }, Series { values, errors: vec![1e-10 * size.abs(); 5], lines: 1 })
    }

    #[test]
    fn terms_are_the_right_sums_of_lines() {
        let parts = BTreeMap::from([
            part(Kind::TwoLoopTree, 0, 0, 2, 1.0), part(Kind::TwoLoopTree, 0, 0, -2, 9.0), part(Kind::TwoLoopTree, 1, 0, 0, 100.0),
            part(Kind::TwoLoopTree, 0, 1, 1, 1000.0), part(Kind::TwoLoopTree, 0, 2, 0, 1e4), part(Kind::OneLoopSquared, 0, 0, 2, 1e6),
        ]);
        let unit = (16.0 * std::f64::consts::PI.powi(2)).powi(2);
        for (term, powers, first) in [
            ("2Re(2loop tree*)[nl^0 nh^0 N^2]", (-4, 0), 1.0),
            ("2Re(2loop tree*)[nl^0 nh^0 N^-2]", (-4, 0), 9.0),
            ("2Re(2loop tree*)[nl^0 nh^0]", (-4, 0), 9.0 + 1.0),
            ("2Re(2loop tree*)[nl^0]", (-4, 0), 10.0 + 100.0),
            ("2Re(2loop tree*)[nl^0 poles]", (-4, -1), 110.0),
            ("2Re(2loop tree*)", (-4, 0), 110.0 + 5.0 * 3000.0 + 25.0 * 1e4),
        ] {
            let x = combine(&parts, &Term::parse(term).unwrap(), 5).unwrap();
            assert_eq!((x[0].power, x.last().unwrap().power), powers, "{term}");
            for (k, v) in x.iter().enumerate() {
                let expected = first * (k + 1) as f64 * unit;
                assert!((v.value.to_f64() - expected).abs() < 1e-14 * expected, "{term}: {} and {expected}", v.value.to_f64());
                assert!((v.error - 1e-10 * first * unit).abs() < 1e-20 * unit * first, "{term}");
            }
        }
        // A power that no graph has is no silent zero.
        assert!(combine(&parts, &Term::parse("2Re(2loop tree*)[nl^0 nh^0 N^4]").unwrap(), 5).is_err());
    }

    #[test]
    fn nothing_is_given_before_the_comparison() {
        for scheme in Scheme::ALL {
            assert!(matches!(Trunk::default().state(&Term::parse("loop2_tree").unwrap(), Channel::Gluons, scheme), State::NotThereYet(_)));
        }
    }
}
