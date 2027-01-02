//! Coefficients from the stored order of the elimination, replayed with numbers of three to five
//! doubles. The way for all gluon and quark charts.
use crate::coefficients::{CoefficientSource, Coefficients};
use crate::common::parallel;
use crate::equations::Index;
use crate::error::{Error, Result};
use crate::kinematics::{Event, Placement, higgs_mass_squared};
use crate::numerators::{Numerator, sums_at};
use crate::replay::{Fault, Point, Record, Request};
use rug::Rational;
use rustflow::RunContext;
use std::collections::HashMap;
use std::io::Read;
use std::time::Instant;

/// A sum of integrals. Every one has a factor `c[0] + c[1] s_1 + .. + c[5] s_5` with the five
/// invariants of the event, in units of the squared top mass, after the exchange of momenta to
/// the chart of the record; so all crossings of a family have the same combinations.
pub type Combination = Vec<(Index, [i32; 6])>;

pub struct Replayed {
    numerators: Vec<Numerator>,
    /// Wanted in terms of the masters too, after the numerators.
    combinations: Vec<Combination>,
    record: Record,
    placement: Placement,
    /// Place of every master of the chart in the record.
    places: Vec<usize>,
}

impl Replayed {
    /// `packed` is a file of `records-base`, which serves all crossings of a family;
    /// `placement` the exchange of momenta from this chart to the chart of the record, and
    /// `masters` the masters in the order of this chart.
    pub fn new(numerators: Vec<Numerator>, packed: &[u8], placement: Placement, masters: &[Index]) -> Result<Self> {
        let mut bytes = vec![];
        let unpacked = flate2::read::GzDecoder::new(packed).read_to_end(&mut bytes);
        unpacked.map_err(|e| Error::Data(format!("record of a reduction: {e}")))?;
        let record = Record::from_bytes(&bytes)?;
        let own = record.equations.masters.iter().enumerate();
        let own: HashMap<&Index, usize> = own.map(|(i, m)| (m, i)).collect();
        let places = masters.iter().map(|m| own.get(m).copied()).collect::<Option<Vec<usize>>>();
        match places {
            Some(places) if places.len() == own.len() => Ok(Self { numerators, combinations: vec![], record, placement, places }),
            _ => Err(Error::Data("the record of the reduction has other masters than the chart".into())),
        }
    }
}

impl Replayed {
    /// Gives these combinations of integrals in terms of the masters too, as further entries of
    /// [`Coefficients::values`] after the numerators. A chart needs it if its transported
    /// integrals are not its masters, for example if they have another numerator.
    pub fn with_combinations(mut self, combinations: Vec<Combination>) -> Self {
        self.combinations = combinations;
        self
    }

    /// Estimated peak of the memory, in bytes, at `eps` values of eps, for the order of the jobs
    /// under a limit. See [`Record::memory`].
    pub fn memory(&self, eps: usize) -> usize {
        self.record.memory(eps)
    }
}

fn combined(combination: &Combination, invariants: &[Rational; 5]) -> Vec<Request> {
    let factor = |c: &[i32; 6]| {
        let terms = c[1..].iter().zip(invariants).map(|(&c, x)| Rational::from(x * c));
        terms.fold(Rational::from(c[0]), |sum, x| sum + x)
    };
    combination.iter().map(|(x, c)| (*x, [factor(c), Rational::new(), Rational::new()])).collect()
}

impl From<Fault> for Error {
    fn from(fault: Fault) -> Self {
        match fault {
            Fault::Stopped => Self::Interrupted,
            Fault::Pivot(_) | Fault::Accuracy(_) => Self::Accuracy(fault.to_string()),
            Fault::Data(why) => Self::Data(why),
        }
    }
}

/// What the numbers at an event needed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Needed {
    /// Doubles of every number: three, or more if the measured loss asked for it.
    pub doubles: u32,
    /// A pivot of the record vanishes at the event, and another record was made.
    pub own_record: bool,
}

impl CoefficientSource for Replayed {
    fn memory(&self, eps: usize) -> u64 {
        Replayed::memory(self, eps) as u64
    }

    fn at(&self, event: &Event, eps: &[Rational], threads: usize, context: &RunContext) -> Result<Coefficients> {
        Ok(self.at_with_report(event, eps, threads, context)?.0)
    }
}

impl Replayed {
    /// The coefficients, and how long the numbers had to be.
    pub fn at_with_report(&self, event: &Event, eps: &[Rational], threads: usize, context: &RunContext) -> Result<(Coefficients, Needed)> {
        let begin = Instant::now();
        let requests = parallel(threads, self.numerators.len(), |i| {
            context.cancellation.check()?;
            let one = vec![(0, Rational::from(1))];
            sums_at(&self.numerators[i..=i], &[one], event)
        });
        let mut requests = requests.into_iter().collect::<Result<Vec<_>>>()?.concat();
        let invariants = event.placed(self.placement);
        let others: Vec<Vec<Request>> = self.combinations.iter().map(|c| combined(c, &invariants)).collect();
        requests.extend(others.iter().cloned());
        let numerators = begin.elapsed().as_secs_f64();
        let higgs = higgs_mass_squared();
        let point = Point { invariants: &invariants, higgs: &higgs };
        let stop = || context.cancellation.check().is_err();
        let exact = || {
            let all = parallel(threads, self.numerators.len(), |i| {
                if stop() { Err(Fault::Stopped) } else { self.numerators[i].at(event).map_err(|e| e.to_string().into()) }
            });
            all.into_iter().chain(others.iter().cloned().map(Ok)).collect()
        };
        let found = self.record.coefficients(&point, &requests, &exact, eps, threads, &stop)?;
        let needed = Needed { doubles: found.doubles, own_record: found.special };
        let mut values = vec![];
        let mut relative_errors = vec![];
        for (word, errors) in found.values.into_iter().zip(&found.errors) {
            let mut word = word;
            let sizes = self.places.iter().map(|&p| {
                // The smallest of all values of eps, so that the error is never too small.
                let least = |v: &Vec<rug::Float>| {
                    let sizes = v.iter().map(|x| x.to_f64().abs()).filter(|x| *x > 0.0);
                    sizes.fold(f64::INFINITY, f64::min)
                };
                word[p].as_ref().map_or(0.0, least)
            });
            relative_errors.push(sizes.zip(&self.places).map(|(s, &p)| if s > 0.0 { errors[p] / s } else { 0.0 }).collect());
            values.push(self.places.iter().map(|&p| word[p].take()).collect());
        }
        let coefficients = Coefficients {
            values,
            relative_errors,
            seconds_numerators: numerators,
            seconds_reduction: begin.elapsed().as_secs_f64() - numerators,
        };
        Ok((coefficients, needed))
    }
}
