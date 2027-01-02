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

/// Numbers of numerators with their factors.
pub type Sum = Vec<(usize, Rational)>;

pub struct Replayed {
    numerators: Vec<Numerator>,
    /// Sums of numerators that are reduced in their place, if there are any.
    sums: Vec<Sum>,
    /// Wanted in terms of the masters too, after the numerators.
    combinations: Vec<Combination>,
    record: Record,
    placement: Placement,
    /// Place of every master of the chart in the record.
    places: Vec<Option<usize>>,
}

impl Replayed {
    /// `packed` is a file of `records-base`, which serves all crossings of a family;
    /// `placement` the exchange of momenta from this chart to the chart of the record, and
    /// `masters` the masters in the order of this chart.
    pub fn new(numerators: Vec<Numerator>, packed: &[u8], placement: Placement, masters: &[Index]) -> Result<Self> {
        let mut bytes = vec![];
        let unpacked = flate2::read::GzDecoder::new(packed).read_to_end(&mut bytes);
        unpacked.map_err(|e| Error::Data(format!("record of a reduction: {e}")))?;
        let record = Record::from_bytes(&bytes)?.renewed(&higgs_mass_squared())?;
        let own = record.equations.masters.iter().enumerate();
        let own: HashMap<&Index, usize> = own.map(|(i, m)| (m, i)).collect();
        let places = masters.iter().map(|m| own.get(m).copied()).collect::<Vec<Option<usize>>>();
        // A chart can list masters that none of its numerators needs: their coefficients are
        // zero. The other way round an integral would be lost.
        if places.iter().flatten().count() == own.len() {
            Ok(Self { numerators, sums: vec![], combinations: vec![], record, placement, places })
        } else {
            Err(Error::Data("the record of the reduction has other masters than the chart".into()))
        }
    }
}

impl Replayed {
    /// Reduces these sums in place of the single numerators: [`Coefficients::values`] then has
    /// one entry for every sum. Worth it where many graphs of a chart enter with the same
    /// colour and the same tree, as the reduction of the numerators is a good quarter of the work.
    /// The errors are relative to the sums, so nothing that cancels between graphs is lost.
    pub fn with_sums(mut self, sums: Vec<Sum>) -> Result<Self> {
        if sums.iter().flatten().any(|(i, _)| *i >= self.numerators.len()) {
            return Err(Error::Data("a sum names a numerator that the chart does not have".into()));
        }
        self.sums = sums;
        Ok(self)
    }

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
        let numerators = if self.sums.is_empty() { self.numerators.len() } else { self.sums.len() };
        self.record.memory(eps, numerators + self.combinations.len())
    }
}

fn summed(sum: &Sum, numerators: &[Vec<Request>]) -> Vec<Request> {
    let mut out: HashMap<Index, [Rational; 3]> = HashMap::new();
    for (number, factor) in sum {
        for (index, values) in &numerators[*number] {
            let entry = out.entry(*index).or_default();
            entry.iter_mut().zip(values).for_each(|(x, y)| *x += Rational::from(y * factor));
        }
    }
    out.retain(|_, x| x.iter().any(|x| *x != 0));
    out.into_iter().collect()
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
            Fault::Pivot(_) | Fault::Unfinished | Fault::Long => Self::at_a_zero(&fault.to_string()),
            Fault::Accuracy(_) => Self::Accuracy(fault.to_string()),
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
        let mut requests = if self.sums.is_empty() {
            let requests = parallel(threads, self.numerators.len(), |i| {
                context.cancellation.check()?;
                let one = vec![(0, Rational::from(1))];
                sums_at(&self.numerators[i..=i], &[one], event)
            });
            requests.into_iter().collect::<Result<Vec<_>>>()?.concat()
        } else {
            sums_at(&self.numerators, &self.sums, event)?
        };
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
            let all = all.into_iter().collect::<std::result::Result<Vec<_>, Fault>>()?;
            let sums = self.sums.iter().map(|s| summed(s, &all));
            let words: Vec<_> = if self.sums.is_empty() { all.clone() } else { sums.collect() };
            Ok(words.into_iter().chain(others.iter().cloned()).collect())
        };
        let found = self.record.coefficients(&point, &requests, &exact, eps, threads, &stop)?;
        let needed = Needed { doubles: found.doubles, own_record: found.special };
        let mut values = vec![];
        let mut errors = vec![];
        for (mut word, found) in found.values.into_iter().zip(&found.errors) {
            errors.push(self.places.iter().map(|p| p.map_or(0.0, |p| found[p])).collect());
            values.push(self.places.iter().map(|p| p.and_then(|p| word[p].take())).collect());
        }
        let coefficients = Coefficients {
            values,
            errors,
            seconds_numerators: numerators,
            seconds_reduction: begin.elapsed().as_secs_f64() - numerators,
            doubles: needed.doubles,
        };
        Ok((coefficients, needed))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::long::ALONE;
    use crate::stored::Library;
    use std::sync::atomic::Ordering;

    /// Small quark charts at an event where top and antitop, and the beams, can be exchanged together, with a record made
    /// for it, and beside it with their usual record. That of top-T01 has rows with nothing beside their pivot.
    #[test]
    #[ignore = "needs data"]
    fn long_numbers_agree_with_five_doubles() {
        let folder = |name| std::path::PathBuf::from(std::env::var(name).expect(name));
        let library = Library::open_own(&folder("PP_TTH_DATA_DIR"), &folder("PP_TTH_RECORDS")).unwrap();
        let event = Event { invariants: [12, -3, -4, -4, -3].map(Rational::from), top_mass: Rational::from(1) };
        let v = crate::zeros::DIRECTIONS[0];
        let beside = Event { invariants: std::array::from_fn(|i| Rational::from((v[i], 1024 * 400)) + &event.invariants[i]), top_mass: Rational::from(1) };
        let eps: Vec<Rational> = (1..=4).flat_map(|k| [Rational::from((k, 2003)), Rational::from((-k, 2003))]).collect();
        let higgs = higgs_mass_squared();
        for (name, at, own) in [("top-T03-Heavy", &event, true), ("top-T14-direct", &event, true), ("top-T01-direct", &beside, false)] {
            let chart = library.replayed("qqbar", name).unwrap().expect("a record");
            let invariants = at.placed(chart.placement);
            let all: Vec<Vec<Request>> = chart.numerators.iter().map(|n| n.at(at).unwrap()).collect();
            let words: Vec<Vec<Request>> = if chart.sums.is_empty() { all } else { chart.sums.iter().map(|s| summed(s, &all)).collect() };
            ALONE.store(0, Ordering::Relaxed);
            let [apart, stated] = chart.record.long_against_five(&Point { invariants: &invariants, higgs: &higgs }, &words, &eps, own).unwrap();
            let alone = ALONE.load(Ordering::Relaxed);
            eprintln!("{name}: apart {apart:.1e}, error of the doubles {stated:.1e}, rows with only a pivot subtracted {alone} times");
            assert!(apart <= 1e-30 && stated <= 1e-30);
            assert!(name != "top-T01-direct" || alone > 0, "this record does not test rows with only a pivot");
        }
    }
}
