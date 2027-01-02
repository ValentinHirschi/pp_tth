//! Coefficients of the master integrals of a chart at an event.
//!
//! [`CoefficientSource`] is the interface; [`Recorded`] is the way that exists for every
//! chart. A faster source, compiled functions of the invariants for example, replaces it chart
//! by chart without a change anywhere else.
use crate::common::parallel;
use crate::equations::{Index, lanes, point, sector};
use crate::error::{Error, Result};
use crate::kinematics::Event;
use crate::numerators::Numerator;
use rug::{Float, Rational};
use rustflow::RunContext;
use rustflow::linear_source::{SystemSource, Word};
use std::collections::HashMap;
use std::time::Instant;

/// Good bits of every coefficient, relative to itself.
pub const COEFFICIENT_BITS: u32 = 120;
/// Lanes that the elimination handles together at no extra price.
pub(crate) const LANES: usize = 8;

/// The coefficients at one event.
pub struct Coefficients {
    /// `values[numerator][master][eps]`; `None` is exactly zero at all values of eps.
    pub values: Vec<Vec<Option<Vec<Float>>>>,
    /// `errors[numerator][master]`, absolute, one for all values of eps. Not relative: a
    /// coefficient may nearly vanish at one value of eps.
    pub errors: Vec<Vec<f64>>,
    pub seconds_numerators: f64,
    pub seconds_reduction: f64,
    /// Length of the numbers in doubles of 53 bits, zero if it is not chosen by the event.
    pub doubles: u32,
}

/// Gives the coefficients of a chart, good to [`COEFFICIENT_BITS`].
pub trait CoefficientSource: Send + Sync {
    /// Coefficients at `event` for every value of `eps`, in the order of the masters and the
    /// numerators of the chart. An error if one of them cannot be given: never a rough number.
    fn at(&self, event: &Event, eps: &[Rational], threads: usize, context: &RunContext) -> Result<Coefficients>;

    /// Estimated peak of the memory in bytes at `eps` values of eps.
    fn memory(&self, eps: usize) -> u64;
}

/// Exact numerators at the event, and the replay of a recorded elimination.
pub struct Recorded {
    pub numerators: Vec<Numerator>,
    pub record: SystemSource,
    /// Numbers of the integrals in the record.
    pub unknowns: HashMap<Index, u32>,
    /// Sectors whose integrals do not vanish.
    pub sectors: Vec<usize>,
    pub masters: Vec<Index>,
}

impl CoefficientSource for Recorded {
    fn memory(&self, _eps: usize) -> u64 {
        1 << 30
    }

    fn at(&self, event: &Event, eps: &[Rational], threads: usize, context: &RunContext) -> Result<Coefficients> {
        let begin = Instant::now();
        let alive = |x: &Index| self.sectors.contains(&sector(x));
        let requests = parallel(threads, self.numerators.len(), |i| {
            context.cancellation.check()?;
            let requests = self.numerators[i].at(event)?.into_iter().filter(|r| alive(&r.0));
            requests
                .map(|(index, factors)| {
                    let unknown = self.unknowns.get(&index).copied();
                    let unknown = unknown.ok_or_else(|| {
                        Error::Data(format!("integral {index:?} was not recorded for the coefficients"))
                    })?;
                    Ok((unknown, factors))
                })
                .collect::<Result<Vec<_>>>()
        });
        let requests = requests.into_iter().collect::<Result<Vec<_>>>()?;
        let numerators = begin.elapsed().as_secs_f64();
        let at = point(&event.invariants);
        let groups = eps.chunks(LANES).collect::<Vec<_>>();
        let rows = parallel(threads, groups.len(), |g| {
            context.cancellation.check()?;
            let words = requests.iter().map(|word| {
                Word(word.iter().map(|(unknown, [a, b, c])| {
                    let value = |e: &Rational| (Rational::from(c * e) + b) * e + a;
                    (*unknown, groups[g].iter().map(value).collect())
                }).collect())
            });
            let words = words.collect::<Vec<_>>();
            let rows = self.record.reduce_words(&at, &lanes(groups[g]), &words, COEFFICIENT_BITS)?;
            rows.into_iter().map(|row| Ok(row?.values)).collect::<Result<Vec<_>>>()
        });
        let rows = rows.into_iter().collect::<Result<Vec<_>>>()?;
        // From the functions of this record to the masters of the chart.
        let names: HashMap<u32, usize> = self
            .masters
            .iter()
            .enumerate()
            .filter_map(|(i, m)| Some((*self.unknowns.get(m)?, i)))
            .collect();
        let places = self.record.functions().iter().map(|f| {
            names.get(f).copied().ok_or_else(|| Error::Data("a function of the coefficients is no master".into()))
        });
        let places = places.collect::<Result<Vec<usize>>>()?;
        let mut out = vec![vec![None; self.masters.len()]; self.numerators.len()];
        for (word, out) in out.iter_mut().enumerate() {
            for (function, place) in places.iter().enumerate() {
                let values = rows.iter().flat_map(|group| group[word][function].iter().cloned());
                let values = values.collect::<Vec<Float>>();
                if values.iter().any(|x| !x.is_zero()) {
                    out[*place] = Some(values);
                }
            }
        }
        let error = |values: &Option<Vec<Float>>| {
            let sizes = values.iter().flatten().map(|x| x.to_f64().abs());
            sizes.fold(0.0, f64::max) * 2f64.powi(2 - COEFFICIENT_BITS as i32)
        };
        Ok(Coefficients {
            errors: out.iter().map(|word| word.iter().map(error).collect()).collect(),
            values: out,
            seconds_numerators: numerators,
            seconds_reduction: begin.elapsed().as_secs_f64() - numerators,
            doubles: 0,
        })
    }
}
