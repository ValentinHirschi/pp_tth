//! Sums of lines over graphs and charts.
use crate::chart::{Channel, Evaluation, Kind, LineName};
use crate::common::{WORKING_BITS, modulus};
use crate::error::{Error, Result};
use crate::laurent::ORDERS;
use rug::ops::Pow;
use rug::{Complex, Float};
use std::collections::BTreeMap;

/// Laurent series from `eps^-4` to `eps^0`.
#[derive(Debug, Clone)]
pub struct Series {
    pub values: Vec<Complex>,
    /// Sums of the moduli of the errors: graphs of one chart share their integrals.
    pub errors: Vec<f64>,
    /// How many lines are in it.
    pub lines: usize,
}

/// Adds lines that have the same key.
pub fn sum_by<K: Ord>(
    evaluations: &[Evaluation],
    key: impl Fn(&Evaluation, &LineName) -> K,
) -> BTreeMap<K, Series> {
    let mut out: BTreeMap<K, Series> = BTreeMap::new();
    for evaluation in evaluations {
        for line in &evaluation.lines {
            let sum = out.entry(key(evaluation, &line.name)).or_insert_with(|| Series {
                values: vec![Complex::new(crate::common::WORKING_BITS); ORDERS],
                errors: vec![0.0; ORDERS],
                lines: 0,
            });
            for k in 0..ORDERS {
                sum.values[k] += &line.values[k];
                sum.errors[k] += line.errors[k];
            }
            sum.lines += 1;
        }
    }
    out
}

/// A part of the amplitude: what may be added up without a choice of the number of flavours.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, serde::Serialize)]
pub struct Part {
    pub channel: Channel,
    pub kind: Kind,
    pub heavy_loops: u8,
    pub light_loops: u8,
    pub power_of_n: i32,
}

/// All lines by part. Both orders of the Born amplitude of the gluons are added.
pub fn by_part(evaluations: &[Evaluation]) -> BTreeMap<Part, Series> {
    sum_by(evaluations, |evaluation, name| Part {
        channel: evaluation.channel,
        kind: name.kind,
        heavy_loops: name.heavy_loops,
        light_loops: name.light_loops,
        power_of_n: name.power_of_n,
    })
}

/// Massless quarks in closed loops, for the size and the error of a channel.
const LIGHT_FLAVOURS: f64 = 5.0;

/// Every channel as a whole: `N = 3`, one heavy flavour and five light ones.
pub fn by_channel(evaluations: &[Evaluation]) -> BTreeMap<Channel, Series> {
    let mut out: BTreeMap<Channel, Series> = BTreeMap::new();
    for (part, sum) in by_part(evaluations) {
        let weight = 3f64.powi(part.power_of_n) * LIGHT_FLAVOURS.powi(part.light_loops.into());
        let factor = Float::with_val(WORKING_BITS, 3).pow(part.power_of_n) * LIGHT_FLAVOURS.powi(part.light_loops.into());
        let all = out.entry(part.channel).or_insert_with(|| Series { values: vec![Complex::new(WORKING_BITS); ORDERS], errors: vec![0.0; ORDERS], lines: 0 });
        for k in 0..ORDERS {
            all.values[k] += Complex::with_val(WORKING_BITS, &sum.values[k] * &factor);
            all.errors[k] += sum.errors[k] * weight;
        }
        all.lines += sum.lines;
    }
    out
}

/// Refuses a channel whose error is above `accuracy` times its largest order. The errors of all
/// lines add up, so a line without a good number cannot hide.
pub fn judge(evaluations: &[Evaluation], accuracy: f64) -> Result<()> {
    misses(evaluations, accuracy).into_iter().next().map_or(Ok(()), Err)
}

/// All channels that [`judge`] refuses, for a caller that shows the numbers nevertheless.
pub fn misses(evaluations: &[Evaluation], accuracy: f64) -> Vec<Error> {
    above(&by_channel(evaluations), accuracy).map(|x| Error::Accuracy(format!("the whole channel {x}"))).collect()
}

/// Parts with an error above `accuracy` of their own size: good enough in the whole channel,
/// but less good if somebody takes them alone.
pub fn weak_parts(evaluations: &[Evaluation], accuracy: f64) -> Vec<String> {
    above(&by_part(evaluations), accuracy).collect()
}

/// The largest error of an evaluation in its channel, infinite if one is no number.
pub(crate) fn largest_error(evaluation: &Evaluation) -> f64 {
    by_channel(std::slice::from_ref(evaluation)).values().map(largest).fold(0.0, f64::max)
}

/// The same for the part of the errors that more values of eps make smaller, and for the rest.
pub(crate) fn cut_and_rest(evaluation: &Evaluation) -> (f64, f64) {
    let of = |error: &dyn Fn(f64, f64) -> f64| {
        let mut part = evaluation.clone();
        for line in &mut part.lines {
            let cut = |k: usize| line.cut.get(k).copied().unwrap_or(0.0);
            line.errors = line.errors.iter().enumerate().map(|(k, e)| error(*e, cut(k))).collect();
        }
        largest_error(&part)
    };
    (of(&|_, cut| cut), of(&|all, cut| all - cut))
}

/// Largest error of a sum; one that is no number counts as the largest.
fn largest(sum: &Series) -> f64 {
    sum.errors.iter().map(|e| if e.is_nan() { f64::INFINITY } else { *e }).fold(0.0, f64::max)
}

/// Largest order of a sum.
pub fn size(sum: &Series) -> f64 {
    sum.values.iter().map(modulus).fold(0.0, f64::max)
}

/// The evaluations that keep a channel from the error that is `allowed`, the worst first: without
/// their errors the rest would take half of it. Empty if all channels are good.
pub(crate) fn spoilers(evaluations: &[Evaluation], allowed: &dyn Fn(Channel, &Series) -> f64) -> Vec<usize> {
    let mut out = vec![];
    for (channel, sum) in by_channel(evaluations) {
        let allowed = allowed(channel, &sum);
        if largest(&sum) <= allowed {
            continue;
        }
        let own = evaluations.iter().enumerate().filter(|(_, e)| e.channel == channel);
        let mut own = own.map(|(i, e)| (i, largest_error(e))).collect::<Vec<_>>();
        // The smallest ones stay as long as they fit.
        own.sort_by(|a, b| a.1.total_cmp(&b.1));
        let mut taken = 0.0;
        let stay = own.iter().take_while(|(_, e)| {
            taken += e;
            taken <= allowed / 2.0
        });
        let stay = stay.count();
        out.extend(own[stay..].iter().rev().map(|(i, _)| *i));
    }
    out
}

fn above<K: std::fmt::Debug>(sums: &BTreeMap<K, Series>, accuracy: f64) -> impl Iterator<Item = String> {
    let top = sums.values().map(size).fold(0.0, f64::max);
    sums.iter().filter_map(move |(name, sum)| {
        // What vanishes is measured by the largest one and not by rounding.
        let size = size(sum).max(1e-12 * top);
        let error = largest(sum);
        (!(error <= accuracy * size)).then(|| format!("{name:?}: error {error:.1e} of a size of {size:.1e}, asked for {accuracy:.0e} of it"))
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chart::Line;

    #[test]
    fn parts_stay_apart_and_graphs_add_up() {
        let line = |kind, heavy_loops, light_loops, value: f64| Line {
            name: LineName { graph: "D1".into(), kind, power_of_n: 1, heavy_loops, light_loops, born_order: None },
            values: vec![Complex::with_val(100, value); ORDERS],
            errors: vec![value / 8.0; ORDERS],
            cut: vec![], second_start_difference: None,
        };
        let chart = |channel, lines| Evaluation {
            chart: String::new(),
            channel,
            lines,
            transports: vec![],
            guarded: true,
            seconds_numerators: 0.0,
            seconds_coefficients: 0.0,
            seconds_total: 0.0,
            cpu_seconds: 0.0,
        };
        use Channel::*;
        use Kind::*;
        let sums = by_part(&[
            chart(Quarks, vec![line(TwoLoopTree, 0, 0, 1.0), line(TwoLoopTree, 1, 0, 2.0), line(TwoLoopTree, 0, 1, 4.0)]),
            chart(Quarks, vec![line(TwoLoopTree, 0, 0, 8.0), line(OneLoopSquared, 0, 0, 16.0)]),
            chart(Gluons, vec![line(TwoLoopTree, 0, 0, 32.0)]),
        ]);
        let mut found = sums.values().map(|s| (s.values[0].real().to_f64(), s.errors[4], s.lines)).collect::<Vec<_>>();
        let expected = vec![(2.0, 0.25, 1), (4.0, 0.5, 1), (9.0, 1.125, 2), (16.0, 2.0, 1), (32.0, 4.0, 1)];
        found.sort_by(|a, b| a.0.total_cmp(&b.0));
        assert_eq!(found, expected);
    }

    #[test]
    fn a_bad_line_is_refused_by_its_sum_and_a_small_one_is_not() {
        let chart = |value: f64, error: f64| Evaluation {
            chart: String::new(),
            channel: Channel::Quarks,
            lines: vec![Line {
                name: LineName { graph: "D1".into(), kind: Kind::TwoLoopTree, power_of_n: 1, heavy_loops: 0, light_loops: 0, born_order: None },
                values: vec![Complex::with_val(100, value); ORDERS],
                errors: vec![error; ORDERS],
                cut: vec![], second_start_difference: None,
            }],
            transports: vec![],
            guarded: true,
            seconds_numerators: 0.0,
            seconds_coefficients: 0.0,
            seconds_total: 0.0,
            cpu_seconds: 0.0,
        };
        let good = || chart(1.0, 1e-12);
        // Good to five digits only, but small.
        assert!(judge(&[good(), chart(1e-3, 1e-8)], 1e-6).is_ok());
        for error in [1e-5, f64::INFINITY, f64::NAN] {
            assert!(judge(&[good(), chart(1e-3, error), good()], 1e-6).is_err());
        }
        // A part that is not good alone but small in the channel is named and no reason to refuse.
        let mut weak = chart(1e-3, 1e-8);
        weak.lines[0].name.heavy_loops = 1;
        assert!(judge(&[good(), weak.clone()], 1e-6).is_ok());
        assert_eq!(weak_parts(&[good(), weak], 1e-6).len(), 1);
        // Only what spoils the sum is made again, the worst first.
        let allowed = |_, sum: &Series| 1e-6 * size(sum);
        assert_eq!(spoilers(&[chart(1.0, 1e-7), chart(1.0, 1e-3), chart(1.0, 1e-9), chart(1.0, f64::NAN), chart(1.0, 4e-6)], &allowed), [3, 1, 4]);
        assert!(spoilers(&[good(), good()], &allowed).is_empty());
        // The end of the series in eps apart from the rest.
        let mut cut = chart(1.0, 4e-6);
        cut.lines[0].cut = vec![3e-6; ORDERS];
        let (end, rest) = cut_and_rest(&cut);
        assert!((end / rest - 3.0).abs() < 1e-9);
        // Two large lines that cancel leave their errors behind.
        assert!(judge(&[chart(1.0, 1e-8), chart(-0.999, 1e-8)], 1e-6).is_err());
    }
}
