//! Sums of lines over graphs and charts.
use crate::chart::{Channel, Evaluation, Kind, LineName};
use crate::common::{WORKING_BITS, modulus};
use crate::error::{Error, Result};
use crate::laurent::{Fits, ORDERS};
use rug::ops::Pow;
use rug::{Complex, Float, Rational};
use std::collections::BTreeMap;
use std::sync::Arc;

/// Laurent series from `eps^-4` to `eps^0`.
#[derive(Debug, Clone)]
pub struct Series {
    pub values: Vec<Complex>,
    /// Sums of the moduli of the errors, since graphs of one chart share their integrals, and `cut`.
    pub errors: Vec<f64>,
    /// The part of `errors` that comes from the end of the series in eps. It is estimated from
    /// the sum and not added up: the fit is linear, so what cancels between charts cancels in
    /// its error too.
    pub cut: Vec<f64>,
    /// How many lines are in it.
    pub lines: usize,
}

impl Series {
    fn zero() -> Self {
        Self { values: vec![Complex::new(WORKING_BITS); ORDERS], errors: vec![0.0; ORDERS], cut: vec![0.0; ORDERS], lines: 0 }
    }

    /// The errors without `cut`.
    fn rest(&self) -> Vec<f64> {
        self.errors.iter().zip(&self.cut).map(|(all, cut)| all - cut).collect()
    }
}

/// A sum at the values of eps of one set.
type AtEps = (Arc<Fits>, Vec<Complex>);

/// Adds lines that have the same key.
///
/// Only charts with the same values of eps can be added before the fit, so there is one sum for
/// every set, and their estimates of the end of the series add up.
pub fn sum_by<'a, K: Ord>(
    evaluations: impl IntoIterator<Item = &'a Evaluation>,
    key: impl Fn(&Evaluation, &LineName) -> K,
) -> BTreeMap<K, Series> {
    let mut out: BTreeMap<K, (Series, BTreeMap<&[Rational], AtEps>)> = BTreeMap::new();
    for evaluation in evaluations {
        for line in &evaluation.lines {
            let (sum, sets) = out.entry(key(evaluation, &line.name)).or_insert_with(|| (Series::zero(), BTreeMap::new()));
            for k in 0..ORDERS {
                sum.values[k] += &line.values[k];
                let cut = line.cut.get(k).copied().unwrap_or(0.0);
                sum.errors[k] += line.errors[k] - cut;
                if line.points.is_none() {
                    sum.cut[k] += cut;
                }
            }
            if let Some(points) = &line.points {
                let zero = || (points.fits.clone(), vec![Complex::new(WORKING_BITS); points.values.len()]);
                let (_, at) = sets.entry(&points.fits.eps).or_insert_with(zero);
                at.iter_mut().zip(&points.values).for_each(|(x, y)| *x += y);
            }
            sum.lines += 1;
        }
    }
    let finish = |(key, (mut sum, sets)): (K, (Series, BTreeMap<_, AtEps>))| {
        for (fits, at) in sets.values() {
            sum.cut.iter_mut().zip(fits.cut(at)).for_each(|(x, y)| *x += y);
        }
        sum.errors.iter_mut().zip(&sum.cut).for_each(|(x, y)| *x += y);
        (key, sum)
    };
    out.into_iter().map(finish).collect()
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
pub fn by_part<'a>(evaluations: impl IntoIterator<Item = &'a Evaluation>) -> BTreeMap<Part, Series> {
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
pub fn by_channel<'a>(evaluations: impl IntoIterator<Item = &'a Evaluation>) -> BTreeMap<Channel, Series> {
    let mut out: BTreeMap<Channel, Series> = BTreeMap::new();
    for (part, sum) in by_part(evaluations) {
        let weight = 3f64.powi(part.power_of_n) * LIGHT_FLAVOURS.powi(part.light_loops.into());
        let factor = Float::with_val(WORKING_BITS, 3).pow(part.power_of_n) * LIGHT_FLAVOURS.powi(part.light_loops.into());
        let all = out.entry(part.channel).or_insert_with(Series::zero);
        for k in 0..ORDERS {
            all.values[k] += Complex::with_val(WORKING_BITS, &sum.values[k] * &factor);
            all.errors[k] += sum.errors[k] * weight;
            all.cut[k] += sum.cut[k] * weight;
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
    by_channel([evaluation]).values().map(|s| largest(&s.errors)).fold(0.0, f64::max)
}

/// The same for the part of the errors that more values of eps make smaller, and for the rest.
pub(crate) fn cut_and_rest<'a>(evaluations: impl IntoIterator<Item = &'a Evaluation>) -> (f64, f64) {
    let sums = by_channel(evaluations);
    let of = |errors: &dyn Fn(&Series) -> f64| sums.values().map(errors).fold(0.0, f64::max);
    (of(&|s| largest(&s.cut)), of(&|s| largest(&s.rest())))
}

/// Largest of some errors; one that is no number counts as the largest.
fn largest(errors: &[f64]) -> f64 {
    errors.iter().map(|e| if e.is_nan() { f64::INFINITY } else { *e }).fold(0.0, f64::max)
}

/// Largest order of a sum.
pub fn size(sum: &Series) -> f64 {
    sum.values.iter().map(modulus).fold(0.0, f64::max)
}

/// The evaluations that keep a channel from the error that is `allowed`, the worst first. Empty if
/// all channels are good.
///
/// The end of the series in eps belongs to all charts of one set of eps together, and cancels
/// between them: they are taken as a whole or not at all. The rest of the error belongs to single
/// charts. Without what is taken each of the two would be at most half of what is allowed.
pub(crate) fn spoilers(evaluations: &[Evaluation], allowed: &dyn Fn(Channel, &Series) -> f64) -> Vec<usize> {
    /// Of things with an error those that have to go; the smallest ones stay as long as they fit.
    fn worst<T>(mut all: Vec<(T, f64)>, fits: f64) -> Vec<(T, f64)> {
        all.sort_by(|a, b| a.1.total_cmp(&b.1));
        let mut taken = 0.0;
        let stay = all.iter().take_while(|(_, e)| {
            taken += e;
            taken <= fits
        });
        let stay = stay.count();
        all.drain(..stay);
        all.reverse();
        all
    }
    let mut out: Vec<usize> = vec![];
    for (channel, sum) in by_channel(evaluations) {
        let allowed = allowed(channel, &sum);
        if largest(&sum.errors) <= allowed {
            continue;
        }
        let own = evaluations.iter().enumerate().filter(|(_, e)| e.channel == channel).collect::<Vec<_>>();
        let mut sets: BTreeMap<&[Rational], Vec<usize>> = BTreeMap::new();
        for (i, e) in &own {
            if let Some(points) = e.lines.iter().find_map(|l| l.points.as_ref()) {
                sets.entry(&points.fits.eps).or_default().push(*i);
            }
        }
        let sets = sets.into_values().map(|set| {
            let cut = cut_and_rest(set.iter().map(|i| &evaluations[*i])).0;
            (set, cut)
        });
        let sets = worst(sets.collect(), allowed / 2.0);
        out.extend(sets.into_iter().flat_map(|(set, _)| set));
        // A chart without values at eps has its whole error for itself.
        let single = own.iter().map(|(i, e)| {
            let (cut, rest) = cut_and_rest([*e]);
            (*i, if e.lines.iter().any(|l| l.points.is_some()) { rest } else { cut + rest })
        });
        for (i, _) in worst(single.collect(), allowed / 2.0) {
            if !out.contains(&i) {
                out.push(i);
            }
        }
    }
    out
}

fn above<K: std::fmt::Debug>(sums: &BTreeMap<K, Series>, accuracy: f64) -> impl Iterator<Item = String> {
    let top = sums.values().map(size).fold(0.0, f64::max);
    sums.iter().filter_map(move |(name, sum)| {
        // What vanishes is measured by the largest one and not by rounding.
        let size = size(sum).max(1e-12 * top);
        let error = largest(&sum.errors);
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
            cut: vec![], second_start_difference: None, points: None,
        };
        let chart = |channel, lines| Evaluation {
            chart: String::new(),
            channel,
            lines,
            transports: vec![],
            guarded: true,
            seconds_numerators: 0.0,
            seconds_coefficients: 0.0,
            doubles: 0,
            seconds_total: 0.0,
            cpu_seconds: 0.0,
            around: None,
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
                cut: vec![], second_start_difference: None, points: None,
            }],
            transports: vec![],
            guarded: true,
            seconds_numerators: 0.0,
            seconds_coefficients: 0.0,
            doubles: 0,
            seconds_total: 0.0,
            cpu_seconds: 0.0,
            around: None,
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
        let (end, rest) = cut_and_rest([&cut]);
        assert!((end / rest - 3.0).abs() < 1e-9);
        // Two large lines that cancel leave their errors behind.
        assert!(judge(&[chart(1.0, 1e-8), chart(-0.999, 1e-8)], 1e-6).is_err());
    }

    /// Two charts whose series nearly cancel: their cuts add up in the single statements and
    /// cancel in the sum, and a chart with other values of eps stays apart.
    #[test]
    fn the_end_of_the_series_cancels_in_the_sum() {
        use crate::chart::Points;
        let fits = |n: i32| {
            let eps = (1..=4).flat_map(|k| [Rational::from((k, n)), Rational::from((-k, n))]).collect();
            Arc::new(Fits::new(eps, WORKING_BITS).unwrap())
        };
        let chart = |fits: &Arc<Fits>, size: f64| {
            let value = |e: &Rational| {
                let e = Float::with_val(WORKING_BITS, e);
                let sum = (-4..30).fold(Float::new(WORKING_BITS), |s, k: i32| s + Float::with_val(WORKING_BITS, (&e).pow(k)) * 20f64.powi(k));
                Complex::with_val(WORKING_BITS, (sum * size, 0))
            };
            let values = fits.eps.iter().map(value).collect::<Vec<_>>();
            let cut = fits.differences(&values);
            Evaluation {
                chart: format!("{size}"),
                channel: Channel::Quarks,
                lines: vec![Line {
                    name: LineName { graph: "D1".into(), kind: Kind::TwoLoopTree, power_of_n: 0, heavy_loops: 0, light_loops: 0, born_order: None },
                    values: fits.apply(&values),
                    errors: cut.iter().map(|c| c + 1e-15).collect(),
                    cut,
                    second_start_difference: None,
                    points: Some(Points { fits: fits.clone(), values, errors: vec![0.0; 8] }),
                }],
                transports: vec![],
                guarded: true,
                seconds_numerators: 0.0,
                seconds_coefficients: 0.0,
                doubles: 0,
                seconds_total: 0.0,
                cpu_seconds: 0.0,
                around: None,
            }
        };
        let (near, far) = (fits(3001), fits(701));
        let error = |all: &[Evaluation]| by_channel(all)[&Channel::Quarks].cut[ORDERS - 1];
        let one = error(&[chart(&near, 1.0)]);
        let both = error(&[chart(&near, 1.0), chart(&near, -0.99)]);
        assert!((both / one - 0.01).abs() < 1e-6, "{both} {one}");
        // The true error of a sum with two sets is within a factor of three.
        let all = [chart(&near, 1.0), chart(&far, 0.1), chart(&near, -0.5)];
        let sum = &by_channel(&all)[&Channel::Quarks];
        let miss = (sum.values[ORDERS - 1].real().to_f64() - 0.6).abs();
        assert!(sum.cut[ORDERS - 1] > miss / 3.0 && sum.cut[ORDERS - 1] < 5.0 * miss, "{} {miss}", sum.cut[ORDERS - 1]);
        // The rest of the errors still adds up.
        assert!((sum.rest()[ORDERS - 1] / 3e-15 - 1.0).abs() < 1e-3);
        // Only the charts of the set that carries the error are made again.
        assert_eq!(spoilers(&all, &|_, _| 0.1 * miss), [1]);
        assert!(spoilers(&all, &|_, _| 10.0 * miss).is_empty());
    }
}
