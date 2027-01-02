//! The poles in eps that a complete bare sum must have, from one-loop amplitudes.
//!
//! This is the test of a whole part of the amplitude: a missing graph, a wrong factor, a wrong
//! coefficient or integral at any chart leaves a pole. It says nothing about a mistake
//! in `eps^0` alone. [`finite`] goes one step further, from the sum to the finite remainder.
use crate::chart::{Channel, Evaluation, Kind};
use crate::error::{Error, Result};
use crate::kinematics::{Event, higgs_mass_squared};
use crate::common::WORKING_BITS;
use crate::laurent::ORDERS;
use crate::sum::{Series, sum_by};
use rug::{Complex, Float};
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet};
use twoloop_scheme::{Form, Interference, LowerOrders, Row, Value};

/// One pole of one power of `n_l`, `n_h` and `N`; gluons also by colour order of the Born
/// amplitude.
#[derive(Debug, Clone, Serialize)]
pub struct Pole {
    pub light_loops: u8,
    pub heavy_loops: u8,
    pub power_of_n: i32,
    pub born_order: Option<&'static str>,
    pub power_of_eps: i32,
    pub found: [f64; 2],
    pub predicted: [f64; 2],
    /// Largest difference of a real or imaginary part.
    pub difference: f64,
    /// Estimated, of both together, with the rounding of this comparison.
    pub error: f64,
    /// Largest order of the found series, `eps^0` included, for a feeling of the size.
    pub size: f64,
}

impl Pole {
    /// The sum has this pole: within three times the errors, or to a thousandth of the `accuracy`
    /// that is asked of the result, over the largest order. Right sums with one set of eps stayed
    /// below 1e-11 of it. What lies between raises the errors, see [`raise`].
    pub fn agrees(&self, accuracy: f64) -> bool {
        self.difference <= (3.0 * self.error).max(1e-3 * accuracy * self.size)
    }
}

/// By how much the errors of a channel are too small: the largest difference over its error of all
/// poles that are not wrong, at least one. The poles are known exactly, so they measure what the
/// errors only estimate, above all the end of the series in eps.
pub fn raise(poles: &[Pole], accuracy: f64) -> f64 {
    let good = poles.iter().filter(|p| p.agrees(accuracy) && p.difference > 0.0);
    good.map(|p| p.difference / p.error).fold(1.0, f64::max)
}

const COLOUR_ORDERS: [&str; 2] = ["T1T2", "T2T1"];

/// Sums by powers of `n_l`, `n_h`, `N` and by the colour order of the Born amplitude.
fn rows(channel: Channel, evaluations: &[Evaluation]) -> Result<BTreeMap<(u8, u8, i32, u8), Series>> {
    let own = evaluations.iter().filter(|e| e.channel == channel).cloned().collect::<Vec<_>>();
    if own.iter().flat_map(|e| &e.lines).any(|l| l.name.kind != Kind::TwoLoopTree) {
        return Err(Error::Unsupported("only interferences of two loops with the Born amplitude have these poles".into()));
    }
    Ok(sum_by(&own, |_, name| {
        let order = name.born_order.as_ref().and_then(|o| COLOUR_ORDERS.iter().position(|x| x == o));
        (name.light_loops, name.heavy_loops, name.power_of_n, order.unwrap_or(0) as u8)
    }))
}

pub(crate) fn lower_orders(channel: Channel, event: &Event) -> Result<LowerOrders> {
    let text = event.invariants.clone().map(|x| x.to_string());
    let invariants = [0, 1, 2, 3, 4].map(|i| text[i].as_str());
    let other = match channel {
        Channel::Gluons => twoloop_scheme::Channel::Gg,
        Channel::Quarks => twoloop_scheme::Channel::Qqbar,
    };
    LowerOrders::new(other, invariants, &higgs_mass_squared().to_string(), &event.top_mass.to_string()).map_err(failed)
}

pub(crate) fn failed(error: twoloop_scheme::Error) -> Error {
    Error::Internal(format!("twoloop_scheme: {error}"))
}

/// The bare sums as `twoloop_scheme` takes them.
pub(crate) fn interference(channel: Channel, evaluations: &[Evaluation]) -> Result<Interference> {
    let value = |s: &Series, k: usize| Value { re: s.values[k].real().to_f64(), im: s.values[k].imag().to_f64(), error: s.errors[k] + 4.0 * f64::EPSILON * s.values[k].real().to_f64().hypot(s.values[k].imag().to_f64()) };
    let sums = rows(channel, evaluations)?;
    Ok(Interference(sums.iter().map(|(&(n_l, n_h, power_of_n, born_order), s)| {
        (Row { n_l, n_h, power_of_n, born_order }, std::array::from_fn(|k| value(s, k)))
    }).collect()))
}

/// `eps^-4` to `eps^-1` of every row.
pub(crate) type Poles = BTreeMap<Row, [Complex; ORDERS - 1]>;

/// The poles of the complete bare sum at the scale of the top mass with all working digits, in
/// two ways: what the ways differ by is their error. For a sum at finite eps, where the highest
/// pole is larger than `eps^0` by many orders. After KK's `few.rs`.
pub(crate) fn in_full(channel: Channel, event: &Event) -> Result<[Poles; 2]> {
    let text = event.invariants.clone().map(|x| x.to_string());
    let invariants = [0, 1, 2, 3, 4].map(|i| text[i].as_str());
    let other = match channel {
        Channel::Gluons => twoloop_scheme::Channel::Gg,
        Channel::Quarks => twoloop_scheme::Channel::Qqbar,
    };
    let (higgs, top) = (higgs_mass_squared().to_string(), event.top_mass.to_string());
    let number = |x: &String| -> Result<Float> {
        let parsed = Float::parse(x).map_err(|_| Error::Internal(format!("{x:?} is no number")))?;
        Ok(Float::with_val(WORKING_BITS, parsed))
    };
    let read = |found: LowerOrders| -> Result<Poles> {
        let rows = found.bare_poles_in_full().into_iter().map(|(row, orders)| {
            let mut out = [(); ORDERS - 1].map(|()| Complex::new(WORKING_BITS));
            for (x, [re, im]) in out.iter_mut().zip(&orders) {
                *x = Complex::with_val(WORKING_BITS, (number(re)?, number(im)?));
            }
            Ok((row, out))
        });
        rows.collect()
    };
    Ok([
        read(LowerOrders::new(other, invariants, &higgs, &top).map_err(failed)?)?,
        read(LowerOrders::second_way(other, invariants, &higgs, &top).map_err(failed)?)?,
    ])
}

/// [`in_full`] as text, 60 digits: `[n_l, n_h, power of N, colour order, [[re, im]; 4]]`.
pub fn text_in_full(channel: Channel, event: &Event) -> Result<[Vec<serde_json::Value>; 2]> {
    let digits = |x: &Float| x.to_string_radix(10, Some(60));
    let rows = |p: Poles| {
        let row = |(r, v): (&Row, &[Complex; ORDERS - 1])| {
            serde_json::json!([r.n_l, r.n_h, r.power_of_n, r.born_order, v.iter().map(|z| [digits(z.real()), digits(z.imag())]).collect::<Vec<_>>()])
        };
        p.iter().map(row).collect()
    };
    Ok(in_full(channel, event)?.map(rows))
}

/// The part of the errors of [`finite`] that comes from the end of the series in eps, at `N = 3`,
/// by powers of `n_l`.
pub(crate) fn cut(channel: Channel, evaluations: &[Evaluation]) -> Result<BTreeMap<u8, f64>> {
    let mut out = BTreeMap::new();
    for ((n_l, _, power_of_n, _), sum) in rows(channel, evaluations)? {
        *out.entry(n_l).or_insert(0.0) += 3f64.powi(power_of_n) * sum.cut[ORDERS - 1];
    }
    Ok(out)
}

/// The finite remainder of the sums at the scale of the top mass: all counterterms added, the
/// infrared poles subtracted at amplitude level, as `twoloop_scheme` describes it. Only powers
/// of `n_l` and `n_h` that have lines are converted, and only complete sums give a remainder.
pub fn finite(channel: Channel, event: &Event, evaluations: &[Evaluation]) -> Result<Interference> {
    let top = event.top_mass.to_f64();
    lower_orders(channel, event)?.convert(&interference(channel, evaluations)?, (Form::Bare, top), (Form::Subtracted, top)).map_err(failed)
}

/// Compares the two-loop lines of `channel` with the prediction, for those powers of `n_l` and
/// `n_h` that have lines. The caller knows whether the lines are complete; if they are not,
/// the poles differ and that is right.
///
/// The prediction is made from the same exact invariants and mass ratio as the lines: an
/// `Event` holds both, and there is no way to give others here.
pub fn compare(channel: Channel, event: &Event, evaluations: &[Evaluation]) -> Result<Vec<Pole>> {
    let sums = rows(channel, evaluations)?;
    let predicted = lower_orders(channel, event)?.bare_poles(event.top_mass.to_f64()).map_err(failed)?;
    let parts = sums.keys().map(|k| (k.0, k.1)).collect::<BTreeSet<_>>();
    let mut rows = sums.keys().copied().collect::<BTreeSet<_>>();
    rows.extend(predicted.0.keys().map(|r| (r.n_l, r.n_h, r.power_of_n, r.born_order)).filter(|r| parts.contains(&(r.0, r.1))));
    let mut out = vec![];
    for (n_l, n_h, power_of_n, born_order) in rows {
        let sum = sums.get(&(n_l, n_h, power_of_n, born_order));
        let row = predicted.0.get(&Row { n_l, n_h, power_of_n, born_order });
        let value = |k: usize| sum.map_or([0.0; 2], |s| [s.values[k].real().to_f64(), s.values[k].imag().to_f64()]);
        let size = (0..ORDERS).flat_map(value).fold(0.0, |a: f64, x| a.max(x.abs()));
        for k in 0..ORDERS - 1 {
            let found = value(k);
            let wanted = row.map_or([0.0; 2], |r| [r[k].re, r[k].im]);
            out.push(Pole {
                light_loops: n_l,
                heavy_loops: n_h,
                power_of_n,
                born_order: (channel == Channel::Gluons).then(|| COLOUR_ORDERS[born_order as usize]),
                power_of_eps: k as i32 - 4,
                found,
                predicted: wanted,
                difference: (found[0] - wanted[0]).abs().max((found[1] - wanted[1]).abs()),
                error: sum.map_or(0.0, |s| s.errors[k]) + row.map_or(0.0, |r| r[k].error) + 4.0 * f64::EPSILON * size,
                size,
            });
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    const ACCURACY: f64 = 1e-5;

    fn pole(size: f64, difference: f64, error: f64) -> Pole {
        Pole {
            light_loops: 0, heavy_loops: 0, power_of_n: 5, born_order: Some("T1T2"), power_of_eps: -1,
            found: [size, 0.0], predicted: [size, 0.0], difference, error, size,
        }
    }

    /// Right gluon poles with one set of eps, and what planted faults left in the quarks.
    #[test]
    fn only_a_large_difference_is_wrong() {
        for (size, difference, error) in [(3.6e-8, 7.3e-20, 1.7e-20), (1e-7, 1.6e-19, 1.7e-20)] {
            assert!(pole(size, difference, error).agrees(ACCURACY));
        }
        // The sign of a chart with a top loop; one digit in the integrals of a chart.
        for of_size in [7.7e-2, 4.4e-5, 2e-8] {
            assert!(!pole(1e-7, 1e-7 * of_size, 1e-20).agrees(ACCURACY));
        }
        assert!(!pole(1e-7, f64::NAN, 1e-20).agrees(ACCURACY));
        // A chart with large errors does not hide behind the size.
        assert!(pole(1e-7, 2e-10, 1e-10).agrees(ACCURACY));
    }

    #[test]
    fn the_poles_raise_the_errors() {
        let good = pole(1e-7, 1e-20, 1.7e-20);
        assert_eq!(raise(&[good.clone()], ACCURACY), 1.0);
        let low = pole(1e-7, 1.6e-19, 1.7e-20);
        assert!((raise(&[good.clone(), low], ACCURACY) / 9.41 - 1.0).abs() < 1e-2);
        // A small fault, 1e-9 of the size: no wrong pole, but no small error is left either.
        assert!(raise(&[good.clone(), pole(1e-7, 1e-16, 1.7e-20)], ACCURACY) > 5e3);
        // A wrong pole is refused and does not count here.
        assert_eq!(raise(&[good, pole(1e-7, 1e-9, 1.7e-20)], ACCURACY), 1.0);
    }
}
