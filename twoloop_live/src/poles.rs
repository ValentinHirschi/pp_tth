//! The poles in eps that a complete bare sum must have, from one-loop amplitudes.
//!
//! This is the test of a whole part of the amplitude: a missing graph, a wrong factor, a wrong
//! coefficient or integral at any chart leaves a pole. It says nothing about a mistake
//! in `eps^0` alone.
use crate::chart::{Channel, Evaluation, Kind};
use crate::error::{Error, Result};
use crate::kinematics::{Event, higgs_mass_squared};
use crate::laurent::ORDERS;
use crate::sum::sum_by;
use serde::Serialize;
use std::collections::BTreeSet;
use twoloop_scheme::{LowerOrders, Row};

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
    /// The sum has this pole within three times the errors.
    pub fn agrees(&self) -> bool {
        self.difference <= 3.0 * self.error
    }
}

const COLOUR_ORDERS: [&str; 2] = ["T1T2", "T2T1"];

/// Compares the two-loop lines of `channel` with the prediction, for those powers of `n_l` and
/// `n_h` that have lines. The caller knows whether the lines are complete; if they are not,
/// the poles differ and that is right.
///
/// The prediction is made from the same exact invariants and mass ratio as the lines: an
/// `Event` holds both, and there is no way to give others here.
pub fn compare(channel: Channel, event: &Event, evaluations: &[Evaluation]) -> Result<Vec<Pole>> {
    let own = evaluations.iter().filter(|e| e.channel == channel).cloned().collect::<Vec<_>>();
    if own.iter().flat_map(|e| &e.lines).any(|l| l.name.kind != Kind::TwoLoopTree) {
        return Err(Error::Unsupported("only interferences of two loops with the Born amplitude have these poles".into()));
    }
    let sums = sum_by(&own, |_, name| {
        let order = name.born_order.as_ref().and_then(|o| COLOUR_ORDERS.iter().position(|x| x == o));
        (name.light_loops, name.heavy_loops, name.power_of_n, order.unwrap_or(0) as u8)
    });
    let text = event.invariants.clone().map(|x| x.to_string());
    let invariants = [0, 1, 2, 3, 4].map(|i| text[i].as_str());
    let other = match channel {
        Channel::Gluons => twoloop_scheme::Channel::Gg,
        Channel::Quarks => twoloop_scheme::Channel::Qqbar,
    };
    let failed = |e: twoloop_scheme::Error| Error::Internal(format!("predicted poles: {e}"));
    let lower = LowerOrders::new(other, invariants, &higgs_mass_squared().to_string(), &event.top_mass.to_string()).map_err(failed)?;
    let predicted = lower.bare_poles(event.top_mass.to_f64()).map_err(failed)?;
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
