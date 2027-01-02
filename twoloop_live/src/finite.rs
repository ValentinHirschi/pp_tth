//! The number that a user asks for: the finite remainder of a whole channel.
use crate::chart::Channel;
use crate::laurent::ORDERS;
use crate::whole::Part;
use serde::Serialize;
use std::collections::BTreeMap;

/// `2 Re sum conj(M0) M2`, averaged over spins and colours of the incoming partons, in GeV^-2, at
/// the scale `m_t`: renormalised as in `twoloop_scheme`, infrared poles taken out by minimal
/// subtraction at the level of the amplitude. Couplings as for the lines: `g_s^8` and the Yukawa
/// coupling squared taken out, `(16 pi^2)^-2` inside. Without the square of one loop.
#[derive(Debug, Clone, Serialize)]
pub struct Finite {
    pub channel: Channel,
    pub light_flavours: u32,
    /// `F0 + n_l F1 + n_l^2 F2`.
    pub value: f64,
    /// Estimated; the errors of all parts add up.
    pub error: f64,
    /// The part of `error` from the end of the series in eps, see [`Series::cut`](crate::sum::Series::cut).
    pub cut: f64,
    pub by_light_flavours: [f64; 3],
    pub errors: [f64; 3],
}

impl Finite {
    /// From the finite remainders of all parts that belong to it, summed over spins and colours.
    /// `cut`: the part of their errors from the end of the series in eps, by powers of `n_l` (`poles::cut`).
    pub(crate) fn of(channel: Channel, light_flavours: u32, parts: &[Part], cut: &BTreeMap<u8, f64>) -> Self {
        let (mut values, mut errors) = ([0.0; 3], [0.0; 3]);
        for part in parts {
            let weight = part.power_of_n.map_or(1.0, |n| 3f64.powi(n)) / average(channel);
            let (power, last) = (usize::from(part.loops.0), part.values[ORDERS - 1]);
            values[power] += weight * last.re;
            errors[power] += weight * last.error;
        }
        let n = f64::from(light_flavours);
        let total = |x: [f64; 3]| x[0] + n * (x[1] + n * x[2]);
        let cut = cut.iter().map(|(n_l, cut)| n.powi((*n_l).into()) * cut).sum::<f64>() / average(channel);
        Self { channel, light_flavours, value: total(values), error: total(errors), cut, by_light_flavours: values, errors }
    }

    /// The error that is allowed for `accuracy`, and whether `value` is near a zero. There its own
    /// size is no measure, and a tenth of `accuracy` of the largest power of `n_l` takes its place.
    pub fn goal(&self, accuracy: f64) -> (f64, bool) {
        let n = f64::from(self.light_flavours);
        let largest = self.by_light_flavours.iter().zip([1.0, n, n * n]).map(|(x, n)| (x * n).abs()).fold(0.0, f64::max);
        let (own, other) = (accuracy * self.value.abs(), 0.1 * accuracy * largest);
        (own.max(other), other > own)
    }

    /// The same for the sum over spins and colours, which the lines give.
    pub fn allowed_in_the_sum(&self, accuracy: f64) -> f64 {
        self.goal(accuracy).0 * average(self.channel)
    }
}

/// Spins and colours of the incoming partons.
fn average(channel: Channel) -> f64 {
    match channel {
        Channel::Gluons => 256.0,
        Channel::Quarks => 36.0,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chart::{Evaluation, Kind, Line, LineName};
    use crate::kinematics::Event;
    use crate::known::{Known, KnownSum, known};
    use crate::whole::{ALL, Whole};
    use rug::{Complex, Rational};

    #[test]
    fn near_a_zero_the_largest_part_is_the_measure() {
        let at = |f0: f64| {
            let parts = [f0, -1.0, 0.1];
            Finite { channel: Channel::Quarks, light_flavours: 5, value: f0 - 5.0 + 2.5, error: 0.0, cut: 0.0, by_light_flavours: parts, errors: [0.0; 3] }
        };
        let (goal, near) = at(12.5).goal(1e-5);
        assert!((goal / 1e-4 - 1.0).abs() < 1e-12 && !near);
        let (goal, near) = at(2.5).goal(1e-5);
        assert!((goal / 5e-6 - 1.0).abs() < 1e-12 && near);
    }


    /// Bare sums of the quarks at N600 against the published finite remainder.
    #[test]
    fn the_published_number_of_the_quarks() {
        let invariants = ["12", "-147/50", "-19/5", "-399/100", "-73/25"].map(|x| x.parse().unwrap());
        let event = Event::new(invariants, Rational::from_f64(173.3).unwrap()).unwrap();
        // (top loops, power of N, eps^0) of the answer of 2 January 2027.
        let sums = [
            (0, -2, 3.125889596570e-6),
            (0, 0, -1.965867573483e-5),
            (0, 2, 2.047918172286e-5),
            (1, -1, 1.413610482509e-6),
            (1, 1, -1.264879988974e-6),
            (2, 0, -1.000306726065e-7),
        ];
        let line = |(heavy_loops, power_of_n, value): (u8, i32, f64)| {
            let mut values = vec![Complex::new(100); ORDERS];
            values[ORDERS - 1] = Complex::with_val(100, value);
            let name = LineName { graph: "D1".into(), kind: Kind::TwoLoopTree, power_of_n, heavy_loops, light_loops: 0, born_order: None };
            Line { name, values, errors: vec![1e-18; ORDERS], cut: vec![], second_start_difference: None, points: None }
        };
        let all = Evaluation {
            chart: String::new(),
            channel: Channel::Quarks,
            lines: sums.map(line).into(),
            transports: vec![],
            guarded: true,
            seconds_numerators: 0.0,
            seconds_coefficients: 0.0,
            doubles: 0,
            seconds_total: 0.0,
            cpu_seconds: 0.0,
            around: None,
        };
        let squared = known(Known::LightSquared, Channel::Quarks, &event, 5, 10).unwrap();
        // The linear part takes a minute: its number from the same answer.
        let sum = |name: &str, value| KnownSum { name: name.into(), first: 0, values: vec![[value, 0.0]], errors: vec![3e-18] };
        let linear = vec![sum("interference_light", -2.785849623905e-7), sum("interference_light_heavy", 0.0)];
        let known = vec![(Known::LightSquared, squared), (Known::QuarkLight, linear)];
        let whole = Whole::of(Channel::Quarks, &event, &ALL.into(), vec![all], known).unwrap();
        let found = whole.finite(5).unwrap();
        for (own, published) in found.by_light_flavours.iter().zip([27.374144e-8, -0.773847118e-8, -0.744025786e-8]) {
            assert!((own / published - 1.0).abs() < 1e-7, "{own:e} against {published:e}");
        }
        assert!((found.value / 4.904264e-8 - 1.0).abs() < 1e-6, "{found:?}");
        assert!(found.error < 1e-15 && found.error > 0.0);
    }
}
