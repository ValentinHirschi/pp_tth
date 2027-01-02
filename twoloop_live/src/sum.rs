//! Sums of lines over graphs and charts.
use crate::chart::{Channel, Evaluation, Kind, LineName};
use crate::laurent::ORDERS;
use rug::Complex;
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
            second_start_difference: None,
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
}
