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
