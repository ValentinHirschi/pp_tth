//! Master integrals of a chart at an event, carried from a stored one.
use crate::common::{WORKING_BITS, fraction, hexadecimal, modulus};
use crate::equations::{lanes, point};
use crate::error::{Error, Result};
use rug::{Complex, Rational};
use rustflow::RunContext;
use rustflow::collocation::{ClosePoles, CollocationOptions, ErrorGrowth, Shortfall, StartErrors, plan, transport};
use rustflow::linear_source::SystemSource;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::time::Instant;

/// The master integrals of one chart at a stored event, `node-NAME.json.gz`. A node of the
/// grid is the same event for all charts.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NodeValues {
    pub event: String,
    /// Of the event as the chart sees it, after the exchange of momenta.
    pub invariants: [String; 5],
    /// `values[master][eps]`, real and imaginary part, hexadecimal.
    pub values: Vec<Vec<[String; 2]>>,
    /// `relative_errors[master][eps]`, estimates.
    pub relative_errors: Vec<Vec<f64>>,
}

/// What a transport reports.
#[derive(Debug, Clone, Serialize)]
pub struct TransportReport {
    pub start: String,
    pub seconds: f64,
    pub samples: usize,
    pub cells: usize,
    /// Largest relative error that the transport added, and the one it took over.
    pub own_error: f64,
    pub inherited_error: f64,
    /// What RustFlow knows about poles between its points.
    pub close_poles: String,
    /// Whether it tested how errors grow between its points.
    pub error_growth: String,
    /// Both tests were made and passed. If not, this transport alone is no result.
    pub guarded: bool,
}

/// Values and absolute errors, `[master][eps]`.
#[derive(Debug, Clone)]
pub struct Integrals {
    pub values: Vec<Vec<Complex>>,
    pub errors: Vec<Vec<f64>>,
    pub report: TransportReport,
}

/// The differential equations of a chart as a record.
pub struct Transport {
    pub record: SystemSource,
    /// Numbers of the masters in the record.
    pub functions: Vec<u32>,
}

impl Transport {
    /// Carries the integrals from a node to `target`, the invariants as the chart sees them.
    ///
    /// Errors of the node become part of the errors of the result. What nobody knows about
    /// poles between the points of the transport is written in the report, no more.
    pub fn carry(&self, node: &NodeValues, target: &[Rational; 5], eps: &[Rational], digits: u32, threads: usize, context: &RunContext) -> Result<Integrals> {
        let begin = Instant::now();
        let stored = node;
        let name = &node.event;
        let (masters, count) = (self.functions.len(), eps.len());
        let sizes = stored.values.len() == masters
            && stored.relative_errors.len() == masters
            && stored.values.iter().all(|v| v.len() == count)
            && stored.relative_errors.iter().all(|v| v.len() == count);
        if !sizes {
            return Err(Error::Data(format!("{name}: sizes do not agree with the chart")));
        }
        let mut values = vec![Vec::with_capacity(masters); count];
        for master in &stored.values {
            for (lane, [re, im]) in master.iter().enumerate() {
                values[lane].push(Complex::with_val(WORKING_BITS, (hexadecimal(re)?, hexadecimal(im)?)));
            }
        }
        let from = [0, 1, 2, 3, 4].map(|i| fraction(&stored.invariants[i]));
        let [a, b, c, d, e] = from;
        let from = point(&[a?, b?, c?, d?, e?]);
        let worst = stored.relative_errors.iter().flatten().fold(0.0, |a: f64, b| a.max(*b));
        let stated = (-worst.max(1e-60).log10()).floor().max(1.0) as u32;
        let (mut boundary, tested) = self.record.start(&from, &lanes(eps), &values, stated)?;
        if tested.stated_too_much() {
            return Err(Error::Data(format!("{name}: the values break the relations between the integrals")));
        }
        // Every integral with its own error and not with the worst one.
        let places: HashMap<u32, usize> =
            self.functions.iter().enumerate().map(|(i, f)| (*f, i)).collect();
        for (function, unknown) in self.record.functions().iter().enumerate() {
            let place = *places.get(unknown).ok_or_else(|| Error::Data("unknown function of the transport".into()))?;
            for lane in 0..count {
                let size = modulus(&boundary.values[lane][function]);
                boundary.errors[lane][function] = size * stored.relative_errors[place][lane];
            }
        }
        let choice = CollocationOptions {
            digits: digits,
            // As many as fit into 192 bits, three words of 64: no restart with longer numbers.
            guard_digits: 54u32.saturating_sub(digits).max(16),
            max_points: 400,
            start_errors: StartErrors::SumOfModuli,
            threads,
            ..Default::default()
        };
        let plan = plan(&self.record, &boundary, &point(target), &choice)?;
        let carried = transport(&self.record, &boundary, &plan, context)?;
        let report = &carried.report;
        match &report.shortfall {
            // Only one shortfall is named, and it can hide another. Errors of the start values
            // are part of the errors of the result. Poles and growth are judged by `guarded`.
            None | Some(Shortfall::StartValues | Shortfall::ClosePoles) => {}
            Some(why) => {
                return Err(Error::Accuracy(format!(
                    "the transport from {name} misses {digits} digits ({why:?})"
                )));
            }
        }
        let largest = |v: &[f64]| v.iter().fold(0.0, |a: f64, b| a.max(*b));
        let own = report.defect.iter().zip(&report.last_coefficients).map(|(a, b)| a + b).fold(0.0, f64::max);
        let summary = TransportReport {
            start: name.clone(),
            seconds: 0.0,
            samples: report.samples,
            cells: report.cells,
            own_error: own,
            inherited_error: largest(&report.inherited),
            close_poles: format!("{:?}", report.close_poles),
            error_growth: format!("{:?}", report.error_growth),
            guarded: matches!(report.close_poles, ClosePoles::Tested | ClosePoles::Resolved)
                && matches!(report.error_growth, ErrorGrowth::Tested),
        };
        let end = self.record.all_values(&carried.boundary)?;
        let by_master = |i: usize| (0..count).map(|l| end.values[l][i].clone()).collect();
        let errors = |i: usize| (0..count).map(|l| end.errors[l][i]).collect();
        Ok(Integrals {
            values: (0..masters).map(by_master).collect(),
            errors: (0..masters).map(errors).collect(),
            report: TransportReport { seconds: begin.elapsed().as_secs_f64(), ..summary },
        })
    }
}
