//! Contributions that need no transport: graphs that are products of one-loop integrals or
//! one-loop integrals with a bubble inserted (`factor_live`). They give the same lines as the
//! charts, so the sums of [`crate::sum`] take them without a difference.
use crate::chart::{Channel, Evaluation, Kind, Line, LineName};
use crate::common::thread_seconds;
use crate::error::{Error, Result};
use crate::kinematics::{Event, higgs_mass_squared};
use rug::{Complex, Float};
use rustflow::RunContext;
use std::path::Path;
use std::time::Instant;

/// Bits of the numbers that come from here.
const BITS: u32 = 256;

/// Born order of the gluonic amplitude as the charts name it.
const BORN_ORDERS: [&str; 2] = ["T1T2", "T2T1"];

/// Products and insertions of a channel, from folders of `factor_live`.
pub struct Factors {
    package: factor_live::Package,
    /// Calculate every integral with two sets of expansion points, for the errors.
    pub second_calculation: bool,
}

fn number(text: &str) -> Result<Float> {
    let parsed = Float::parse(text).map_err(|_| Error::Data(format!("{text:?} is no number")))?;
    Ok(Float::with_val(BITS, parsed))
}

impl Factors {
    /// One or more folders of a channel. Graphs of all folders share their integrals, so one
    /// call with all of them is cheaper than one call for each.
    pub fn load<P: AsRef<Path>>(folders: &[P]) -> Result<Self> {
        Self::join(folders.iter().map(|f| factor_live::Package::load(f).map_err(Error::Data)))
    }

    /// The same from folders of the data folder.
    pub(crate) fn of_data(data: &twoloop_data::compared::Data, folders: &[&str]) -> Result<Self> {
        Self::join(folders.iter().map(|f| {
            let (index, tables) = (data.read(&format!("{f}/index.json"))?, data.read(&format!("{f}/tables.gz"))?);
            factor_live::Package::from_files(&index, &tables).map_err(|e| Error::Data(format!("{f}: {e}")))
        }))
    }

    fn join(mut packages: impl Iterator<Item = Result<factor_live::Package>>) -> Result<Self> {
        let first = packages.next().ok_or_else(|| Error::Data("no folder of factor graphs".into()))??;
        let package = packages.try_fold(first, |sum, next| sum.join(next?).map_err(Error::Data))?;
        Ok(Self { package, second_calculation: false })
    }

    /// All lines at an event. A line with an error above `accuracy` times its largest order is
    /// refused, as in a chart.
    pub fn evaluate(&self, event: &Event, threads: usize, accuracy: f64, context: &RunContext) -> Result<Evaluation> {
        context.cancellation.check()?;
        let (begin, cpu) = (Instant::now(), thread_seconds());
        let point = factor_live::Event {
            invariants: event.invariants.each_ref().map(|x| x.to_string()),
            higgs_mass_squared: higgs_mass_squared().to_string(),
            top_mass: event.top_mass.to_string(),
        };
        let options = factor_live::Options { threads, second_calculation: self.second_calculation, ..Default::default() };
        let (values, timing) = self.package.evaluate(&point, &options).map_err(Error::Accuracy)?;
        let gluons = self.package.index.channel == factor_live::Channel::Gluons;
        let (channel, chart) =
            if gluons { (Channel::Gluons, "gg-factors") } else { (Channel::Quarks, "qqbar-factors") };
        let scale = values.iter().flat_map(|v| &v.values).map(|x| x.re.f().hypot(x.im.f())).fold(0.0, f64::max);
        let mut lines = Vec::with_capacity(values.len());
        for value in values {
            let largest = value.values.iter().map(|x| x.re.f().hypot(x.im.f())).fold(0.0, f64::max);
            let worst = value.errors.iter().fold(0.0, |a: f64, b| a.max(*b));
            // Graphs that vanish are measured by the largest line and not by rounding.
            if !(worst <= accuracy * largest.max(1e-12 * scale)) {
                return Err(Error::Accuracy(format!("graph {}: error {worst:.1e}, size {largest:.1e}", value.graph)));
            }
            let decimal = |x| number(&factor_live::fp::dec(x, 60));
            let numbers = value.values.iter().map(|x| Ok(Complex::with_val(BITS, (decimal(x.re)?, decimal(x.im)?))));
            lines.push(Line {
                name: LineName {
                    graph: value.graph.clone(),
                    kind: Kind::TwoLoopTree,
                    power_of_n: value.power_of_n,
                    heavy_loops: value.top_loops,
                    light_loops: value.light_loops,
                    born_order: gluons.then(|| BORN_ORDERS[value.born_order].into()),
                },
                values: numbers.collect::<Result<_>>()?,
                errors: value.errors.to_vec(),
                cut: vec![], second_start_difference: None, points: None,
            });
        }
        Ok(Evaluation {
            chart: chart.into(),
            channel,
            lines,
            transports: vec![],
            // There is no way between two events.
            guarded: true,
            seconds_numerators: timing.numerators,
            seconds_coefficients: 0.0,
            doubles: 0,
            seconds_total: begin.elapsed().as_secs_f64(),
            cpu_seconds: thread_seconds() - cpu,
            around: None,
        })
    }
}
