//! One chart: all graphs that share a family of integrals, from the event to the numbers.
//!
//! 1. [`Numerator::at`]: the Born projection of every graph at the event, exact.
//! 2. [`SystemSource::reduce_words`]: its coefficients in front of the master integrals,
//!    by replaying a recorded elimination.
//! 3. [`rustflow::collocation::transport`]: the master integrals, carried from a stored
//!    start event to this one by their differential equations.
//! 4. [`Fit`]: the Laurent series in eps of the sum of products, from 16 values of eps.
use crate::calculator::{TransportCache, TransportKey, Watching};
use crate::coefficients::{CoefficientSource, Coefficients, LANES, Recorded};
use crate::common::{WORKING_BITS, distance, fraction, joined, modulus, parallel, read, thread_seconds};
use crate::equations::Index;
use crate::error::{Error, Result};
use crate::grid::{self, NEAREST, NEXT_NEAREST};
use crate::integrals::{guard, Along, Carry, ChartIntegrals, IntegralSource, Integrals, NodeValues, Transport, TransportReport, MISSING};
use crate::kinematics::{Event, Placement};
use crate::laurent::{Fits, ORDERS};
use crate::needs;
use crate::paths::{self, Paths};
use crate::numerators::Numerator;
use crate::zeros::Around;
use rug::float::Constant;
use rug::{Complex, Float, Rational};
use rustflow::RunContext;
use rustflow::linear_source::SystemSource;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Instant;
use twoloop_data::verdicts::Word;

/// The two production channels.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum Channel {
    #[serde(rename = "gg")]
    Gluons,
    #[serde(rename = "qqbar")]
    Quarks,
}

impl Channel {
    /// As in the data.
    pub fn name(self) -> &'static str {
        match self {
            Self::Gluons => "gg",
            Self::Quarks => "qqbar",
        }
    }
}

/// Interference of two loops with the Born amplitude, or the square of one loop.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Kind {
    TwoLoopTree,
    OneLoopSquared,
}

/// One number that a chart gives: a graph, its place in the amplitude and, for gluons, the
/// colour order of the Born amplitude it is closed with.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct LineName {
    pub graph: String,
    pub kind: Kind,
    pub power_of_n: i32,
    /// Closed top loops.
    pub heavy_loops: u8,
    /// Closed loops of massless quarks; the value is for one flavour in each.
    pub light_loops: u8,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub born_order: Option<String>,
}

/// A line as a combination of stored numerators.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LineRule {
    #[serde(flatten)]
    pub name: LineName,
    /// Number of the numerator, and its factor.
    pub terms: Vec<(usize, String)>,
}

/// `chart.json` of a chart folder.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Description {
    pub name: String,
    pub channel: Channel,
    pub placement: Placement,
    pub masters: Vec<Index>,
    /// Numbers of the masters in the record of the transport.
    pub transport_functions: Vec<u32>,
    /// Numbers of the integrals in the record of the coefficients.
    pub reduction_unknowns: Vec<(Index, u32)>,
    pub sectors: Vec<usize>,
    pub eps: Vec<String>,
    pub numerators: Vec<String>,
    pub lines: Vec<LineRule>,
    /// Names of the stored events, the preferred one first.
    pub nodes: Vec<String>,
    /// BLAKE3 digests of all other files of the folder.
    pub files: BTreeMap<String, String>,
}

/// Choices of an evaluation.
#[derive(Debug, Clone)]
pub struct Options {
    /// Relative digits of the transported integrals. The fit in eps and the cancellation
    /// between integrals take about 16 of them.
    /// Systems known for it get more.
    pub integral_digits: u32,
    pub threads: usize,
    /// The stored event to start from; the first one of the chart if `None`, which is
    /// [`NEAREST`](crate::grid::NEAREST) for the charts of a [`Library`](crate::stored::Library).
    pub start: Option<String>,
    /// Carry the integrals from a second stored event as well, another way to the same
    /// point, and refuse the result if the two disagree. The transport cannot see a pole of its
    /// equations between two of its points, so this is the test that the way was harmless.
    pub second_start: Option<String>,
    /// Give a result also over a way that is known to be bad (`stopped`). For tests only.
    pub unguarded: bool,
    /// Refuse a result over ways that are not known to be regular. Without this the
    /// result is given, and [`Evaluation::guarded`] and [`Paths`](crate::paths::Paths) say it.
    pub require_guarded: bool,
    /// Errors of the stored integrals carried in full, one solution for every integral, and not
    /// as an estimate. About a quarter more time; for tests and for new stored points.
    pub check: bool,
    /// Largest error of a line over its largest order. Above it the call refuses.
    pub accuracy: f64,
    /// Bytes that the jobs running side by side may need together, by estimate; a job that
    /// needs more runs alone.
    pub memory: u64,
    /// One line on standard error after every job of [`crate::calculator`]: kind, name, CPU
    /// seconds, elapsed seconds, expected and resident GiB of memory, end in seconds.
    pub log: bool,
    /// Is told the list of the jobs and every finished one.
    pub watch: Option<Watching>,
    /// A folder for finished transports and charts: a call that is repeated takes what is there.
    pub save: Option<std::path::PathBuf>,
}

impl Default for Options {
    fn default() -> Self {
        Self { integral_digits: 14, threads: 1, start: None, second_start: None, unguarded: false, require_guarded: false, check: false, accuracy: 1e-6, memory: 32 << 30, save: None, log: false, watch: None }
    }
}

/// The values of a line at some eps, in the units of the line, and the fits for these eps.
#[derive(Debug, Clone)]
pub struct Points {
    pub fits: Arc<Fits>,
    pub values: Vec<Complex>,
    pub errors: Vec<f64>,
}

/// A Laurent series from `eps^-4` to `eps^0` with estimated errors.
#[derive(Debug, Clone)]
pub struct Line {
    pub name: LineName,
    /// In units of the inverse mass squared, all couplings taken out. The factor `(16 pi^2)^-2` of
    /// two loops is **inside**: what was taken out of it is `g_s^4` and not `(alpha_s/(4 pi))^2`.
    pub values: Vec<Complex>,
    /// Estimates, no bounds.
    pub errors: Vec<f64>,
    /// The part of `errors` that comes from the end of the series in eps: more values of eps make
    /// it smaller, more digits do not. Empty where no fit was made.
    pub cut: Vec<f64>,
    /// Largest difference of the results from both start events, by order.
    pub second_start_difference: Option<Vec<f64>>,
    /// What the series was fitted to. A sum of lines estimates its `cut` from the sum of these,
    /// see [`crate::sum::sum_by`]. None where nothing was fitted.
    pub points: Option<Points>,
}

/// The numbers of a chart at an event.
#[derive(Debug, Clone)]
pub struct Evaluation {
    pub chart: String,
    pub channel: Channel,
    pub lines: Vec<Line>,
    pub transports: Vec<TransportReport>,
    /// Every way was tested for singular points and is good: the last one by RustFlow or by a second
    /// start event, those before it as the files beside the stored points say.
    pub guarded: bool,
    pub seconds_numerators: f64,
    pub seconds_coefficients: f64,
    /// Length of the numbers of the coefficients in doubles of 53 bits: 3 to 5, or 10 and more where
    /// the event is close to a zero of the equations. Zero if it was not measured.
    pub doubles: u32,
    pub seconds_total: f64,
    /// Of the thread that made the chart, with a transport only if no other job carried it;
    /// complete if the chart had one thread.
    pub cpu_seconds: f64,
    /// Set if the chart comes from neighbours, because a denominator vanishes at the event.
    pub around: Option<Around>,
}

/// The largest error of a line, infinite if one is no number.
fn worst(line: &Line) -> f64 {
    line.errors.iter().fold(0.0, |a: f64, b| if b.is_nan() { f64::INFINITY } else { a.max(*b) })
}

/// A chart with its records in memory.
pub struct Chart {
    description: Description,
    eps: Vec<Rational>,
    coefficients: Box<dyn CoefficientSource>,
    integrals: Box<dyn IntegralSource>,
    fits: Arc<Fits>,
    /// Size of the orders in eps that no fit has over those that the tests leave out.
    missing: f64,
}

/// The integrals of a chart folder: one transport for all of them.
struct FolderIntegrals {
    description: Description,
    folder: PathBuf,
    eps: Vec<Rational>,
    transport: Transport,
}

impl FolderIntegrals {
    fn node(&self, name: &str) -> Result<NodeValues> {
        if !self.description.nodes.iter().any(|s| s == name) {
            return Err(Error::Data(format!("chart {} has no node {name:?}", self.description.name)));
        }
        let file = format!("node-{name}.json.gz");
        let bytes = read(&self.folder, &file, self.description.files.get(&file))?;
        serde_json::from_slice(&bytes).map_err(|e| Error::Data(format!("{file}: {e}")))
    }
}

impl FolderIntegrals {
    fn key(&self, ask: &Carry) -> TransportKey {
        let digest = |file: &str| self.description.files.get(file).cloned().unwrap_or_default();
        TransportKey {
            system: self.description.name.clone(),
            equations: digest("transport.record.gz"),
            node: digest(&format!("node-{}.json.gz", ask.node)),
            target: ask.event.placed(self.description.placement),
            eps: self.description.eps.clone(),
            digits: needs::digits(&self.description.name, ask.digits),
            guard: guard(&[]),
            check: ask.check,
            functions: self.description.masters.len(),
        }
    }

    fn carried(&self, ask: &Carry) -> Result<Arc<Integrals>> {
        let key = self.key(ask);
        let (target, digits) = (key.target.clone(), key.digits);
        ask.cache.get(key, || {
            let node = self.node(ask.node)?;
            self.transport.carry(&node, &target, &self.eps, digits, ask.check, ask.threads, ask.context)
        })
    }
}

/// [`Carry::beside`] for start number `i`.
pub(crate) fn beside(starts: &[String], i: usize) -> Option<&str> {
    (i > 0).then(|| starts[0].as_str())
}

impl IntegralSource for FolderIntegrals {
    fn nodes(&self) -> Vec<String> {
        self.description.nodes.clone()
    }

    fn transports(&self, ask: &Carry) -> Result<Vec<TransportKey>> {
        Ok(vec![self.key(ask)])
    }

    fn carry(&self, _key: &TransportKey, ask: &Carry) -> Result<()> {
        self.carried(ask).map(drop)
    }

    fn at(&self, ask: &Carry) -> Result<ChartIntegrals> {
        let carried = self.carried(ask)?;
        Ok(ChartIntegrals { values: carried.values.clone(), errors: carried.errors.clone(), digits: vec![needs::digits(&self.description.name, ask.digits); carried.values.len()], reports: vec![carried.report.clone()] })
    }
}

impl Chart {
    /// A chart from its parts. `coefficients` and `integrals` give their numbers in the order
    /// of the masters, numerators and values of eps in `description`.
    pub fn from_parts(description: Description, coefficients: Box<dyn CoefficientSource>, integrals: Box<dyn IntegralSource>) -> Result<Self> {
        let eps = description.eps.iter().map(|e| fraction(e)).collect::<Result<Vec<_>>>()?;
        let fits = Arc::new(Fits::new(eps.clone(), WORKING_BITS)?);
        if description.lines.iter().flat_map(|l| &l.terms).any(|t| t.0 >= description.numerators.len()) {
            return Err(Error::Data(format!("chart {}: a line asks for a numerator that is not there", description.name)));
        }
        // With 8 values the given fit has no order to spare, so its tests leave out two orders
        // that it has. The first missing ones are smaller by eps^2; 10^4 allows for growing
        // coefficients. Products of one-loop integrals known to 30 digits show 10 and less.
        let largest = eps.iter().map(|e| e.to_f64().abs()).fold(0.0, f64::max);
        let missing = if eps.len() < 14 { (1e4 * largest * largest).min(1.0) } else { 1.0 };
        Ok(Self { description, eps, coefficients, integrals, fits, missing })
    }

    /// Reads a chart folder. Every file is compared with its digest.
    pub fn load(folder: impl AsRef<Path>) -> Result<Self> {
        let folder = folder.as_ref().to_owned();
        let text = read(&folder, "chart.json", None)?;
        let description: Description = serde_json::from_slice(&text)
            .map_err(|e| Error::Data(format!("{}/chart.json: {e}", folder.display())))?;
        let file = |name: &str| {
            let digest = description.files.get(name);
            let digest = digest.ok_or_else(|| Error::Data(format!("{name} is not in chart.json")))?;
            read(&folder, name, Some(digest))
        };
        let record = |name: &str| -> Result<SystemSource> {
            SystemSource::from_bytes(&file(name)?)
                .map_err(|e| Error::Data(format!("{}/{name}: {e}", folder.display())))
        };
        let reduction = record("reduction.record.gz")?;
        let transport = record("transport.record.gz")?;
        let numerators = description.numerators.iter().map(|n| Numerator::from_bytes(&file(n)?));
        let numerators = numerators.collect::<Result<Vec<_>>>()?;
        let eps = description.eps.iter().map(|e| fraction(e)).collect::<Result<Vec<_>>>()?;
        if description.transport_functions.len() != description.masters.len() {
            return Err(Error::Data("chart.json: sizes do not agree".into()));
        }
        let recorded = Recorded {
            numerators,
            record: reduction,
            unknowns: description.reduction_unknowns.iter().copied().collect(),
            sectors: description.sectors.clone(),
            masters: description.masters.clone(),
        };
        let transport = Transport { system: description.name.clone(), record: transport, functions: description.transport_functions.clone() };
        let integrals = FolderIntegrals { description: description.clone(), folder, eps, transport };
        Self::from_parts(description, Box::new(recorded), Box::new(integrals))
    }

    /// Takes another source of the coefficients, a compiled one for example.
    pub fn with_coefficients(mut self, source: Box<dyn CoefficientSource>) -> Self {
        self.coefficients = source;
        self
    }

    /// Stored events from which the chart can start, the preferred one first.
    pub fn nodes(&self) -> Vec<String> {
        self.integrals.nodes()
    }

    /// Names of the stored events that an evaluation starts from, one or two.
    pub(crate) fn starts(&self, options: &Options) -> Result<Vec<String>> {
        let first = match &options.start {
            Some(name) => name.clone(),
            None => self.nodes().into_iter().next().ok_or_else(|| Error::Data(format!("chart {}: no node", self.description.name)))?,
        };
        let mut second = options.second_start.clone();
        if second.as_ref() == Some(&first) {
            if !grid::is_choice(&first) {
                return Err(Error::Unsupported("the second start event is the first one".into()));
            }
            second = Some(if first == NEAREST { NEXT_NEAREST } else { NEAREST }.into());
        }
        Ok(std::iter::once(first).chain(second).collect())
    }

    /// The transports that [`Chart::evaluate_with`] will take from the cache, each with the
    /// stored event it starts from. Nothing is carried here. To share the work, make each
    /// different key once with [`Chart::carry`] and evaluate with the same cache then.
    pub fn transports(&self, event: &Event, options: &Options, context: &RunContext, cache: &TransportCache) -> Result<Vec<(String, TransportKey)>> {
        let mut all = vec![];
        let starts = self.starts(options)?;
        for (i, node) in starts.iter().enumerate() {
            let keys = self.integrals.transports(&Carry { event, node, beside: beside(&starts, i), digits: options.integral_digits, check: options.check, threads: 1, context, cache })?;
            all.extend(keys.into_iter().map(|key| (node.clone(), key)));
        }
        Ok(all)
    }

    /// Everything that decides the numbers of the chart, for [`Saved`](crate::saved::Saved); `None`
    /// if the digests of its files are not known. To be changed with the formulas of this file.
    pub(crate) fn key(&self, event: &Event, options: &Options, context: &RunContext, cache: &TransportCache) -> Result<Option<String>> {
        if self.description.files.is_empty() {
            return Ok(None);
        }
        let description = serde_json::to_vec(&self.description).map_err(|e| Error::Internal(e.to_string()))?;
        let keys = self.transports(event, options, context, cache)?;
        // With the choices that can turn a number into a refusal.
        let choice = (&options.second_start, options.unguarded, options.require_guarded);
        // Versions 4 and 5 could call ways good that two starts had not tested.
        let version = if options.second_start.is_some() { 6 } else { 4 };
        Ok(Some(format!("chart {version} {} {:?} {} {choice:?} {keys:?}", blake3::hash(&description).to_hex(), event.invariants, event.top_mass)))
    }

    /// Makes one transport of [`Chart::transports`] and leaves it in `ask.cache`.
    pub fn carry(&self, key: &TransportKey, ask: &Carry) -> Result<()> {
        self.integrals.carry(key, ask)
    }

    /// For a list of events use [`scan::prepare`](crate::scan::prepare), which calls this.
    pub fn along(&self, line: &Along) -> Result<usize> {
        self.integrals.along(line)
    }

    /// The integrals alone, in the order of the masters and values of eps of [`Chart::description`].
    pub fn carried(&self, ask: &Carry) -> Result<ChartIntegrals> {
        let found = self.integrals.at(ask)?;
        let (masters, count) = (self.description.masters.len(), self.eps.len());
        let good = found.values.len() == masters
            && found.errors.len() == masters
            && found.values.iter().all(|v| v.len() == count)
            && found.errors.iter().all(|v| v.len() == count);
        if good { Ok(found) } else { Err(Error::Internal(format!("chart {}: the integrals have other sizes", self.description.name))) }
    }

    /// Estimated peak of the memory of an evaluation without its transports, in bytes.
    pub fn memory(&self) -> u64 {
        self.coefficients.memory(self.eps.len())
    }

    pub fn description(&self) -> &Description {
        &self.description
    }

    /// All lines of the chart at an event. `context` can stop the calculation.
    pub fn evaluate(&self, event: &Event, options: &Options, context: &RunContext) -> Result<Evaluation> {
        self.evaluate_with(event, options, context, &TransportCache::default())
    }

    /// Refuses lines with an error above `accuracy` times their largest order.
    pub(crate) fn judge(&self, found: Evaluation, accuracy: f64) -> Result<Evaluation> {
        let size = |line: &Line| line.values.iter().map(modulus).fold(0.0, f64::max);
        let largest = found.lines.iter().map(size).fold(0.0, f64::max);
        for line in &found.lines {
            // Graphs that vanish are measured by the largest line and not by rounding.
            let size = size(line).max(1e-12 * largest);
            let error = worst(line);
            if !(error <= accuracy * size) {
                return Err(Error::Accuracy(format!(
                    "chart {}, graph {}: error {error:.1e} of a line of size {size:.1e}, asked for {:.0e} of it",
                    self.description.name, line.name.graph, accuracy
                )));
            }
        }
        Ok(found)
    }

    /// The same with transports that other charts at this event can use too.
    pub fn evaluate_with(&self, event: &Event, options: &Options, context: &RunContext, cache: &TransportCache) -> Result<Evaluation> {
        self.judge(self.evaluate_open(event, options, context, cache)?, options.accuracy)
    }

    /// The same without the test of the accuracy: for sums, which are tested as a whole.
    pub(crate) fn evaluate_open(&self, event: &Event, options: &Options, context: &RunContext, cache: &TransportCache) -> Result<Evaluation> {
        let (begin, cpu) = (Instant::now(), thread_seconds());
        let starts = self.starts(options)?;
        let threads = options.threads.max(1);
        let (coefficients, mut integrals) = if threads == 1 {
            let coefficients = self.coefficients.at(event, &self.eps, 1, context)?;
            let carried = starts.iter().enumerate().map(|(i, node)| self.carried(&Carry { event, node, beside: beside(&starts, i), digits: options.integral_digits, check: options.check, threads: 1, context, cache }));
            (coefficients, carried.collect::<Result<Vec<_>>>()?)
        } else {
            // Side by side: the coefficients need at most one thread for every group of lanes.
            let groups = self.eps.len().div_ceil(LANES).min(threads / 2).max(1);
            let each = ((threads - groups) / starts.len()).max(1);
            std::thread::scope(|scope| {
                let coefficients = scope.spawn(|| self.coefficients.at(event, &self.eps, groups, context));
                let at_once = (threads - groups).min(starts.len()).max(1);
                let carried = parallel(at_once, starts.len(), |i| {
                    self.carried(&Carry { event, node: &starts[i], beside: beside(&starts, i), digits: options.integral_digits, check: options.check, threads: each, context, cache })
                });
                let coefficients = joined(coefficients.join())?;
                Ok::<_, Error>((coefficients, carried.into_iter().collect::<Result<Vec<_>>>()?))
            })?
        };
        context.cancellation.check()?;
        let mut difference = None;
        if let [first, second] = &mut integrals[..] {
            difference = first.compare(second).map_err(|(master, difference)| {
                Error::Accuracy(format!(
                    "chart {}, integral {master}: the values from the start events {} and {} differ by {difference:.1e} of their size, more than \
                     their errors and more than the chart can bear: a pole of the equations close to one of the ways",
                    self.description.name, starts[0], starts[1]
                ))
            })?;
        }
        let mut lines = self.lines(event, &coefficients, &integrals[0])?;
        if let Some(second) = integrals.get(1) {
            for (line, other) in lines.iter_mut().zip(self.lines(event, &coefficients, second)?) {
                let difference = line.values.iter().zip(&other.values).map(|(a, b)| distance(a, b));
                let difference = difference.collect::<Vec<f64>>();
                for order in 0..ORDERS {
                    if difference[order] > 3.0 * (line.errors[order] + other.errors[order]) {
                        return Err(Error::Accuracy(format!(
                            "chart {}, graph {}: the results from the start events {} and {} differ by {:.1e} at eps^{}, \
                             more than their errors: a pole of the equations close to one of the ways",
                            self.description.name, line.name.graph, starts[0], starts[1], difference[order],
                            order as i32 - 4
                        )));
                    }
                }
                // Both are good: the one with the smaller error. The errors of a stored node grow
                // along the way, so the nearer node is often the better one.
                if worst(&other) < worst(line) {
                    *line = other;
                }
                line.second_start_difference = Some(difference);
            }
        }
        let mut transports: Vec<_> = integrals.iter().flat_map(|i| i.reports.iter().cloned()).collect();
        if integrals.len() > 1 {
            // Two ways to the event gave the same. Both lists have the systems in one order.
            let (first, second) = transports.split_at_mut(integrals[0].reports.len());
            for (one, other) in first.iter_mut().zip(second) {
                TransportReport::agree(one, other);
                (one.difference, other.difference) = (difference, difference);
            }
            // The difference of a result to itself says nothing.
            if transports[..integrals[0].reports.len()].iter().zip(&transports[integrals[0].reports.len()..]).all(|(a, b)| a.node() == b.node()) {
                lines.iter_mut().for_each(|l| l.second_start_difference = None);
            }
        }
        let guarded = transports.iter().all(|t| t.guarded);
        for report in &transports {
            let word = paths::word(report);
            let text = || format!("chart {}, system {} from {}: the way to this event", self.description.name, paths::system(report), report.start);
            if word == Word::Stopped && !options.unguarded {
                return Err(Error::Accuracy(format!(
                    "{} is stopped: it crosses a threshold, or another way gave other values (the file `.ways.json` beside the stored point has the surface)", text()
                )));
            }
        }
        if options.require_guarded && !guarded {
            return Err(Error::Accuracy(format!("chart {}: {}", self.description.name, Paths::of_reports(&transports).refusal())));
        }
        Ok(Evaluation {
            guarded,
            chart: self.description.name.clone(),
            channel: self.description.channel,
            lines,
            transports,
            seconds_numerators: coefficients.seconds_numerators,
            seconds_coefficients: coefficients.seconds_reduction,
            doubles: coefficients.doubles,
            seconds_total: begin.elapsed().as_secs_f64(),
            cpu_seconds: thread_seconds() - cpu,
            around: None,
        })
    }

    fn lines(&self, event: &Event, coefficients: &Coefficients, integrals: &ChartIntegrals) -> Result<Vec<Line>> {
        // 2/((16 pi^2)^2 m_t^2)
        let pi = Float::with_val(WORKING_BITS, Constant::Pi);
        let loops = Float::with_val(WORKING_BITS, &pi * &pi) * 16u32;
        let unit = Float::with_val(WORKING_BITS, rug::Rational::from(&event.top_mass * &event.top_mass));
        let factor = Float::with_val(WORKING_BITS, 2) / (Float::with_val(WORKING_BITS, &loops * &loops) * unit);
        let count = self.eps.len();
        let largest = (0..count).map(|lane| integrals.values.iter().map(|v| modulus(&v[lane])).fold(0.0, f64::max)).collect::<Vec<_>>();
        self.description
            .lines
            .iter()
            .map(|line| {
                let mut values = vec![Complex::new(WORKING_BITS); count];
                let mut errors = vec![0.0; count];
                let terms = line.terms.iter().map(|(n, f)| {
                    Ok((&coefficients.values[*n], &coefficients.errors[*n], fraction(f)?))
                });
                let terms = terms.collect::<Result<Vec<_>>>()?;
                for master in 0..self.description.masters.len() {
                    for lane in 0..count {
                        let mut sum = Float::new(WORKING_BITS);
                        // Rounding before the terms cancel, not after.
                        let mut rounding = 0.0;
                        for (word, errors, f) in &terms {
                            if let Some(c) = &word[master] {
                                let f = Float::with_val(WORKING_BITS, &factor * f);
                                rounding += f.to_f64().abs() * errors[master];
                                sum += f * &c[lane];
                            }
                        }
                        let size = modulus(&integrals.values[master][lane]);
                        // An integral that the data do not have stands at a coefficient that
                        // vanishes. If this one does so within its error, only noise is left of it;
                        // it counts with the largest integral of the chart.
                        if integrals.errors[master][lane] == MISSING && sum.to_f64().abs() <= rounding {
                            errors[lane] += rounding * largest[lane];
                            continue;
                        }
                        errors[lane] += sum.to_f64().abs() * integrals.errors[master][lane] + rounding * size;
                        values[lane] += Complex::with_val(WORKING_BITS, &integrals.values[master][lane] * &sum);
                    }
                }
                let given = self.fits.apply(&values);
                // One line alone is no complete sum, so its statement stays the careful one.
                let cut = self.fits.differences(&values).iter().map(|d| d * self.missing).collect::<Vec<_>>();
                let all = self.fits.errors(&errors).iter().zip(&cut).map(|(carried, cut)| carried + cut).collect();
                Ok(Line {
                    name: line.name.clone(),
                    errors: all,
                    cut,
                    values: given,
                    second_start_difference: None,
                    points: Some(Points { fits: self.fits.clone(), values, errors }),
                })
            })
            .collect()
    }
}
