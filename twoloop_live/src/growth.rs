//! New stored events from the results of a run.
use crate::calculator::TransportCache;
use crate::common::modulus;
use crate::error::{Error, Result};
use crate::grid::goal;
use crate::integrals::Integrals;
use crate::kinematics::Event;
use crate::stored::{Library, standing_at};
use std::collections::BTreeMap;
use std::path::PathBuf;
use std::sync::Arc;
use twoloop_data::charts::Placement;
use twoloop_data::node::{Block, Head, LANES, Number, Values, Writer, upwards};
use twoloop_data::verdicts::{self, Crossed, Segment, Verdicts, Way, Word};
use twoloop_grid::{GrowthRule, Kept};

/// Bits of a number in a new node: 50 digits, as in the release.
const BITS: usize = 168;
const LEVEL: i32 = 12;
/// The energy in the head of a node is for this top mass, in GeV.
const TOP_MASS: f64 = 173.3;

/// What [`Library::keep`] did: how many blocks it wrote, and how many it left out and why.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Growth {
    /// The new node; `None` if no block was worth it.
    pub file: Option<PathBuf>,
    pub blocks: usize,
    /// Neither guarded nor carried from two good stored events with the same result, or without
    /// [`Options::check`](crate::chart::Options::check).
    pub untested: usize,
    pub near_already: usize,
    pub too_many_hops: usize,
    pub too_few_digits: usize,
    /// How well systems with the same integral agree at the new event, in words: a test of the
    /// run that costs nothing. Empty if the data folder has no index of the integrals.
    pub comparison: String,
}

/// Whether two results agree within three times their errors, every integral by itself.
fn agree(a: &Integrals, b: &Integrals) -> bool {
    let pairs = a.values.iter().flatten().zip(b.values.iter().flatten());
    let errors = a.errors.iter().flatten().zip(b.errors.iter().flatten());
    pairs.zip(errors).all(|((x, y), (e, f))| modulus(&rug::Complex::with_val(x.prec(), x - y)) <= 3.0 * (e + f))
}

/// Largest relative difference of two results.
fn apart(a: &Integrals, b: &Integrals) -> f64 {
    let pairs = a.values.iter().flatten().zip(b.values.iter().flatten());
    let one = |(x, y): (&rug::Complex, &rug::Complex)| {
        let size = modulus(x).max(modulus(y));
        if size == 0.0 { 0.0 } else { modulus(&rug::Complex::with_val(x.prec(), x - y)) / size }
    };
    pairs.map(one).fold(0.0, f64::max)
}

/// The numbers in the form of a node; `None` if an integral is zero but not exactly.
fn rounded(from: &Integrals) -> Result<Option<Values>> {
    let mut values = Values { numbers: vec![], relative_errors: vec![] };
    for (numbers, errors) in from.values.iter().zip(&from.errors) {
        let mut row: [[Number; 2]; LANES] = std::array::from_fn(|_| [Number::ZERO, Number::ZERO]);
        let mut relative = [0f32; LANES];
        for lane in 0..LANES {
            let number = |x: &rug::Float| Number::from_hexadecimal(&x.to_string_radix(16, None), BITS);
            row[lane] = [number(numbers[lane].real())?, number(numbers[lane].imag())?];
            let size = modulus(&numbers[lane]);
            if size == 0.0 {
                if errors[lane] != 0.0 {
                    return Ok(None);
                }
                continue;
            }
            relative[lane] = upwards((errors[lane] / size).max(2f64.powi(1 - BITS as i32)));
        }
        values.numbers.push(row);
        values.relative_errors.push(relative);
    }
    Ok(Some(values))
}

impl Library {
    /// Writes the integrals at `event` that a run left in `cache` as the new stored event `name`
    /// into `nodes/grown` of the data folder. It counts from the next [`Library::open`] on. It
    /// holds the ways of the charts that were evaluated and no others.
    ///
    /// A block must be guarded, or the run had a second start and both results agree, every
    /// integral by itself, and both starts are good themselves. `rule.untested` takes others too; what
    /// is known of its way is written beside the node and counts for all that starts from it. Only results with [`Options::check`](crate::chart::Options::check)
    /// count, because their errors become the errors of the stored numbers. `rule` decides the rest: no block that saves nothing, none that was
    /// carried too often or has lost too many digits.
    pub fn keep(&self, name: &str, event: &Event, cache: &TransportCache, rule: &GrowthRule) -> Result<Growth> {
        let shared = &self.shared;
        let path = shared.data.directory().join("nodes/grown").join(format!("{name}.node"));
        if path.exists() || shared.nodes.iter().any(|n| n.head.name == name) {
            return Err(Error::Data(format!("a stored point with the name {name} exists")));
        }
        // The results for one way, by all that decides what they are.
        let mut found: BTreeMap<_, Vec<_>> = BTreeMap::new();
        for (key, integrals) in cache.results() {
            let Some(placement) = Placement::ALL.into_iter().find(|p| event.placed((*p).into()) == key.target) else { continue };
            let Some((set, _)) = shared.eps.iter().find(|(_, e)| **e == key.eps) else { continue };
            let entries = shared.nodes.iter().flat_map(|n| n.head.ways.iter().map(move |w| (n, w)));
            let Some((node, entry)) = entries.into_iter().find(|(_, w)| w.blake3 == key.node && w.system == key.system) else { continue };
            found.entry((key.system.clone(), placement, set.clone())).or_default().push((key, node, entry, integrals));
        }
        let mut growth = Growth::default();
        let mut head = Head {
            format: String::new(),
            name: name.into(),
            invariants: event.invariants.each_ref().map(ToString::to_string),
            mh2_over_mt2: crate::kinematics::higgs_mass_squared().to_string(),
            energy_gev: TOP_MASS * event.invariants[0].to_f64().sqrt(),
            bits: BITS,
            eps: BTreeMap::new(),
            made_by: concat!("twoloop_live ", env!("CARGO_PKG_VERSION")).into(),
            ways: vec![],
        };
        for (_, _, set) in found.keys() {
            head.eps.insert(set.clone(), shared.eps[set].clone());
        }
        let mut writer = Writer::new(head, LEVEL)?;
        let mut ways = vec![];
        let worst = |i: &Arc<Integrals>| {
            let all = i.values.iter().flatten().zip(i.errors.iter().flatten());
            all.map(|(z, e)| if *e == 0.0 { 0.0 } else { e / modulus(z) }).fold(0.0, f64::max)
        };
        for ((system, placement, set), mut results) in found {
            results.retain(|(key, ..)| key.check);
            if results.is_empty() {
                growth.untested += 1;
                continue;
            }
            // A result that was not carried is that node itself.
            if results.iter().any(|(.., i)| i.report.steps == 0) {
                growth.near_already += 1;
                continue;
            }
            results.sort_by(|a, b| worst(&a.3).total_cmp(&worst(&b.3)));
            let (_, source, entry, best) = &results[0];
            let (limits, from) = (shared.limits(&system)?, standing_at(source, entry)?);
            let apart_from = |node, entry| standing_at(node, entry).is_ok_and(|x| !limits.alike(&from, &x));
            let second = results[1..].iter().find(|(_, node, entry, other)| node.head.name != source.head.name && apart_from(node, entry) && (best.report.steps < 2 || other.report.steps < 2));
            // Agreement confirms only what rests on own flows at two different points.
            let agreed = second.is_some_and(|(.., other)| agree(best, other));
            let two_origins = agreed && second.is_some_and(|s| best.report.two_origins(&s.3.report));
            let good = best.report.guarded || two_origins;
            if second.is_some() && !agreed || !good && !rule.untested {
                growth.untested += 1;
                continue;
            }
            let (word, crossed) = match second {
                Some((_, other, ..)) if agreed && !best.report.way.is_good() => {
                    let reason = format!("the same values from {}", other.head.name);
                    (if two_origins { Word::Regular } else { best.report.way.min(Word::Converged) }, vec![Crossed { place: 0.5, surface: "not looked for".into(), difference: apart(best, &second.expect("just found").3), reason }])
                }
                _ => (best.report.way, vec![]),
            };
            // What the nearest of the starts would cost again.
            let samples = results.iter().filter_map(|(key, node, entry, _)| limits.samples(&standing_at(node, entry).ok()?, &key.target, key.digits));
            let samples = samples.min().unwrap_or(usize::MAX);
            let (key, source, entry, best) = &results[0];
            let hops = entry.hops + best.report.steps;
            match rule.judge(hops, samples, -worst(best).log10(), &goal(key.digits)) {
                Kept::Yes => {}
                Kept::NearAlready => {
                    growth.near_already += 1;
                    continue;
                }
                Kept::TooManyHops => {
                    growth.too_many_hops += 1;
                    continue;
                }
                Kept::TooFewDigits => {
                    growth.too_few_digits += 1;
                    continue;
                }
            }
            let Some(values) = rounded(best)? else {
                growth.too_few_digits += 1;
                continue;
            };
            let masters = &shared.system(&system)?.family.masters;
            writer.add(&Block { system: &system, placement, eps: &set, masters, values: &values, from: Some(&source.head.name), hops })?;
            growth.blocks += 1;
            let segment = Segment { from: "0".into(), to: "1".into(), answer: word, nearest: None, surfaces: String::new(), crossed, convergence: best.report.convergence };
            ways.push(Way {
                system: system.clone(),
                placement,
                eps: set.clone(),
                functions: String::new(),
                values: String::new(),
                from: Some(source.head.name.clone()),
                start: Some(source.head.invariants.clone()),
                start_values: Some(entry.blake3.clone()),
                segments: vec![segment],
                origin: None,
                own_flow: None,
            });
        }
        if growth.blocks > 0 {
            let (head, report) = writer.finish_and_tell(&path)?;
            for way in &mut ways {
                let written = head.ways.iter().find(|w| w.system == way.system && w.placement == way.placement && w.eps == way.eps);
                let written = written.ok_or_else(|| Error::Internal(format!("a block of {} was not written", way.system)))?;
                (way.functions, way.values) = (written.functions.clone(), written.blake3.clone());
            }
            let all = Verdicts { format: verdicts::FORMAT.into(), node: name.into(), invariants: head.invariants, ways };
            let text = serde_json::to_vec(&all).map_err(|e| Error::Internal(e.to_string()))?;
            twoloop_data::place::write(&verdicts::path(&path), &text)?;
            growth.comparison = report.map(|r| r.to_string()).unwrap_or_default();
            growth.file = Some(path);
        }
        Ok(growth)
    }
}
