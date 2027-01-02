//! Makes a chart folder from the equations, numerators and integrals of the chart, once.
//! Nothing here runs when a point is evaluated.
use crate::chart::{Channel, Description, LineRule};
use crate::common::fraction;
use crate::equations::{Family, Index, sector};
use crate::error::{Error, Result};
use crate::integrals::NodeValues;
use crate::kinematics::{Event, Placement};
use crate::numerators::Numerator;
use rug::{Float, Rational};
use rustflow::linear_source::{RecordOptions, SystemSource};
use serde::Deserialize;
use serde_json::Value;
use std::collections::{BTreeMap, HashMap};
use std::io::Write;
use std::path::Path;

/// Hexadecimal digits of a stored integral, 50 decimal ones.
const STORED_DIGITS: usize = 42;

/// Files with the equations of a chart: `family` (`lines`), `nonzero` (sectors by name),
/// `masters`, `rows` (seed and operator).
#[derive(Debug, Deserialize)]
pub struct Equations {
    family: String,
    nonzero: String,
    masters: String,
    rows: String,
}

/// Integrals at one event, one file for every group of values of eps.
#[derive(Debug, Deserialize)]
pub struct NodeFiles {
    event: String,
    /// Of the event as the chart sees it.
    invariants: [String; 5],
    files: Vec<String>,
}

/// The settings of [`make`].
#[derive(Debug, Deserialize)]
pub struct Settings {
    name: String,
    channel: Channel,
    placement: Placement,
    reduction: Equations,
    transport: Equations,
    numerators: Vec<(String, String)>,
    lines: Vec<LineRule>,
    nodes: Vec<NodeFiles>,
    /// An event at which the integrals of the numerators are listed.
    sample_invariants: [String; 5],
}

fn json(path: &str) -> Result<Value> {
    let bytes = std::fs::read(path).map_err(|e| Error::Data(format!("{path}: {e}")))?;
    serde_json::from_slice(&bytes).map_err(|e| Error::Data(format!("{path}: {e}")))
}

fn parsed<T: serde::de::DeserializeOwned>(path: &str, value: &Value) -> Result<T> {
    serde_json::from_value(value.clone()).map_err(|e| Error::Data(format!("{path}: {e}")))
}

fn family(files: &Equations) -> Result<Family> {
    let lines: Vec<(Value, [i64; 6])> = parsed(&files.family, &json(&files.family)?["lines"])?;
    Ok(Family {
        lines: lines.into_iter().map(|(mass, c)| (mass != 0, c)).collect(),
        sectors: parsed(&files.nonzero, &json(&files.nonzero)?["FamId"])?,
        masters: parsed(&files.masters, &json(&files.masters)?["masters"])?,
        equations: parsed(&files.rows, &json(&files.rows)?["rows"])?,
    })
}

struct Folder<'a> {
    path: &'a Path,
    digests: BTreeMap<String, String>,
}

impl Folder<'_> {
    fn save(&mut self, name: &str, bytes: &[u8]) -> Result<()> {
        let path = self.path.join(name);
        let failed = |e: std::io::Error| Error::Data(format!("{}: {e}", path.display()));
        let bytes = if name.ends_with(".gz") {
            let mut packed = flate2::write::GzEncoder::new(vec![], flate2::Compression::best());
            packed.write_all(bytes).map_err(failed)?;
            packed.finish().map_err(failed)?
        } else {
            bytes.to_vec()
        };
        let mut file = std::fs::File::create_new(&path).map_err(failed)?;
        file.write_all(&bytes).map_err(failed)?;
        self.digests.insert(name.to_owned(), blake3::hash(&bytes).to_hex().to_string());
        Ok(())
    }
}

/// Writes the folder `target`, which must not exist. `say` gets a line for every step.
pub fn make(settings: &Settings, target: &Path, say: &dyn Fn(String)) -> Result<()> {
    std::fs::create_dir(target).map_err(|e| Error::Data(format!("{}: {e}", target.display())))?;
    let mut folder = Folder { path: target, digests: BTreeMap::new() };

    // The transport.
    let carried = family(&settings.transport)?;
    let system = carried.system()?;
    let transport = SystemSource::record(&system.system, &RecordOptions::default())?;
    say(format!(
        "transport: {} functions, {} dependent, {} unknowns",
        transport.functions().len(),
        transport.report().dependent_free.len(),
        system.unknowns.len()
    ));
    folder.save("transport.record.gz", &transport.to_bytes()?)?;
    let transport_functions = system.system.free.clone();

    // The coefficients: the same kind of record, for all integrals of the numerators.
    let reduced = family(&settings.reduction)?;
    if reduced.masters != carried.masters {
        return Err(Error::Data("the coefficients and the transport have other masters".into()));
    }
    let [a, b, c, d, e] = [0, 1, 2, 3, 4].map(|i| fraction(&settings.sample_invariants[i]));
    let sample = Event::new([a?, b?, c?, d?, e?], Rational::from(1))?;
    let mut system = reduced.system()?;
    let mut numbers: HashMap<Index, u32> =
        system.unknowns.iter().enumerate().map(|(i, x)| (*x, i as u32)).collect();
    let mut wanted = system.system.free.clone();
    let mut asked: BTreeMap<Index, u32> =
        reduced.masters.iter().copied().zip(wanted.iter().copied()).collect();
    let mut numerators = vec![];
    for (name, path) in &settings.numerators {
        let bytes = std::fs::read(path).map_err(|e| Error::Data(format!("{path}: {e}")))?;
        for (index, _) in Numerator::from_bytes(&bytes)?.at(&sample)? {
            if !reduced.sectors.contains(&sector(&index)) {
                continue;
            }
            let next = system.system.order.len() as u32;
            let number = *numbers.entry(index).or_insert(next);
            if number == next {
                system.system.order.push(number);
            }
            wanted.push(number);
            asked.insert(index, number);
        }
        let file = format!("numerator-{name}.bin.gz");
        folder.save(&file, &bytes)?;
        numerators.push(file);
    }
    wanted.sort_unstable();
    wanted.dedup();
    let options = RecordOptions { words: wanted, ..Default::default() };
    let record = match SystemSource::record(&system.system, &options) {
        Ok(record) => record,
        // The equations chosen for the numerators need not reduce the derivatives.
        Err(error) if error.to_string().contains("do not reduce") => {
            for row in &mut system.system.derivatives.rows {
                row.clear();
            }
            SystemSource::record(&system.system, &options)?
        }
        Err(error) => return Err(error.into()),
    };
    say(format!(
        "coefficients: {} equations given, {} used, {} unknowns, {} integrals of the numerators, {} open",
        record.report().rows[0],
        record.report().rows[1],
        system.system.order.len(),
        asked.len(),
        record.report().open.len()
    ));
    folder.save("reduction.record.gz", &record.to_bytes()?)?;

    // The integrals at the stored events.
    let mut eps: Option<Vec<String>> = None;
    for node in &settings.nodes {
        let mut all: Vec<String> = vec![];
        let mut values = vec![vec![]; reduced.masters.len()];
        let mut relative_errors = vec![vec![]; reduced.masters.len()];
        for path in &node.files {
            let file = json(path)?;
            let masters: Vec<Index> = parsed(path, &file["masters"])?;
            let places: HashMap<Index, usize> = masters.iter().enumerate().map(|(i, m)| (*m, i)).collect();
            let numbers: Vec<Vec<[String; 2]>> = parsed(path, &file["I"])?;
            let errors: Vec<Vec<Value>> = parsed(path, &file["report"]["relative_errors"])?;
            all.extend(parsed::<Vec<String>>(path, &file["config"]["eps"])?);
            for (i, master) in reduced.masters.iter().enumerate() {
                let place = places.get(master).ok_or_else(|| Error::Data(format!("{path}: no value of {master:?}")))?;
                for part in &numbers[*place] {
                    let short = |text: &String| -> Result<String> {
                        let x = Float::parse_radix(text, 16).map_err(|_| Error::Data(format!("{path}: {text:?}")))?;
                        Ok(Float::with_val(400, x).to_string_radix(16, Some(STORED_DIGITS)))
                    };
                    values[i].push([short(&part[0])?, short(&part[1])?]);
                }
                for x in &errors[*place] {
                    // An integral that is exactly zero has no relative error.
                    relative_errors[i].push(match x {
                        Value::Null => 0.0,
                        Value::String(s) => s.parse().map_err(|_| Error::Data(format!("{path}: {s:?}")))?,
                        x => x.as_f64().ok_or_else(|| Error::Data(format!("{path}: an error is no number")))?,
                    });
                }
            }
        }
        if eps.as_ref().is_some_and(|e| *e != all) {
            return Err(Error::Data(format!("node {}: other values of eps", node.event)));
        }
        eps = Some(all);
        let node = NodeValues {
            event: node.event.clone(),
            invariants: node.invariants.clone(),
            values,
            relative_errors,
            ways: vec![],
        };
        let text = serde_json::to_vec(&node).map_err(|e| Error::Internal(e.to_string()))?;
        folder.save(&format!("node-{}.json.gz", node.event), &text)?;
    }
    let description = Description {
        name: settings.name.clone(),
        channel: settings.channel,
        placement: settings.placement,
        masters: reduced.masters,
        transport_functions,
        reduction_unknowns: asked.into_iter().collect(),
        sectors: reduced.sectors,
        eps: eps.ok_or_else(|| Error::Data("no node".into()))?,
        numerators,
        lines: settings.lines.clone(),
        nodes: settings.nodes.iter().map(|n| n.event.clone()).collect(),
        files: folder.digests.clone(),
    };
    let text = serde_json::to_vec(&description).map_err(|e| Error::Internal(e.to_string()))?;
    folder.save("chart.json", &text)
}
