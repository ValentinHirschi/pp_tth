//! `make-node SETTINGS OUTPUT`: writes a node from the files of a transport program, one
//! file for each way and set of eps. If the data folder of OUTPUT has an index of the integrals
//! (`slots/`), each different integral is written once, and a comparison of its copies printed.
//!
//! `make-node once NODE OUTPUT`: the same from a node that exists. The data folder of OUTPUT
//! needs the index and the systems.
//!
//! SETTINGS is JSON: `name`, `invariants`, `mh2_over_mt2`, `energy_GeV`, `bits`, `eps`,
//! `made_by`, `level` and `ways`, a list of `system`, `placement`, `eps`, `from`, `hops`,
//! `masters` and `file`. The file has `masters`, `config.eps`, `I[master][eps][re, im]` in
//! hexadecimal and `report.relative_errors[master][eps]`.
use serde::Deserialize;
use serde_json::Value;
use std::collections::{BTreeMap, HashMap};
use std::path::Path;
use twoloop_data::charts::Placement;
use twoloop_data::node::{Block, Head, LANES, Node, Number, Values, Writer, upwards};
use twoloop_data::once::{self, Report};
use twoloop_data::system::System;
use twoloop_data::{Error, Index, Result, place};

#[derive(Deserialize)]
struct Settings {
    name: String,
    invariants: [String; 5],
    mh2_over_mt2: String,
    #[serde(rename = "energy_GeV")]
    energy: f64,
    bits: usize,
    eps: BTreeMap<String, Vec<String>>,
    made_by: String,
    level: i32,
    ways: Vec<Way>,
}

#[derive(Deserialize)]
struct Way {
    system: String,
    placement: Placement,
    eps: String,
    #[serde(default)]
    from: Option<String>,
    #[serde(default)]
    hops: u32,
    masters: Vec<Index>,
    file: String,
}

fn read<T: serde::de::DeserializeOwned>(path: &str) -> Result<T> {
    let bytes = std::fs::read(path).map_err(|e| Error::Io(format!("{path}: {e}")))?;
    serde_json::from_slice(&bytes).map_err(|e| Error::Data(format!("{path}: {e}")))
}

fn values(way: &Way, eps: &[String], bits: usize) -> Result<Values> {
    let bad = |why: &str| Error::Data(format!("{}: {why}", way.file));
    let file: Value = read(&way.file)?;
    let part = |v: &Value| serde_json::from_value::<Vec<Vec<Value>>>(v.clone()).map_err(|e| bad(&e.to_string()));
    let stored: Vec<Index> = serde_json::from_value(file["masters"].clone()).map_err(|e| bad(&e.to_string()))?;
    let here: Vec<String> = serde_json::from_value(file["config"]["eps"].clone()).map_err(|e| bad(&e.to_string()))?;
    if here != eps {
        return Err(bad("other values of eps"));
    }
    let (numbers, errors) = (part(&file["I"])?, part(&file["report"]["relative_errors"])?);
    let places: HashMap<&Index, usize> = stored.iter().enumerate().map(|(i, m)| (m, i)).collect();
    let mut out = Values { numbers: vec![], relative_errors: vec![] };
    for master in &way.masters {
        let place = *places.get(master).ok_or_else(|| bad(&format!("no integral {master:?}")))?;
        let (row, error) = (numbers.get(place), errors.get(place));
        let (Some(row), Some(error)) = (row, error) else { return Err(bad("lists of different length")) };
        if row.len() != LANES || error.len() != LANES {
            return Err(bad("not eight values of eps"));
        }
        let mut lanes: [[Number; 2]; LANES] = std::array::from_fn(|_| [Number::ZERO, Number::ZERO]);
        let mut sizes = [0f32; LANES];
        for l in 0..LANES {
            for (i, x) in lanes[l].iter_mut().enumerate() {
                let text = row[l][i].as_str().ok_or_else(|| bad("a value is no text"))?;
                *x = Number::from_hexadecimal(text, bits)?;
            }
            sizes[l] = match &error[l] {
                // An integral that is exactly zero has no relative error.
                Value::Null => 0.0,
                Value::String(s) => upwards(s.parse().map_err(|_| bad("an error is no number"))?),
                x => upwards(x.as_f64().ok_or_else(|| bad("an error is no number"))?),
            };
        }
        out.numbers.push(lanes);
        out.relative_errors.push(sizes);
    }
    Ok(out)
}

fn run(settings: &str, output: &Path) -> Result<()> {
    let s: Settings = read(settings)?;
    let head = Head {
        format: String::new(),
        name: s.name,
        invariants: s.invariants,
        mh2_over_mt2: s.mh2_over_mt2,
        energy_gev: s.energy,
        bits: s.bits,
        eps: s.eps.clone(),
        made_by: s.made_by,
        ways: vec![],
    };
    let mut writer = Writer::new(head, s.level)?;
    for way in &s.ways {
        let eps = s.eps.get(&way.eps).ok_or_else(|| Error::Input(format!("no set {}", way.eps)))?;
        let values = values(way, eps, s.bits)?;
        let Way { system, placement, eps, masters, from, hops, .. } = way;
        writer.add(&Block { system, placement: *placement, eps, masters, values: &values, from: from.as_deref(), hops: *hops })?;
    }
    tell(writer.finish_and_tell(output)?);
    Ok(())
}

fn tell((head, report): (Head, Option<Report>)) {
    if let Some(report) = report {
        println!("Integrals with copies that differ beyond their errors, with the distance from the copy taken:");
        report.disputed.iter().for_each(|d| println!("  {d}"));
        println!("{report}");
    }
    println!("{} ways, {} integrals, worst {} digits", head.ways.len(), head.ways.iter().map(|w| w.masters).sum::<usize>(), head.ways.iter().map(|w| w.digits).fold(99.0, f64::min));
}

/// Writes a node again with each integral once.
fn once(from: &Path, output: &Path) -> Result<()> {
    let folder = once::data_folder(output).ok_or_else(|| Error::Input(format!("{}: lies in no data folder with an index", output.display())))?;
    let node = Node::open(from)?;
    let mut writer = Writer::new(Head { ways: vec![], ..node.head.clone() }, 19)?;
    let mut systems: HashMap<&str, Vec<Index>> = HashMap::new();
    for way in &node.head.ways {
        if !systems.contains_key(way.system.as_str()) {
            let file = folder.join("systems").join(format!("{}.system.zst", way.system));
            systems.insert(&way.system, System::from_bytes(&place::read(&file)?)?.masters);
        }
        let masters = &systems[way.system.as_str()];
        let values = node.values(way, masters)?;
        writer.add(&Block { system: &way.system, placement: way.placement, eps: &way.eps, masters, values: &values, from: way.from.as_deref(), hops: way.hops })?;
    }
    let (head, report) = writer.finish_and_tell(output)?;
    if report.is_none() {
        return Err(Error::Data(format!("{}: no index has all ways of this node; it was written way by way", output.display())));
    }
    tell((head, report));
    Ok(())
}

fn main() -> std::process::ExitCode {
    let words: Vec<String> = std::env::args().skip(1).collect();
    let done = match &words[..] {
        [settings, output] => run(settings, output.as_ref()),
        [word, node, output] if word == "once" => once(node.as_ref(), output.as_ref()),
        _ => {
            eprintln!("make-node SETTINGS OUTPUT\nmake-node once NODE OUTPUT");
            return std::process::ExitCode::from(2);
        }
    };
    match done {
        Ok(()) => std::process::ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("{error}");
            std::process::ExitCode::FAILURE
        }
    }
}
