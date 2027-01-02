//! `twoloop-graphs SETTINGS.json FOLDER`: stores the numerators of quark graphs, once.
//!
//! Settings: `family` (file with `lines`), `graphs` (file with `routes`), `placement`, and
//! `numerators`, a list of `{name, terms: [[graph, power of N, factor], ...]}`.
use serde::Deserialize;
use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;
use twoloop_live::graphs::{Graph, Word, stored};
use twoloop_live::Placement;

#[derive(Deserialize)]
struct Settings {
    family: String,
    graphs: String,
    placement: Placement,
    numerators: Vec<Sum>,
}

#[derive(Deserialize)]
struct Sum {
    name: String,
    terms: Vec<(String, i32, String)>,
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let arguments = std::env::args().collect::<Vec<_>>();
    let [_, settings, folder] = &arguments[..] else {
        return Err("usage: twoloop-graphs SETTINGS.json FOLDER".into());
    };
    let settings: Settings = serde_json::from_slice(&std::fs::read(settings)?)?;
    let family: serde_json::Value = serde_json::from_slice(&std::fs::read(&settings.family)?)?;
    let lines = family["lines"].as_array().ok_or("family: lines")?.iter().map(|l| {
        let momentum = serde_json::from_value(l[1].clone())?;
        Ok((l[0] == 1 || l[0] == true, momentum))
    });
    let lines = lines.collect::<Result<Vec<_>, serde_json::Error>>()?;
    let list: serde_json::Value = serde_json::from_slice(&std::fs::read(&settings.graphs)?)?;
    let wanted: BTreeSet<&String> = settings.numerators.iter().flat_map(|n| n.terms.iter().map(|t| &t.0)).collect();
    let mut words: BTreeMap<String, BTreeMap<i32, Word>> = BTreeMap::new();
    for graph in list["routes"].as_array().ok_or("graphs: routes")? {
        if graph["name"].as_str().is_some_and(|n| wanted.contains(&n.to_owned())) {
            let begin = Instant::now();
            let graph: Graph = serde_json::from_value(graph.clone())?;
            let found = graph.words(&lines, settings.placement)?;
            println!("{}: powers of N {:?}, {:.1} s", graph.name, found.keys(), begin.elapsed().as_secs_f64());
            words.insert(graph.name, found);
        }
    }
    for sum in &settings.numerators {
        let mut terms = vec![];
        for (graph, power, factor) in &sum.terms {
            let word = words.get(graph).ok_or_else(|| format!("no graph {graph}"))?;
            let word = word.get(power).ok_or_else(|| format!("{graph} has no N^{power}"))?;
            terms.push((word, factor.parse::<rug::Rational>()?));
        }
        let bytes = stored(&terms, &lines, settings.placement)?;
        std::fs::write(format!("{folder}/{}.bin", sum.name), &bytes)?;
        println!("{}: {} graphs, {} bytes", sum.name, terms.len(), bytes.len());
    }
    Ok(())
}
