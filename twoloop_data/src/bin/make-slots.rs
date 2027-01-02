//! `make-slots DATA NODE...`: the index of the integrals for the data folder DATA, from its
//! `charts/` and `systems/` and from the values in the nodes. Writes `DATA/slots/`.
//!
//! Give nodes of version 1 at two energies or more: in version 2 the copies of an integral are
//! one already, and values test nothing that an older index has joined.
use std::collections::HashMap;
use std::path::Path;
use twoloop_data::charts::{Charts, Way};
use twoloop_data::node::Node;
use twoloop_data::system::System;
use twoloop_data::{Result, place, same};

fn run(folder: &Path, nodes: &[String]) -> Result<()> {
    let charts = Charts::open(&twoloop_data::compared::Data::own(folder))?;
    let ways: Vec<Way> = charts.charts.iter().flat_map(|c| c.ways.clone()).collect();
    let nodes = nodes.iter().map(|n| Node::open(n.as_ref())).collect::<Result<Vec<_>>>()?;
    let mut systems = HashMap::new();
    for name in ways.iter().map(|w| &w.system).chain(nodes.iter().flat_map(|n| n.head.ways.iter().map(|w| &w.system))) {
        if !systems.contains_key(name) {
            systems.insert(name.clone(), System::from_bytes(&place::read(&folder.join(format!("systems/{name}.system.zst")))?)?);
        }
    }
    let (slots, found) = same::index(&ways, &systems, &nodes)?;
    let path = slots.write(folder)?;
    println!("{}: {} ways, {} integrals, {} different ones", path.display(), found.ways, found.integrals, found.slots);
    println!("{} names by graph, {} pairs joined by value, {} refused, {} seen at one energy only and left apart", found.names, found.joined, found.refused, found.seen_once);
    Ok(())
}

fn main() -> std::process::ExitCode {
    let words: Vec<String> = std::env::args().skip(1).collect();
    let [folder, nodes @ ..] = &words[..] else {
        eprintln!("make-slots DATA NODE...");
        return std::process::ExitCode::from(2);
    };
    match run(folder.as_ref(), nodes) {
        Ok(()) => std::process::ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("{error}");
            std::process::ExitCode::from(1)
        }
    }
}
