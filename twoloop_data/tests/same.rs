//! Which integrals are the same: invented systems, and the index of the release again.
//!
//! The ignored test needs `PP_TTH_DATA_DIR` (charts, systems and the index in `slots/`) and
//! `PP_TTH_NODES_1`, a folder with nodes of version 1 at two energies or more:
//! `cargo test --release --test same -- --ignored`.
use std::collections::{BTreeMap, HashMap};
use std::path::PathBuf;
use twoloop_data::charts::Placement::{self, Beams, Identity};
use twoloop_data::charts::{Charts, Way};
use twoloop_data::node::{Block, Head, LANES, Node, Number, Values, Writer};
use twoloop_data::once::Slots;
use twoloop_data::system::System;
use twoloop_data::{Index, digest_of_masters, place, same};

/// Lines with the momenta in `k1, k2, p1, p2, p3, p4`.
type Lines = [(bool, [i8; 6]); 8];

const LINES: Lines = [
    (false, [1, 0, 0, 0, 0, 0]),
    (false, [1, 0, 1, 0, 0, 0]),
    (true, [1, 0, 1, 0, -1, 0]),
    (false, [0, 1, 0, 0, 0, 0]),
    (false, [0, 1, 0, 1, 0, 0]),
    (true, [0, 1, 0, 1, 0, -1]),
    (true, [1, 1, 1, 1, -1, -1]),
    (false, [1, 1, 0, 0, 0, 0]),
];

fn system(name: &str, lines: Lines, masters: Vec<Index>) -> System {
    let all = lines.into_iter().chain([(false, [1, 0, 0, 0, 1, 0]), (false, [0, 1, 0, 0, 1, 0]), (false, [1, 0, 0, 0, 0, 1])]).collect();
    System { name: name.into(), mh2_over_mt2: "13/25".into(), lines: all, sectors: vec![], masters, equations: vec![] }
}

fn index_of(ways: &[(&str, Placement)], systems: &[System], nodes: &[Node]) -> (Slots, same::Found) {
    let ways: Vec<Way> = ways.iter().map(|(s, p)| Way { system: (*s).into(), placement: *p }).collect();
    let systems: HashMap<String, System> = systems.iter().map(|s| (s.name.clone(), s.clone())).collect();
    same::index(&ways, &systems, nodes).unwrap()
}

fn slots<'a>(index: &'a Slots, system: &System, placement: Placement) -> &'a [u16] {
    index.way(&system.name, placement, &digest_of_masters(&system.masters)).unwrap()
}

fn masters() -> Vec<Index> {
    vec![
        [1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0],
        [2, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0],
        [1, 1, 2, 1, 0, 1, 1, 0, 0, 0, 0],
        [0, 0, 1, 0, 0, 1, 1, 0, 0, 0, 0],
    ]
}

#[test]
fn names_of_lines_and_loop_momenta_do_not_matter() {
    let one = system("one", LINES, masters());
    // k1 -> -k1 - p1, k2 -> k2 + k1, and the lines in another order.
    let order = [6, 2, 0, 5, 1, 7, 3, 4];
    let moved = |[a, b, p1, rest @ ..]: [i8; 6]| {
        let [p2, p3, p4] = rest;
        [b - a, b, p1 - a, p2, p3, p4]
    };
    let other = system("other", order.map(|l| (LINES[l].0, moved(LINES[l].1))), masters().iter().map(|m| std::array::from_fn(|i| if i < 8 { m[order[i]] } else { 0 })).collect());
    let (index, found) = index_of(&[("one", Identity), ("other", Identity)], &[one.clone(), other.clone()], &[]);
    assert_eq!((found.integrals, found.slots, slots(&index, &one, Identity)), (8, 4, &[0, 1, 2, 3][..]));
    assert_eq!(slots(&index, &other, Identity), [0, 1, 2, 3]);

    // A mass in place of none is another integral where that line is there.
    let mut lines = LINES;
    lines[4].0 = true;
    let heavy = system("heavy", lines, masters());
    let (index, _) = index_of(&[("heavy", Identity), ("one", Identity)], &[one.clone(), heavy], &[]);
    assert_eq!(slots(&index, &one, Identity), [4, 5, 2, 3]);
}

#[test]
fn an_exchange_of_the_beams_is_an_exchange_of_momenta() {
    let one = system("one", LINES, masters());
    let exchanged = system("two", LINES.map(|(m, [a, b, p1, p2, p3, p4])| (m, [a, b, p2, p1, p3, p4])), masters());
    let (index, _) = index_of(&[("one", Identity), ("one", Beams), ("two", Identity)], &[one.clone(), exchanged.clone()], &[]);
    assert_eq!(slots(&index, &one, Beams), slots(&index, &exchanged, Identity));
    assert_ne!(slots(&index, &one, Identity)[0], slots(&index, &exchanged, Identity)[0]);
    // The vacuum graph depends on no momentum.
    assert_eq!(slots(&index, &one, Identity)[3], slots(&index, &one, Beams)[3]);
}

/// A node in which the integral `i` of a system has the value `value(system, i)`.
fn node(name: &str, s12: &str, systems: &[&System], value: impl Fn(&str, usize) -> u32) -> Node {
    let eps = (1..=4).flat_map(|i| [format!("{i}/601"), format!("-{i}/601")]).collect();
    let head = Head {
        format: String::new(),
        name: name.into(),
        invariants: [s12, "-3", "-4", "-4", "-3"].map(String::from),
        mh2_over_mt2: "13/25".into(),
        energy_gev: 600.0,
        bits: 168,
        eps: BTreeMap::from([("e601".into(), eps)]),
        made_by: "test".into(),
        ways: vec![],
    };
    let mut writer = Writer::new(head, 3).unwrap();
    for s in systems {
        let number = |i: usize, l: usize| Number::from_hexadecimal(&format!("{:x}.{l}", value(&s.name, i)), 168).unwrap();
        let values = Values {
            numbers: (0..s.masters.len()).map(|i| std::array::from_fn(|l| [number(i, l), Number::ZERO])).collect(),
            relative_errors: vec![[1e-38; LANES]; s.masters.len()],
        };
        writer.add(&Block { system: &s.name, placement: Identity, eps: "e601", masters: &s.masters, values: &values, from: None, hops: 0 }).unwrap();
    }
    let path = std::env::temp_dir().join(format!("twoloop-same-{name}-{}.node", std::process::id()));
    writer.finish_by_ways(&path).unwrap();
    let node = Node::open(&path).unwrap();
    std::fs::remove_file(&path).unwrap();
    node
}

#[test]
fn integrals_with_numerators_are_joined_by_value_at_two_energies() {
    let numerators: Vec<Index> = (1..=3).map(|k| [1, 1, 1, 1, 1, 1, 0, 0, -k, 0, 0]).collect();
    let (a, b) = (system("a", LINES, numerators.clone()), system("b", LINES, numerators));
    let ways = [("a", Identity), ("b", Identity)];
    // First pair: the same everywhere. Second: the same at one node only. Third: never.
    let first = |s: &str, i: usize| [0x1100, 0x1200, if s == "a" { 0x1300 } else { 0x1400 }][i];
    let second = |s: &str, i: usize| [0x2100, if s == "a" { 0x2200 } else { 0x2500 }, if s == "a" { 0x2300 } else { 0x2400 }][i];
    let systems = [a.clone(), b.clone()];
    let one = || node("one", "12", &[&a, &b], first);
    let (index, found) = index_of(&ways, &systems, &[one(), node("two", "13", &[&a, &b], second)]);
    assert_eq!((found.joined, found.refused, found.seen_once, found.slots), (1, 1, 0, 5));
    assert_eq!((slots(&index, &a, Identity), slots(&index, &b, Identity)), (&[0, 1, 2][..], &[0, 3, 4][..]));
    // A second node at the same energy proves less than one at another energy.
    let (_, found) = index_of(&ways, &systems, &[one(), node("three", "12", &[&a, &b], first)]);
    assert_eq!((found.joined, found.seen_once, found.slots), (0, 2, 6));
}

#[test]
#[ignore = "needs the data"]
fn the_index_of_the_release_again() {
    let folder = |name: &str| PathBuf::from(std::env::var_os(name).unwrap_or_else(|| panic!("set {name}")));
    let (data, nodes) = (folder("PP_TTH_DATA_DIR"), folder("PP_TTH_NODES_1"));
    let mut nodes: Vec<PathBuf> = std::fs::read_dir(nodes).unwrap().map(|f| f.unwrap().path()).filter(|p| p.extension().is_some_and(|e| e == "node")).collect();
    nodes.sort();
    let nodes: Vec<Node> = nodes.iter().map(|p| Node::open(p).unwrap()).collect();
    let ways: Vec<Way> = Charts::open(&twoloop_data::compared::Data::own(&data)).unwrap().charts.into_iter().flat_map(|c| c.ways).collect();
    let read = |name: &str| System::from_bytes(&place::read(&data.join(format!("systems/{name}.system.zst"))).unwrap()).unwrap();
    let systems: HashMap<String, System> = ways.iter().map(|w| (w.system.clone(), read(&w.system))).collect();
    let (index, found) = same::index(&ways, &systems, &nodes).unwrap();
    let target = std::env::temp_dir().join(format!("twoloop-same-index-{}", std::process::id()));
    let written = index.write(&target).unwrap();
    let stored = data.join("slots").join(written.file_name().unwrap());
    let equal = std::fs::read(&written).unwrap() == std::fs::read(&stored).expect("an index of this name in the data folder");
    std::fs::remove_dir_all(&target).unwrap();
    println!("{found:?}");
    assert!(equal);
    assert_eq!(found.refused, 0);
}
