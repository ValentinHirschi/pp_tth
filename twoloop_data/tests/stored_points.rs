//! The points of a release in both versions, and planted errors in them.
//!
//! `PP_TTH_DATA_DIR`: data folder with `systems/`, `slots/` and `nodes/` of version 2.
//! `PP_TTH_NODES_1`: folder with the same nodes in version 1.
//! Run with `cargo test --release --test stored_points -- --ignored`.
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use twoloop_data::node::{Block, Entry, Head, Node, Writer};
use twoloop_data::once::{Slots, relative_distance};
use twoloop_data::system::System;
use twoloop_data::{Index, place};

type Masters = HashMap<String, Vec<Index>>;

fn folder(name: &str) -> PathBuf {
    std::env::var_os(name).unwrap_or_else(|| panic!("set {name}")).into()
}

/// Every node of version 1 with its partner.
fn nodes() -> (Vec<(Node, Node)>, Masters) {
    let (new, old) = (folder("PP_TTH_DATA_DIR"), folder("PP_TTH_NODES_1"));
    let mut names: Vec<_> = std::fs::read_dir(&old).unwrap().map(|f| f.unwrap().file_name()).filter(|n| n.to_str().unwrap().ends_with(".node")).collect();
    names.sort();
    assert!(!names.is_empty());
    let all: Vec<_> = names.iter().map(|n| (Node::open(&old.join(n)).unwrap(), Node::open(&new.join("nodes").join(n)).unwrap())).collect();
    let mut masters = Masters::new();
    for w in all.iter().flat_map(|(a, b)| a.head.ways.iter().chain(&b.head.ways)) {
        masters.entry(w.system.clone()).or_insert_with(|| {
            System::from_bytes(&place::read(&new.join("systems").join(format!("{}.system.zst", w.system))).unwrap()).unwrap().masters
        });
    }
    (all, masters)
}

fn writer(node: &Node, masters: &Masters, wanted: impl Fn(&Entry) -> bool) -> Writer {
    let mut writer = Writer::new(Head { ways: vec![], ..node.head.clone() }, 3).unwrap();
    for w in node.head.ways.iter().filter(|w| wanted(w)) {
        let masters = &masters[&w.system];
        let values = node.values(w, masters).unwrap();
        writer.add(&Block { system: &w.system, placement: w.placement, eps: &w.eps, masters, values: &values, from: w.from.as_deref(), hops: w.hops }).unwrap();
    }
    writer
}

/// A data folder with the index of the release.
fn trial(name: &str) -> PathBuf {
    let trial = std::env::temp_dir().join(format!("twoloop-stored-{name}-{}", std::process::id()));
    for f in ["slots", "nodes"] {
        std::fs::create_dir_all(trial.join(f)).unwrap();
    }
    for f in std::fs::read_dir(folder("PP_TTH_DATA_DIR").join("slots")).unwrap() {
        let f = f.unwrap();
        std::fs::copy(f.path(), trial.join("slots").join(f.file_name())).unwrap();
    }
    trial
}

#[test]
#[ignore = "needs the data"]
fn every_way_of_both_versions() {
    let (all, masters) = nodes();
    std::thread::scope(|s| {
        for (old, new) in &all {
            let masters = &masters;
            s.spawn(move || {
                assert_eq!((old.head.format.as_str(), new.head.format.as_str()), ("pp_tth-node-1", "pp_tth-node-2"));
                new.check().unwrap();
                let (mut numbers, mut differ, mut largest) = (0, 0, 0f64);
                for w in &old.head.ways {
                    let list = &masters[&w.system];
                    let other = new.find(&w.system, w.placement, &w.eps).expect("every way is still there");
                    assert_eq!((other.masters, &other.functions), (w.masters, &w.functions));
                    let (a, b) = (old.values(w, list).unwrap(), new.values(other, list).unwrap());
                    for (i, master) in list.iter().enumerate() {
                        for l in 0..8 {
                            let far = relative_distance(&a.numbers[i][l], &b.numbers[i][l]);
                            assert!(far <= f64::from(b.relative_errors[i][l]), "{}: {} {master:?}: {far:.1e} beyond its error", old.head.name, w.system);
                            (numbers, differ, largest) = (numbers + 1, differ + (far > 0.0) as usize, largest.max(far));
                        }
                    }
                }
                println!("{}: {} ways, {numbers} complex numbers, {differ} differ, at most {largest:.1e}, all within the error received", old.head.name, old.head.ways.len());
            });
        }
    });
}

#[test]
#[ignore = "needs the data"]
fn planted_errors_are_refused() {
    let (all, masters) = nodes();
    let (old, new) = &all[0];
    let data = folder("PP_TTH_DATA_DIR");
    let trial = trial("planted");
    let path = trial.join("nodes/X.node");
    let whole = std::fs::read(data.join("nodes").join(format!("{}.node", new.head.name))).unwrap();
    let refused = |bytes: &[u8]| {
        std::fs::write(&path, bytes).unwrap();
        Node::open(&path).and_then(|n| n.check()).err().map(|e| e.to_string())
    };
    assert_eq!(refused(&whole), None);
    // One damaged bit at 60 places all over the file, and a file that was cut.
    for k in 0..60 {
        let mut bad = whole.clone();
        let place = k * (whole.len() - 1) / 59;
        bad[place] ^= 1 << (k % 8);
        assert!(refused(&bad).is_some(), "byte {place}");
    }
    assert!(refused(&whole[..whole.len() - 1]).is_some());
    std::fs::write(&path, &whole).unwrap();

    // Another index under the right name: two integrals of one way exchanged.
    let index_path = std::fs::read_dir(trial.join("slots")).unwrap().next().unwrap().unwrap().path();
    let index = Slots::read(&index_path).unwrap();
    let keys: Vec<_> = {
        let mut seen = std::collections::BTreeMap::new();
        for w in &new.head.ways {
            seen.insert((w.system.clone(), w.placement), index.way(&w.system, w.placement, &w.functions).unwrap().to_vec());
        }
        seen.into_iter().collect()
    };
    let wrong = |change: &dyn Fn(usize, &mut Vec<u16>)| {
        let ways: Vec<_> = keys.iter().enumerate().map(|(n, ((system, placement), slots))| {
            let mut slots = slots.clone();
            change(n, &mut slots);
            (system.as_str(), *placement, &masters[system][..], slots)
        }).collect();
        Slots::new(&new.head.mh2_over_mt2, &ways).unwrap()
    };
    // A way with three integrals that other ways have too.
    let victim = old.head.ways.iter().find(|w| w.system == "M3e653590b0").expect("a way of the release");
    let n = keys.iter().position(|((s, p), _)| *s == victim.system && *p == victim.placement).unwrap();
    let exchanged = wrong(&|k, slots| if k == n { slots.swap(0, 1) });
    let good_index = std::fs::read(&index_path).unwrap();
    std::fs::remove_file(&index_path).unwrap();
    let why = Node::open(&path).err().expect("no index").to_string();
    assert!(why.contains("is not in the data folder"), "{why}");
    let elsewhere = trial.join("elsewhere");
    std::fs::copy(exchanged.write(&elsewhere).unwrap(), &index_path).unwrap();
    let why = Node::open(&path).err().expect("a wrong index").to_string();
    assert!(why.contains("is not the index that"), "{why}");
    println!("wrong index: {why}");

    // The writer with that index: the same integral with two values.
    let target = elsewhere.join("nodes/Y.node");
    let why = writer(old, &masters, |w| w.eps == victim.eps).finish(&target).err().expect("values that differ").to_string();
    assert!(why.contains("should be the same integral") && !target.exists(), "{why}");
    println!("exchanged: {why}");

    // A node with the two ways of few systems only.
    std::fs::write(&index_path, &good_index).unwrap();
    let small = trial.join("nodes/Z.node");
    writer(old, &masters, |w| w.system == victim.system).finish(&small).unwrap();
    let node = Node::open(&small).unwrap();
    node.check().unwrap();
    assert_eq!(node.head.format, "pp_tth-node-2");
    let absent = old.head.ways.iter().find(|w| node.find(&w.system, w.placement, &w.eps).is_none() && w.eps == victim.eps).unwrap();
    let why = node.missing(&absent.system, absent.placement, &absent.eps, &masters[&absent.system]).to_string();
    assert!(why.contains("the integral [") && why.contains(&absent.system), "{why}");
    println!("missing: {why}");
    println!("a node of {} ways was given, {} can be read, {} bytes", old.head.ways.iter().filter(|w| w.system == victim.system).count(), node.head.ways.len(), std::fs::metadata(&small).unwrap().len());
    std::fs::remove_dir_all(&trial).unwrap();
}

/// What a new point would go through: end values in, file out, nothing between.
#[test]
#[ignore = "needs the data"]
fn written_again_it_is_the_same_file() {
    let (all, masters) = nodes();
    let (old, new) = &all[0];
    let trial = trial("again");
    let path = trial.join("nodes/A.node");
    let (head, report) = writer(old, &masters, |_| true).finish_and_tell(&path).unwrap();
    assert_eq!(head.ways.len(), new.head.ways.len());
    let again = Node::open(&path).unwrap();
    for (a, b) in again.head.ways.iter().zip(&new.head.ways) {
        assert_eq!((&a.system, a.placement, &a.eps, a.digits, a.hops, &a.from), (&b.system, b.placement, &b.eps, b.digits, b.hops, &b.from));
        let list = &masters[&a.system];
        assert!(again.values(a, list).unwrap() == new.values(b, list).unwrap(), "{}", a.system);
    }
    let report = report.expect("version 2");
    assert!(report.integrals > 10_000 && Path::new(&path).exists());
    std::fs::remove_dir_all(&trial).unwrap();
}
