//! Version 2 of a node: every integral once. What is taken, what is said, what is refused.
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use twoloop_data::charts::Placement::{self, Beams, Identity, Tops};
use twoloop_data::node::{Block, Head, LANES, Node, Number, Values, Writer};
use twoloop_data::once::{Report, Slots};
use twoloop_data::{Error, Index};

fn eps(d: u32) -> Vec<String> {
    (1..=4).flat_map(|i| [format!("{i}/{d}"), format!("-{i}/{d}")]).collect()
}

fn head(bits: usize) -> Head {
    Head {
        format: String::new(),
        name: "X1".into(),
        invariants: ["12", "-147/50", "-19/5", "-399/100", "-73/25"].map(String::from),
        mh2_over_mt2: "13/25".into(),
        energy_gev: 600.0,
        bits,
        eps: BTreeMap::from([("e601".into(), eps(601)), ("e701".into(), eps(701))]),
        made_by: "test".into(),
        ways: vec![],
    }
}

/// Powers that tell the system and the place.
fn masters(system: &str, n: usize) -> Vec<Index> {
    (0..n).map(|i| std::array::from_fn(|k| if k == 10 { i as i8 } else { (system.len() + k) as i8 % 3 })).collect()
}

/// A data folder of its own that goes away.
struct Folder(PathBuf);

impl Folder {
    fn new(name: &str) -> Self {
        let path = std::env::temp_dir().join(format!("twoloop-once-{name}-{}", std::process::id()));
        std::fs::create_dir_all(path.join("nodes/grown")).unwrap();
        Self(path)
    }

    fn node(&self) -> PathBuf {
        self.0.join("nodes/X1.node")
    }
}

impl Drop for Folder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// Slot 4 is an integral that is exactly zero.
const ZERO: u16 = 4;

/// A way with the slots of its integrals, its stated error, and a shift of all its values in
/// units of 2^-`.1`.
#[derive(Clone)]
struct Way(&'static str, Placement, &'static [u16], f32, Option<i32>);

const GOOD: f32 = 1e-28;

fn usual() -> Vec<Way> {
    vec![
        Way("A.x", Identity, &[0, 1, 2, 3, ZERO, 5], GOOD, None),
        Way("B", Identity, &[3, 1, 7], 2e-28, None),
        Way("B-v2", Beams, &[7, 3], 2e-28, None),
        Way("C", Tops, &[1, 3, 8, 7], 3e-28, None),
    ]
}

fn index(ways: &[Way]) -> Slots {
    let lists: Vec<Vec<Index>> = ways.iter().map(|w| masters(w.0, w.2.len())).collect();
    let ways: Vec<_> = ways.iter().zip(&lists).map(|(w, m)| (w.0, w.1, &m[..], w.2.to_vec())).collect();
    Slots::new("13/25", &ways).unwrap()
}

/// `1.(slot, lane, part)` and a shift far behind the point.
fn values(way: &Way, bits: usize, set: usize) -> Values {
    let number = |slot: u16, lane: usize, part: usize| {
        let (sign, lead) = (if (slot as usize + part) % 2 == 1 { "-" } else { "" }, format!("{:02x}{lane:x}{part:x}{set:x}", slot + 16));
        let mut digits = vec![b'0'; bits / 4 - lead.len() - 1];
        if let Some(bit) = way.4 {
            digits[bit as usize / 4 - lead.len()] = b'1';
        }
        Number::from_hexadecimal(&format!("{sign}1.{lead}{}@{}", String::from_utf8(digits).unwrap(), i32::from(slot) - 3), bits).unwrap()
    };
    let zero = [const { [Number::ZERO, Number::ZERO] }; LANES];
    Values {
        numbers: way.2.iter().map(|s| if *s == ZERO { zero.clone() } else { std::array::from_fn(|l| [number(*s, l, 0), number(*s, l, 1)]) }).collect(),
        relative_errors: way.2.iter().map(|s| [if *s == ZERO { 0.0 } else { way.3 }; LANES]).collect(),
    }
}

fn writer(ways: &[Way], bits: usize, sets: &[&str]) -> Writer {
    let mut writer = Writer::new(head(bits), 3).unwrap();
    for (n, w) in ways.iter().enumerate() {
        for (k, eps) in sets.iter().enumerate() {
            writer.add(&Block { system: w.0, placement: w.1, eps, masters: &masters(w.0, w.2.len()), values: &values(w, bits, k), from: Some("T2"), hops: 1 + n as u32 }).unwrap();
        }
    }
    writer
}

fn write(folder: &Folder, ways: &[Way], bits: usize) -> (Node, Report) {
    index(ways).write(&folder.0).unwrap();
    let (head, report) = writer(ways, bits, &["e601", "e701"]).finish_and_tell(&folder.node()).unwrap();
    let node = Node::open(&folder.node()).unwrap();
    assert_eq!(node.head, head);
    assert_eq!(head.format, "pp_tth-node-2");
    node.check().unwrap();
    (node, report.unwrap())
}

fn read(node: &Node, way: &Way, eps: &str) -> Values {
    node.values(node.find(way.0, way.1, eps).unwrap(), &masters(way.0, way.2.len())).unwrap()
}

fn message<T>(result: Result<T, Error>) -> String {
    result.err().expect("must be refused").to_string()
}

#[test]
fn reads_like_version_1() {
    for bits in [136, 168, 256] {
        let folder = Folder::new(&format!("like{bits}"));
        let ways = usual();
        let (node, report) = write(&folder, &ways, bits);
        assert_eq!((report.places, report.integrals, report.compared, report.disagree, report.largest), (30, 16, 6, 0, 0.0));
        assert!(report.to_string().ends_with("All copies agree within three times their stated errors."));
        let old = folder.0.join("nodes/grown/old.node");
        writer(&ways, bits, &["e601", "e701"]).finish_by_ways(&old).unwrap();
        let old = Node::open(&old).unwrap();
        for w in &ways {
            for eps in ["e601", "e701"] {
                let (new, before) = (read(&node, w, eps), read(&old, w, eps));
                assert_eq!(new.numbers, before.numbers);
                // The best copy of each integral, all copies being equal.
                let best = |s: &u16| if *s == ZERO { 0.0 } else { ways.iter().filter(|v| v.2.contains(s)).map(|v| v.3).fold(1.0, f32::min) };
                assert_eq!(new.relative_errors, w.2.iter().map(|s| [best(s); LANES]).collect::<Vec<_>>());
                let (a, b) = (node.find(w.0, w.1, eps).unwrap(), old.find(w.0, w.1, eps).unwrap());
                assert_eq!((&a.functions, a.masters, a.eps.as_str()), (&b.functions, b.masters, eps));
            }
        }
        // The digests by which transports are told apart differ.
        let mut names: Vec<_> = node.head.ways.iter().map(|w| &w.blake3).collect();
        names.sort();
        names.dedup();
        assert_eq!(names.len(), 8);
    }
}

#[test]
fn a_bad_copy_with_a_small_error_does_not_win() {
    let folder = Folder::new("vote");
    let mut ways = usual();
    // Differs in bit 66 and says 1e-35.
    ways.push(Way("D", Identity, &[1, 3, 7], 1e-35, Some(66)));
    let (node, report) = write(&folder, &ways, 168);
    assert_eq!((report.disagree, report.disagreements.len()), (6, 2));
    let told = &report.disagreements[0];
    assert_eq!((told.way.as_str(), told.integrals, told.outvoted), ("D Identity e601", 3, 3));
    assert!(told.distance > 1e-21 && told.distance < 1e-19 && told.stated < 1e-27, "{told:?}");
    assert_eq!(report.disputed.len(), 6);
    assert!(report.disputed.iter().all(|d| d.contains(" taken, not D Identity e")), "{:?}", report.disputed);
    let text = report.to_string();
    let line = text.lines().find(|l| l.trim().starts_with("D ")).expect("the bad system has a line");
    assert!(line.split_whitespace().take(4).eq(["D", "2", "6", "6"]) && line.contains(" against "), "{text}");
    let (good, a) = (values(&ways[0], 168, 0), read(&node, &ways[0], "e601"));
    assert_eq!(a.numbers, good.numbers, "the copy of the others");
    // Integral 1 has the bad copy, integral 0 has none. The error covers the spread.
    assert!(a.relative_errors[1].iter().all(|e| f64::from(*e) >= told.distance * 0.1 && *e > 1e-21));
    assert_eq!(a.relative_errors[0], [GOOD; LANES]);
    assert_eq!(read(&node, &ways[4], "e601").numbers[0], good.numbers[1], "the bad way reads the good value too");
}

#[test]
fn two_that_disagree_are_both_named() {
    let folder = Folder::new("two");
    let ways = vec![Way("A", Identity, &[0, 1], GOOD, None), Way("B", Tops, &[1, 2], GOOD, Some(70))];
    let (node, report) = write(&folder, &ways, 168);
    let told = &report.disagreements[0];
    assert_eq!((report.disagree, told.integrals, told.outvoted), (2, 1, 0));
    let text = report.to_string();
    assert!(text.contains(" 2         2        0 ") && text.contains("A Identity e601") && text.contains("B Tops e601"), "{text}");
    for (way, place) in [(&ways[0], 1), (&ways[1], 0)] {
        assert!(read(&node, way, "e601").relative_errors[place].iter().all(|e| f64::from(*e) >= report.largest * 0.1 && *e > 1e-23));
    }
}

/// Two families agree, one does not, and two bad copies lie on both sides: the error covers the
/// distance of the two that are furthest apart, though a middle vote would be zero.
#[test]
fn the_error_covers_any_two_copies() {
    let folder = Folder::new("pairs");
    let mut ways = usual();
    ways.push(Way("D", Identity, &[3], GOOD, Some(66)));
    let (node, one) = write(&folder, &ways, 168);
    let alone = read(&node, &ways[1], "e601").relative_errors[0];
    assert!(alone.iter().all(|e| f64::from(*e) >= one.largest));
    ways.push(Way("F", Identity, &[3], GOOD, Some(62)));
    let (node, both) = write(&folder, &ways, 168);
    assert!(both.largest > 10.0 * one.largest);
    let good = values(&ways[1], 168, 0).numbers[0].clone();
    for way in &ways[..4] {
        let (place, got) = (way.2.iter().position(|s| *s == 3).unwrap(), read(&node, way, "e601"));
        assert!(got.numbers[place] == good && got.relative_errors[place].iter().all(|e| f64::from(*e) >= both.largest));
    }
}

#[test]
fn a_wrong_index_writes_nothing() {
    let folder = Folder::new("exchanged");
    let mut wrong = usual();
    wrong[1].2 = &[1, 3, 7];
    index(&wrong).write(&folder.0).unwrap();
    let why = message(writer(&usual(), 168, &["e601"]).finish(&folder.node()));
    assert!(why.contains("should be the same integral") && why.contains("A.x Identity e601") && why.contains("B Identity e601"), "{why}");
    // Zero in one copy, a number in the other.
    wrong[1].2 = &[3, 1, ZERO];
    std::fs::remove_dir_all(folder.0.join("slots")).unwrap();
    index(&wrong).write(&folder.0).unwrap();
    assert!(message(writer(&usual(), 168, &["e601"]).finish(&folder.node())).contains("should be the same integral"));
    assert!(!folder.node().exists());
}

#[test]
fn a_missing_integral_has_a_name() {
    let folder = Folder::new("missing");
    let mut ways = usual();
    // Never carried, but all its integrals come with A.x.
    ways.push(Way("E", Identity, &[5, 0], GOOD, None));
    index(&ways).write(&folder.0).unwrap();
    let path = folder.node();
    writer(&ways[..1], 168, &["e601"]).finish(&path).unwrap();
    let node = Node::open(&path).unwrap();
    node.check().unwrap();
    assert_eq!(read(&node, &ways[4], "e601").numbers, values(&ways[4], 168, 0).numbers);
    assert!(node.find("B", Identity, "e601").is_none() && node.find("A.x", Identity, "e701").is_none());
    let list = masters("B", 3);
    let why = node.missing("B", Identity, "e601", &list).to_string();
    assert!(why.contains("X1") && why.contains(&format!("the integral {:?} of B", list[2])), "{why}");
    let why = node.missing("A.x", Identity, "e701", &masters("A.x", 6)).to_string();
    assert!(why.contains(&format!("{:?}", masters("A.x", 6)[0])) && why.contains("e701"), "{why}");
    // An entry made by hand gives no zero either.
    let mut entry = node.find("E", Identity, "e601").unwrap().clone();
    (entry.system, entry.masters, entry.functions) = ("B".into(), 3, twoloop_data::digest_of_masters(&list));
    assert!(message(node.values(&entry, &list)).contains(&format!("{:?}", list[2])));
    // Another list of integrals, also in another order.
    let mut other = masters("A.x", 6);
    other.swap(0, 2);
    assert!(message(node.values(node.find("A.x", Identity, "e601").unwrap(), &other)).contains("other integrals"));
}

#[test]
fn the_index_must_be_the_one_named() {
    let folder = Folder::new("digest");
    write(&folder, &usual(), 168);
    let file = std::fs::read_dir(folder.0.join("slots")).unwrap().next().unwrap().unwrap().path();
    let mut other = usual();
    other[3].2 = &[1, 3, 7, 8];
    let elsewhere = Folder::new("digest-other");
    let wrong = index(&other).write(&elsewhere.0).unwrap();
    std::fs::copy(wrong, &file).unwrap();
    assert!(message(Node::open(&folder.node())).contains("is not the index that"));
    std::fs::remove_file(&file).unwrap();
    assert!(message(Node::open(&folder.node())).contains("is not in the data folder"));
}

#[test]
fn every_damaged_byte_is_seen() {
    let folder = Folder::new("damage");
    write(&folder, &[Way("A", Identity, &[0, 1], GOOD, None), Way("B", Tops, &[1], GOOD, None)], 64);
    let seen = |path: &Path, whole: &Path| {
        let good = std::fs::read(path).unwrap();
        let mut without_effect = 0;
        for i in 0..good.len() {
            let mut bad = good.clone();
            bad[i] ^= 0x10;
            std::fs::write(path, &bad).unwrap();
            let result = Node::open(whole).and_then(|n| n.check());
            // The digest of the index is that of its contents. Some bits of a packed file mean
            // nothing, such as bit 4 of the fifth byte; then the contents must be the same.
            if path != whole && result.is_ok() {
                assert_eq!(zstd::decode_all(&bad[..]).unwrap(), zstd::decode_all(&good[..]).unwrap());
                without_effect += 1;
                continue;
            }
            assert!(result.is_err(), "{} byte {i}", path.display());
        }
        assert!(without_effect < 4, "{without_effect}");
        for size in [0, 5, 40, good.len() / 2, good.len() - 1] {
            std::fs::write(path, &good[..size]).unwrap();
            assert!(Node::open(whole).and_then(|n| n.check()).is_err(), "{} cut at {size}", path.display());
        }
        std::fs::write(path, &good).unwrap();
        Node::open(whole).unwrap().check().unwrap();
    };
    seen(&folder.node(), &folder.node());
    let index = std::fs::read_dir(folder.0.join("slots")).unwrap().next().unwrap().unwrap().path();
    seen(&index, &folder.node());
}

#[test]
fn without_an_index_of_all_ways_version_1_is_written() {
    let folder = Folder::new("none");
    let (head, report) = writer(&usual(), 168, &["e601"]).finish_and_tell(&folder.node()).unwrap();
    assert!(report.is_none() && head.format == "pp_tth-node-1");
    index(&usual()[..3]).write(&folder.0).unwrap();
    assert_eq!(writer(&usual(), 168, &["e601"]).finish(&folder.node()).unwrap().format, "pp_tth-node-1");
    assert_eq!(writer(&usual()[..3], 168, &["e601"]).finish(&folder.node()).unwrap().format, "pp_tth-node-2");
}
