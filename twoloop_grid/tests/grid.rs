//! Choice of a start, growth, archives: with small invented nodes.
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use twoloop_data::digest_of_masters;
use twoloop_data::node::{Block, Head, Number, Values, Writer};
use twoloop_data::system::Index;
use twoloop_grid::{Error, Goal, Grid, GrowthRule, Kept, Placement, Wanted, Walls, archive, placed, read_head, second, verify};

const MH2: &str = "2343056035488559/4503599627370496";
const GOAL: Goal = Goal { digits: 20, reserve: 9, largest_rate: 8.0, check: 2 };

/// A folder that goes away with its value.
struct Folder(PathBuf);
impl Folder {
    fn new(name: &str) -> Self {
        let path = std::env::temp_dir().join(format!("twoloop-grid-{}-{name}", std::process::id()));
        fs::create_dir_all(&path).unwrap();
        Self(path)
    }
}
impl Drop for Folder {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

const MASTERS: [Index; 1] = [[1; 11]];
const SETS: [&str; 2] = ["e3001", "e2003"];

fn eps(set: &str) -> Vec<String> {
    let n = &set[1..];
    (1..=4).flat_map(|k| [format!("{k}/{n}"), format!("-{k}/{n}")]).collect()
}

/// Bytes of a node with the system S at the given images, at the first `sets` sets of eps.
fn node_with(name: &str, x: [&str; 5], placements: &[Placement], hops: u32, sets: usize) -> Vec<u8> {
    let head = Head {
        format: String::new(),
        name: name.into(),
        invariants: x.map(str::to_owned),
        mh2_over_mt2: MH2.into(),
        energy_gev: 500.0,
        bits: 64,
        eps: SETS.iter().map(|s| (s.to_string(), eps(s))).collect(),
        made_by: "test".into(),
        ways: vec![],
    };
    let mut writer = Writer::new(head, 1).unwrap();
    for (i, placement) in placements.iter().enumerate() {
        for set in &SETS[..sets] {
            let number = Number::from_hexadecimal(&format!("{}.{}", i + 1, name.len()), 64).unwrap();
            let values = Values {
                numbers: vec![std::array::from_fn(|_| [number.clone(), number.clone()])],
                relative_errors: vec![[1e-25; 8]],
            };
            writer.add(&Block { system: "S", placement: *placement, eps: set, masters: &MASTERS, values: &values, from: None, hops }).unwrap();
        }
    }
    let folder = Folder::new(&format!("make-{name}-{:?}", std::thread::current().id()));
    let path = folder.0.join("x.node");
    writer.finish(&path).unwrap();
    fs::read(path).unwrap()
}

fn node(name: &str, x: [&str; 5], placements: &[Placement], hops: u32) -> Vec<u8> {
    node_with(name, x, placements, hops, 1)
}

fn put(folder: &Path, name: &str, bytes: &[u8]) -> PathBuf {
    let path = folder.join(format!("{name}.node"));
    fs::write(&path, bytes).unwrap();
    path
}

fn walls() -> Walls {
    // s12 = 4, t13 = 1, t14 = 1, t23 = 1, t24 = 1
    let wall = |i: usize, c: f64| std::array::from_fn(|k| if k == 0 { c } else if k == i { 1.0 } else { 0.0 });
    Walls { forms: vec![wall(1, -4.0), wall(2, -1.0), wall(3, -1.0), wall(4, -1.0), wall(5, -1.0)] }
}

const ALL: [Placement; 4] = Placement::ALL;
const A: [&str; 5] = ["10", "-1", "-2", "-3", "-4"];

fn want<'a>(eps: &'a [String]) -> Wanted<'a> {
    static FUNCTIONS: std::sync::LazyLock<String> = std::sync::LazyLock::new(|| digest_of_masters(&MASTERS));
    Wanted { system: "S", functions: &FUNCTIONS, eps, mh2_over_mt2: MH2 }
}

#[test]
fn one_node_serves_four_points() {
    let f = Folder::new("four");
    put(&f.0, "A", &node("A", A, &ALL, 0));
    let grid = Grid::open(&[&f.0, &f.0.join("grown")]).unwrap();
    assert!(grid.damaged.is_empty());
    let eps = eps("e3001");
    for p in Placement::ALL {
        let target = placed(&[10.1, -1.0, -2.0, -3.0, -4.0], p);
        let starts = grid.starts(&want(&eps), &walls(), &target, &GOAL);
        assert_eq!(starts.len(), 4);
        assert_eq!(starts[0].placement, p);
        assert!(starts[0].samples < starts[1].samples);
    }
    // Other values of eps, other masters, another system: no start.
    let other = ["1/2003".to_string()];
    assert!(grid.starts(&want(&other), &walls(), &[10.0, -1.0, -2.0, -3.0, -4.0], &GOAL).is_empty());
    let wrong = Wanted { functions: "g", ..want(&eps) };
    assert!(grid.starts(&wrong, &walls(), &[10.0, -1.0, -2.0, -3.0, -4.0], &GOAL).is_empty());
}

#[test]
fn a_start_has_all_values_of_eps_at_one_image() {
    let f = Folder::new("sets");
    put(&f.0, "A", &node_with("A", A, &ALL, 0, 2));
    put(&f.0, "B", &node_with("B", A, &ALL, 0, 1));
    let both = [eps("e2003"), eps("e3001")].concat();
    let starts = Grid::open(&[&f.0]).unwrap().starts(&want(&both), &walls(), &[10.1, -1.0, -2.0, -3.0, -4.0], &GOAL);
    assert_eq!(starts.len(), 4);
    assert!(starts.iter().all(|s| s.node == "A" && s.sets.len() == 2));
}

#[test]
fn of_two_equal_starts_the_one_with_fewer_hops_goes_first() {
    let f = Folder::new("hops");
    put(&f.0, "A", &node("A", A, &ALL[..1], 1));
    put(&f.0, "B", &node("B", A, &ALL[..1], 0));
    let eps = eps("e3001");
    let starts = Grid::open(&[&f.0]).unwrap().starts(&want(&eps), &walls(), &[11.0, -1.0, -2.0, -3.0, -4.0], &GOAL);
    assert_eq!(starts.iter().map(|s| s.node.as_str()).collect::<Vec<_>>(), ["B", "A"]);
}

#[test]
fn a_node_at_the_target_goes_before_all_others() {
    let f = Folder::new("same");
    put(&f.0, "A", &node("A", A, &ALL[..1], 2));
    put(&f.0, "B", &node("B", ["10001/1000", "-1", "-2", "-3", "-4"], &ALL[..1], 0));
    let eps = eps("e3001");
    let starts = Grid::open(&[&f.0]).unwrap().starts(&want(&eps), &walls(), &[10.0, -1.0, -2.0, -3.0, -4.0], &GOAL);
    assert_eq!(starts[0].samples, starts[1].samples, "both at the floor");
    assert_eq!(starts[0].node, "A");
}

#[test]
fn a_second_start_is_really_another_one() {
    let f = Folder::new("second");
    put(&f.0, "A", &node("A", A, &ALL[..1], 0));
    put(&f.0, "B", &node("B", ["10", "-1001/1000", "-2001/1000", "-3001/1000", "-4"], &ALL[..1], 0));
    let (eps, target) = (eps("e3001"), [10.5, -1.5, -2.0, -3.0, -4.0]);
    let starts = Grid::open(&[&f.0]).unwrap().starts(&want(&eps), &walls(), &target, &GOAL);
    assert_eq!(starts.len(), 2);
    assert_eq!(second(&starts, &walls()), None, "B is A again");
    put(&f.0, "C", &node("C", ["14", "-5", "-1", "-6", "-2"], &ALL[..1], 0));
    let starts = Grid::open(&[&f.0]).unwrap().starts(&want(&eps), &walls(), &target, &GOAL);
    assert_eq!(second(&starts, &walls()).unwrap().node, "C");
}

#[test]
fn growth_keeps_what_is_far_and_good() {
    let f = Folder::new("growth");
    put(&f.0, "A", &node("A", A, &ALL[..1], 1));
    let (eps, rule) = (eps("e3001"), GrowthRule::default());
    let grid = Grid::open(&[&f.0]).unwrap();
    let start = |x| grid.starts(&want(&eps), &walls(), &x, &GOAL)[0].clone();
    let (far, near) = (start([14.0, -4.0, -2.0, -1.0, -4.0]), start([10.000001, -1.0, -2.0, -3.0, -4.0]));
    assert_eq!(rule.judge(far.hops + 1, far.samples, 20.0, &GOAL), Kept::Yes);
    assert_eq!(rule.judge(near.hops + 1, near.samples, 20.0, &GOAL), Kept::NearAlready);
    assert_eq!(rule.judge(far.hops + 1, far.samples, 15.9, &GOAL), Kept::TooFewDigits);
    assert_eq!(rule.judge(far.hops + 1, far.samples, f64::NAN, &GOAL), Kept::TooFewDigits);
    assert_eq!(rule.judge(4, far.samples, 20.0, &GOAL), Kept::TooManyHops);
}

#[test]
fn a_damaged_node_is_left_out_and_named() {
    let f = Folder::new("damaged");
    let good = node("A", A, &ALL, 0);
    put(&f.0, "A", &good);
    let mut head = node("B", A, &ALL, 0);
    head[40] ^= 1;
    put(&f.0, "B", &head);
    put(&f.0, "C", &good); // a node under another name
    put(&f.0, "D", &node("D", A, &ALL, 0)[..200]);
    put(&f.0, "E", b"");
    let cut = node("F", A, &ALL, 0);
    put(&f.0, "F", &cut[..cut.len() - 1]); // the last block is short
    let grid = Grid::open(&[&f.0]).unwrap();
    assert_eq!(grid.nodes().map(|n| n.name.as_str()).collect::<Vec<_>>(), ["A"]);
    assert_eq!(grid.damaged.len(), 5);
    // A changed block is found by its digest.
    let mut block = good;
    *block.last_mut().unwrap() ^= 1;
    let path = put(&f.0, "A", &block);
    assert!(read_head(&path).is_ok());
    assert!(matches!(verify(&path), Err(Error::Data(_))));
}

#[test]
fn pack_and_install() {
    let (f, g) = (Folder::new("pack"), Folder::new("install"));
    let paths = [put(&f.0, "A", &node("A", A, &ALL, 0)), put(&f.0, "B", &node("B", A, &ALL[..2], 1))];
    let file = f.0.join("grid.tar");
    archive::pack(&paths, "two", &file).unwrap();
    assert!(archive::pack(&paths, "two", &file).is_err(), "an archive is never replaced");
    let again = f.0.join("again.tar");
    archive::pack(&[paths[1].clone(), paths[0].clone()], "two", &again).unwrap();
    assert_eq!(fs::read(&file).unwrap(), fs::read(&again).unwrap(), "the same nodes give the same bytes");
    let nodes = g.0.join("nodes/grown");
    assert_eq!(archive::install(&file, &nodes).unwrap().added, ["A", "B"]);
    assert_eq!(archive::install(&file, &nodes).unwrap().present, ["A", "B"]);
    assert_eq!(fs::read(nodes.join("A.node")).unwrap(), fs::read(&paths[0]).unwrap());
    assert_eq!(fs::read_dir(&nodes).unwrap().count(), 2, "nothing is left beside the nodes");
    // Another node under a name that is taken: nothing is installed.
    fs::write(nodes.join("B.node"), node("B", A, &ALL[..1], 0)).unwrap();
    fs::remove_file(nodes.join("A.node")).unwrap();
    assert!(archive::install(&file, &nodes).is_err());
    assert!(!nodes.join("A.node").exists());
}

#[test]
fn every_changed_or_lost_byte_of_an_archive_is_refused() {
    let (f, g) = (Folder::new("bytes"), Folder::new("bytes-to"));
    let path = put(&f.0, "A", &node("A", A, &ALL, 0));
    let file = f.0.join("grid.tar");
    archive::pack(&[path.clone()], "one", &file).unwrap();
    let bytes = fs::read(&file).unwrap();
    let size = fs::read(&path).unwrap().len();
    let begin = bytes.windows(8).position(|w| w == b"PPTTHND1").unwrap();
    let bad = f.0.join("bad.tar");
    for at in (begin..begin + size).step_by(7) {
        let mut changed = bytes.clone();
        changed[at] ^= 4;
        fs::write(&bad, changed).unwrap();
        assert!(archive::install(&bad, &g.0).is_err(), "byte {at}");
    }
    for end in [0, 100, 512, begin, begin + 50, begin + size - 1] {
        fs::write(&bad, &bytes[..end]).unwrap();
        assert!(archive::install(&bad, &g.0).is_err(), "cut at {end}");
    }
    assert_eq!(fs::read_dir(&g.0).unwrap().count(), 0);
}

#[test]
fn an_archive_cannot_write_elsewhere() {
    let (f, g) = (Folder::new("elsewhere"), Folder::new("elsewhere-to"));
    let bytes = node("A", A, &ALL, 0);
    let index = |name: &str| {
        let sum = blake3::hash(&bytes).to_hex().to_string();
        serde_json::json!({"format": "pp_tth-grid-1", "description": "", "nodes": {name: [bytes.len(), sum]}}).to_string()
    };
    let pack = |index: &str, entry: &str, kind: tar::EntryType| {
        let mut tar = tar::Builder::new(Vec::new());
        for (name, data, kind) in [("GRID.json", index.as_bytes(), tar::EntryType::Regular), (entry, &bytes[..], kind)] {
            let mut header = tar::Header::new_gnu();
            header.as_mut_bytes()[..name.len()].copy_from_slice(name.as_bytes());
            header.set_size(data.len() as u64);
            header.set_entry_type(kind);
            header.set_cksum();
            tar.append(&header, data).unwrap();
        }
        tar.into_inner().unwrap()
    };
    let file = f.0.join("x.tar");
    for (name, entry, kind) in [
        ("../A", "nodes/../A.node", tar::EntryType::Regular),
        ("A", "../A.node", tar::EntryType::Regular),
        ("A", "/tmp/A.node", tar::EntryType::Regular),
        ("A", "nodes/A.node", tar::EntryType::Symlink),
        ("A", "nodes/B.node", tar::EntryType::Regular),
    ] {
        fs::write(&file, pack(&index(name), entry, kind)).unwrap();
        assert!(archive::install(&file, &g.0).is_err(), "{entry}");
    }
    fs::write(&file, pack(&index("A"), "nodes/A.node", tar::EntryType::Regular)).unwrap();
    assert_eq!(archive::install(&file, &g.0).unwrap().added, ["A"]);
}

#[test]
fn a_run_adds_a_node_or_nothing() {
    let f = Folder::new("add");
    let folder = f.0.join("grown");
    let bytes = node("A", A, &ALL, 1);
    archive::add(&folder, "A", |file| file.write_all(&bytes)).unwrap();
    assert!(archive::add(&folder, "A", |file| file.write_all(&bytes)).is_err(), "never replaced");
    assert!(archive::add(&folder, "B", |file| file.write_all(&bytes)).is_err(), "holds another node");
    assert!(archive::add(&folder, "C", |file| file.write_all(&bytes[..99])).is_err());
    assert!(archive::add(&folder, "../D", |file| file.write_all(&bytes)).is_err());
    assert_eq!(fs::read_dir(&folder).unwrap().count(), 1);
    assert_eq!(Grid::open(&[&folder]).unwrap().nodes().count(), 1);
}
