//! A node there and back, and what the reader refuses.
use std::collections::BTreeMap;
use std::path::PathBuf;
use twoloop_data::charts::Placement;
use twoloop_data::node::{Block, Head, LANES, Node, Number, Values, Writer};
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

fn masters(n: usize) -> Vec<Index> {
    (0..n).map(|i| std::array::from_fn(|k| (i * (k + 3) % 5) as i8 - 1)).collect()
}

fn values(n: usize, bits: usize) -> Values {
    let number = |i: usize| {
        let digits: String = (0..bits / 4 + 9).map(|k| char::from_digit(((i * 7 + k * k + 3 * k * i + 1) % 16) as u32, 16).unwrap()).collect();
        let sign = if i % 3 == 0 { "-" } else { "" };
        Number::from_hexadecimal(&format!("{sign}1.{digits}@{}", (i % 41) as i32 - 20), bits).unwrap()
    };
    Values {
        numbers: (0..n).map(|m| std::array::from_fn(|l| if m == 1 { [Number::ZERO, Number::ZERO] } else { [number(16 * m + 2 * l), number(16 * m + 2 * l + 1)] })).collect(),
        relative_errors: (0..n).map(|m| [if m == 1 { 0.0 } else { 3e-31 * (m + 1) as f32 }; LANES]).collect(),
    }
}

fn place(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("twoloop-node-{name}-{}.node", std::process::id()))
}

fn write(path: &std::path::Path, bits: usize) -> (Vec<Index>, Values) {
    let (m, v) = (masters(9), values(9, bits));
    let mut writer = Writer::new(head(bits), 3).unwrap();
    for (system, placement, eps) in [("A", Placement::Identity, "e601"), ("A", Placement::Tops, "e601"), ("B", Placement::Identity, "e701")] {
        writer.add(&Block { system, placement, eps, masters: &m, values: &v, from: Some("T2"), hops: 2 }).unwrap();
    }
    writer.finish(path).unwrap();
    (m, v)
}

#[test]
fn there_and_back_with_different_precision() {
    for bits in [64, 136, 168, 256] {
        let path = place(&format!("bits{bits}"));
        let (m, v) = write(&path, bits);
        let node = Node::open(&path).unwrap();
        node.check().unwrap();
        assert!(node.find("A", Placement::Beams, "e601").is_none());
        let entry = node.find("A", Placement::Tops, "e601").unwrap();
        assert_eq!((entry.hops, entry.from.as_deref(), entry.digits), (2, Some("T2"), 29.5));
        assert_eq!(node.values(entry, &m).unwrap(), v);
        // Another list of integrals, also in another order, is refused.
        let mut other = m.clone();
        other.swap(0, 2);
        assert!(matches!(node.values(entry, &other), Err(Error::Data(_))));
        std::fs::remove_file(&path).unwrap();
    }
}

#[test]
fn every_damaged_byte_is_seen() {
    let path = place("damage");
    write(&path, 64);
    let good = std::fs::read(&path).unwrap();
    for i in 0..good.len() {
        let mut bad = good.clone();
        bad[i] ^= 0x10;
        std::fs::write(&path, &bad).unwrap();
        assert!(Node::open(&path).and_then(|n| n.check()).is_err(), "byte {i}");
    }
    for size in [0, 5, 40, good.len() / 2, good.len() - 1] {
        std::fs::write(&path, &good[..size]).unwrap();
        assert!(Node::open(&path).and_then(|n| n.check()).is_err(), "cut at {size}");
    }
    std::fs::remove_file(&path).unwrap();
}

#[test]
fn what_cannot_be_written() {
    let (m, v) = (masters(3), values(3, 64));
    let block = |eps| Block { system: "A", placement: Placement::Identity, eps, masters: &m, values: &v, from: None, hops: 0 };
    let mut writer = Writer::new(head(64), 1).unwrap();
    writer.add(&block("e601")).unwrap();
    assert!(writer.add(&block("e601")).is_err(), "twice");
    assert!(writer.add(&block("e999")).is_err(), "unknown eps");
    let mut wrong = v.clone();
    wrong.relative_errors[0][0] = 0.0;
    assert!(writer.add(&Block { values: &wrong, ..block("e701") }).is_err(), "exact without reason");
    assert!(writer.add(&Block { values: &values(3, 168), ..block("e701") }).is_err(), "other precision");
    let mut h = head(64);
    h.invariants[2] = "1.5".into();
    assert!(Writer::new(h, 1).is_err(), "no fraction");
    assert!(Writer::new(head(60), 1).is_err(), "odd precision");
}
