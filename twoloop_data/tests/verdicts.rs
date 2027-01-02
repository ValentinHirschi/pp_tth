//! The word of a block is the worst one back to a block that was not carried, and nothing
//! that is missing or does not fit gives a good one.
use std::collections::BTreeMap;
use twoloop_data::Index;
use twoloop_data::charts::Placement;
use twoloop_data::node::{Block, Head, LANES, Node, Number, Values, Writer};
use twoloop_data::verdicts::{Chains, Convergence, Compared, Crossed, FORMAT, Segment, Verdicts, Way, Word, path, worst};

const NEAR: [&str; 5] = ["12", "-147/50", "-19/5", "-399/100", "-73/25"];
const FAR: [&str; 5] = ["20", "-5", "-6", "-7", "-8"];

/// A node with one block for `e601` at two placements.
fn node(name: &str, place: [&str; 5], from: Option<&str>, digit: u32) -> Node {
    let eps = (1..=8).map(|i| format!("{i}/601")).collect();
    let head = Head {
        format: String::new(),
        name: name.into(),
        invariants: place.map(String::from),
        mh2_over_mt2: "13/25".into(),
        energy_gev: 600.0,
        bits: 64,
        eps: BTreeMap::from([("e601".into(), eps)]),
        made_by: "test".into(),
        ways: vec![],
    };
    let mut writer = Writer::new(head, 3).unwrap();
    let masters: Vec<Index> = vec![std::array::from_fn(|k| k as i8)];
    for (placement, more) in [(Placement::Identity, 0), (Placement::Tops, 1)] {
        let number = Number::from_hexadecimal(&format!("{:x}", digit + more), 64).unwrap();
        let values = Values { numbers: vec![std::array::from_fn(|_| [number.clone(), number.clone()])], relative_errors: vec![[1e-10; LANES]] };
        writer.add(&Block { system: "A", placement, eps: "e601", masters: &masters, values: &values, from, hops: from.is_some() as u32 }).unwrap();
    }
    let file = std::env::temp_dir().join(format!("twoloop-verdicts-{name}-{digit}-{}-{:?}.node", std::process::id(), std::thread::current().id()));
    writer.finish(&file).unwrap();
    let node = Node::open(&file).unwrap();
    std::fs::remove_file(file).unwrap();
    node
}

const CONVERGENCE: Convergence = Convergence { cells: 1, samples: 100, own_error: 1e-30, pair: Some(0.05) };

fn piece(from: &str, to: &str, answer: Word) -> Segment {
    let crossed = Crossed { place: 0.5, surface: "s12-4".into(), difference: 1e-27, reason: "test".into() };
    let crossed = if matches!(answer, Word::Regular | Word::Crossed | Word::Stopped) { vec![crossed] } else { vec![] };
    Segment { from: from.into(), to: to.into(), answer, nearest: None, surfaces: "0".into(), crossed, convergence: Some(CONVERGENCE) }
}

/// The way of the block at `Identity`, from that of `start`.
fn way(node: &Node, start: Option<&Node>, segments: Vec<Segment>) -> Way {
    let entry = |n: &Node| n.find("A", Placement::Identity, "e601").unwrap().clone();
    let e = entry(node);
    Way {
        system: e.system,
        placement: e.placement,
        eps: e.eps,
        functions: e.functions,
        values: e.blake3,
        from: start.map(|n| n.head.name.clone()),
        start: start.map(|n| n.head.invariants.clone()),
        start_values: start.map(|n| entry(n).blake3),
        segments,
        origin: None,
        own_flow: None,
    }
}

fn verdicts(node: &Node, ways: Vec<Way>) -> Verdicts {
    Verdicts { format: FORMAT.into(), node: node.head.name.clone(), invariants: node.head.invariants.clone(), ways }
}

fn word(nodes: &[Node], files: &[Verdicts], placement: Placement) -> Word {
    let mut chains = Chains::default();
    for (node, file) in nodes.iter().zip(files) {
        chains.add(node, file.clone());
    }
    let last = nodes.last().unwrap();
    worst(&chains.of(nodes, last, last.find("A", placement, "e601").unwrap()))
}

#[test]
fn the_worst_word_of_the_chain_counts() {
    use Word::*;
    let nodes = [node("X1", NEAR, None, 3), node("X2", FAR, Some("X1"), 5)];
    for (first, second, whole) in [
        (OwnFlow, Clear, Clear),
        (OwnFlow, Regular, Regular),
        (OwnFlow, NotTested, NotTested),
        (OwnFlow, Stopped, Stopped),
        (NotTested, Clear, NotTested),
        (OwnFlow, Crossed, Crossed),
        (NotTested, Crossed, Crossed),
        (NotTested, Stopped, Stopped),
    ] {
        let own = if first == OwnFlow { vec![] } else { vec![piece("0", "1", first)] };
        let files = [verdicts(&nodes[0], vec![way(&nodes[0], None, own)]), verdicts(&nodes[1], vec![way(&nodes[1], Some(&nodes[0]), vec![piece("0", "1", second)])])];
        assert_eq!(word(&nodes, &files, Placement::Identity), whole, "{first} {second}");
        // The word of one placement says nothing of another.
        assert_eq!(word(&nodes, &files, Placement::Tops), NotTested);
    }
}

#[test]
fn what_does_not_fit_is_not_tested() {
    use Word::*;
    let nodes = [node("X1", NEAR, None, 3), node("X2", FAR, Some("X1"), 5)];
    let first = verdicts(&nodes[0], vec![way(&nodes[0], None, vec![])]);
    let good = way(&nodes[1], Some(&nodes[0]), vec![piece("0", "1", Clear)]);
    let with = |change: &dyn Fn(&mut Way)| {
        let mut way = good.clone();
        change(&mut way);
        word(&nodes, &[first.clone(), verdicts(&nodes[1], vec![way])], Placement::Identity)
    };
    assert_eq!(with(&|_| ()), Clear);
    let changes: [&dyn Fn(&mut Way); 12] = [
        &|w| w.values.replace_range(..1, "x"),
        &|w| w.functions.replace_range(..1, "x"),
        &|w| w.system.push('B'),
        &|w| w.eps = "e701".into(),
        &|w| w.start = None,
        &|w| w.start = Some(FAR.map(String::from)),
        &|w| w.start_values = None,
        &|w| w.from = Some("X3".into()),
        // Carried, as the node says, and no own flow.
        &|w| (w.from, w.segments) = (None, vec![]),
        &|w| w.segments.clear(),
        &|w| w.segments = vec![piece("0", "1/2", Clear)],
        &|w| w.segments = vec![piece("0", "1", OwnFlow)],
    ];
    for (i, change) in changes.iter().enumerate() {
        assert_eq!(with(change), NotTested, "{i}");
    }
    assert_eq!(with(&|w| w.segments = vec![piece("0", "1/2", Clear), piece("1/2", "1", Regular)]), Regular);
    assert_eq!(with(&|w| w.segments = vec![piece("0", "1/2", Clear), piece("1/3", "1", Clear)]), NotTested);
    // A second way that was not compared.
    assert_eq!(with(&|w| w.segments = vec![Segment { crossed: vec![], ..piece("0", "1", Regular) }]), NotTested);

    let both = |second: Verdicts| word(&nodes, &[first.clone(), second], Placement::Identity);
    let file = verdicts(&nodes[1], vec![good.clone()]);
    assert_eq!(both(Verdicts { format: "pp_tth-way-verdicts-9".into(), ..file.clone() }), NotTested);
    assert_eq!(both(Verdicts { node: "X1".into(), ..file.clone() }), NotTested);
    assert_eq!(both(Verdicts { invariants: NEAR.map(String::from), ..file.clone() }), NotTested);
    // Two words for one block: the worse one.
    let bad = way(&nodes[1], Some(&nodes[0]), vec![piece("0", "1", Stopped)]);
    assert_eq!(both(verdicts(&nodes[1], vec![bad.clone(), good.clone()])), Stopped);
    assert_eq!(both(verdicts(&nodes[1], vec![good, bad])), Stopped);

    // The same start with new numbers in it has not the history of the old one.
    let renewed = [node("X1", NEAR, None, 9), node("X2", FAR, Some("X1"), 5)];
    let first = verdicts(&renewed[0], vec![way(&renewed[0], None, vec![])]);
    assert_eq!(word(&renewed, &[first, file], Placement::Identity), NotTested);
}

#[test]
fn an_own_flow_at_the_end_settles_the_ways_before_it() {
    let nodes = [node("X1", NEAR, None, 3), node("X2", FAR, Some("X1"), 5)];
    let none = verdicts(&nodes[0], vec![]);
    let own_flow = Some(Compared { difference: 1e-28, reason: "test".into() });
    let compared = Way { own_flow, ..way(&nodes[1], Some(&nodes[0]), vec![piece("0", "1", Word::Crossed)]) };
    let word = |way: Way| word(&nodes, &[none.clone(), verdicts(&nodes[1], vec![way])], Placement::Identity);
    assert_eq!(word(compared.clone()), Word::Regular);
    assert_eq!(word(Way { own_flow: None, ..compared.clone() }), Word::Crossed);
    // For other values it says nothing.
    assert_eq!(word(Way { values: "x".into(), ..compared }), Word::NotTested);
}

#[test]
fn nodes_in_a_circle_end() {
    let nodes = [node("X1", NEAR, Some("X2"), 3), node("X2", FAR, Some("X1"), 5)];
    let clear = || vec![piece("0", "1", Word::Clear)];
    let files = [verdicts(&nodes[0], vec![way(&nodes[0], Some(&nodes[1]), clear())]), verdicts(&nodes[1], vec![way(&nodes[1], Some(&nodes[0]), clear())])];
    assert_eq!(word(&nodes, &files, Placement::Identity), Word::NotTested);
}

#[test]
fn a_file_beside_the_node() {
    let x = node("X1", NEAR, None, 3);
    let place = std::env::temp_dir().join(format!("twoloop-verdicts-file-{}.node", std::process::id()));
    let entry = x.find("A", Placement::Identity, "e601").unwrap();
    let read = |text: Option<&str>| {
        if let Some(text) = text {
            std::fs::write(path(&place), text).unwrap();
        }
        let mut chains = Chains::default();
        chains.read(&x, &place);
        worst(&chains.of(&[], &x, entry))
    };
    assert_eq!(read(None), Word::NotTested);
    let good = serde_json::to_string(&verdicts(&x, vec![way(&x, None, vec![])])).unwrap();
    assert_eq!(read(Some(&good)), Word::OwnFlow);
    assert_eq!(read(Some("{")), Word::NotTested);
    let words: Vec<Word> = serde_json::from_str(r#"["own flow","clear","regular by a second way","converged","not tested","crossed","stopped","fine"]"#).unwrap();
    assert_eq!(words, [Word::OwnFlow, Word::Clear, Word::Regular, Word::Converged, Word::NotTested, Word::Crossed, Word::Stopped, Word::NotTested]);
    std::fs::remove_file(path(&place)).unwrap();
}

#[test]
fn convergence_is_told_and_makes_nothing_good() {
    use Word::*;
    let near = |a: f64, b: f64| assert!((a / b - 1.0).abs() < 1e-6, "{a:e} {b:e}");
    // pi e N^4, and 2 pi e / (7 d) for a pair that is close enough.
    near(CONVERGENCE.harm(), 3.1415926e-22);
    near(Convergence { pair: None, ..CONVERGENCE }.harm(), 3.1415926e-22);
    near(Convergence { pair: Some(1e-12), ..CONVERGENCE }.harm(), 8.975979e-19);
    let node = node("X5", NEAR, None, 3);
    let with = |answer, convergence| way(&node, None, vec![Segment { convergence, ..piece("0", "1", answer) }]).word();
    assert_eq!((with(Converged, Some(CONVERGENCE)), with(Converged, None)), (Converged, NotTested));
    for word in [Clear, Regular, Crossed, NotTested] {
        assert_eq!((with(word, None), with(word, Some(CONVERGENCE))), (word, word));
    }
    assert!(Regular.is_good() && !Converged.is_good() && Regular < Converged && Converged < NotTested);
}

#[test]
fn a_way_can_start_at_an_own_flow_that_is_no_node() {
    use Word::*;
    let (own, carried) = (node("X6", NEAR, None, 3), node("X7", FAR, Some("X6"), 5));
    let chain = |node: &Node, origin: Option<&str>, segments| {
        let mut chains = Chains::default();
        chains.add(node, verdicts(node, vec![Way { origin: origin.map(String::from), ..way(node, None, segments) }]));
        chains.of(&[], node, node.find("A", Placement::Identity, "e601").unwrap())
    };
    let pieces = || vec![piece("0", "1/2", Converged), piece("1/2", "1", Regular)];
    let found = chain(&own, Some("P"), pieces());
    assert_eq!(found.iter().map(|l| (l.from.as_deref(), l.to.as_str(), l.word)).collect::<Vec<_>>(), [(Some("P"), "X6", Converged), (None, "P", OwnFlow)]);
    assert_eq!(worst(&chain(&own, Some("P"), vec![piece("0", "1/2", Converged)])), NotTested);
    // Without a name, without a piece or against the head of the node nothing is known.
    assert_eq!(worst(&chain(&own, None, pieces())), NotTested);
    assert_eq!(worst(&chain(&carried, Some("P"), pieces())), NotTested);
}
