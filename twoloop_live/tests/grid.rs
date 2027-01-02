//! Starts from the nearest stored event and events on a line. Needs the data folder
//! (`PP_TTH_DATA_DIR`) with several nodes and a folder for records (`PP_TTH_RECORDS`):
//! `cargo test --release --test grid -- --ignored --nocapture`.
use rug::{Complex, Rational};
use std::path::{Path, PathBuf};
use std::time::Instant;
use twoloop_data::node::{Entry, Node};
use twoloop_data::verdicts::{self, Compared, Convergence, Segment, Verdicts, Way, Word};
use twoloop_live::calculator::TransportCache;
use twoloop_live::grid::{NEAREST, NEXT_NEAREST};
use twoloop_grid::GrowthRule;
use twoloop_live::paths::Paths;
use twoloop_live::scan::{prepare, rotations};
use twoloop_live::stored::Library;
use twoloop_live::{Chart, Evaluation, Event, Options, RunContext};

const CHARTS: [(&str, &str); 2] = [("gg", "Md8dda5b17e-FamBeam"), ("qqbar", "M50201ed2d8-FamBeam")];

fn folder(variable: &str) -> PathBuf {
    std::env::var_os(variable).unwrap_or_else(|| panic!("{variable} is not set")).into()
}

fn library(data: &Path) -> Library {
    Library::open(data, &folder("PP_TTH_RECORDS")).unwrap()
}

fn charts() -> Vec<Chart> {
    let library = library(&folder("PP_TTH_DATA_DIR"));
    CHARTS.iter().map(|(channel, name)| library.chart(channel, name).unwrap()).collect()
}

/// The data folder again, with links to its files, so that new nodes go elsewhere.
fn copy_of_data() -> PathBuf {
    // Tests that run at the same time each have their own.
    static COUNT: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(0);
    let number = COUNT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let (data, copy) = (folder("PP_TTH_DATA_DIR").canonicalize().unwrap(), std::env::temp_dir().join(format!("pp_tth-grow-{}-{number}", std::process::id())));
    std::fs::create_dir_all(copy.join("nodes")).unwrap();
    let link = |from: PathBuf, to: PathBuf| std::os::unix::fs::symlink(from.canonicalize().unwrap(), to).unwrap();
    for entry in std::fs::read_dir(&data).unwrap().map(|e| e.unwrap()).filter(|e| e.file_name() != "nodes") {
        link(entry.path(), copy.join(entry.file_name()));
    }
    for name in ["T2.node", "N600.node"] {
        link(data.join("nodes").join(name), copy.join("nodes").join(name));
    }
    copy
}

fn event(x: [&str; 5]) -> Event {
    Event::new(x.map(|x| x.parse().unwrap()), Rational::from_f64(173.3).unwrap()).unwrap()
}

/// An event at 600 GeV that is a node itself.
fn n600() -> Event {
    event(["12", "-147/50", "-19/5", "-399/100", "-73/25"])
}

fn options(start: Option<&str>, second: Option<&str>) -> Options {
    Options { start: start.map(Into::into), second_start: second.map(Into::into), ..Default::default() }
}

fn modulus(x: &Complex) -> f64 {
    rug::Float::with_val(64, x.norm_ref()).sqrt().to_f64()
}

/// Largest difference of two results over the largest order of its line; fails if an order differs
/// by more than three times both errors.
fn compare(a: &Evaluation, b: &Evaluation) -> f64 {
    let mut worst = 0.0f64;
    for (a, b) in a.lines.iter().zip(&b.lines) {
        assert_eq!(a.name, b.name);
        let size = a.values.iter().map(modulus).fold(0.0, f64::max);
        for k in 0..a.values.len() {
            let apart = modulus(&Complex::with_val(400, &a.values[k] - &b.values[k]));
            assert!(apart <= 3.0 * (a.errors[k] + b.errors[k]), "{:?}: {apart:.1e}", a.name);
            worst = worst.max(apart / size);
        }
    }
    worst
}

fn say(result: &Evaluation) {
    for t in &result.transports {
        println!("  {}: {} samples, {:.1} s", t.start, t.samples, t.seconds);
    }
}

#[test]
#[ignore = "needs data"]
fn a_stored_event_is_its_own_start_and_another_one_leads_to_it() {
    let context = RunContext::default();
    for chart in charts() {
        assert_eq!(chart.nodes()[0], NEAREST);
        let stored = chart.evaluate(&n600(), &options(None, None), &context).unwrap();
        assert!(stored.transports.iter().all(|t| t.samples == 0 && t.start.starts_with("N600 ")), "{:?}", stored.transports);
        let carried = chart.evaluate(&n600(), &options(Some(NEXT_NEAREST), None), &context).unwrap();
        assert!(carried.transports.iter().all(|t| t.samples > 0 && !t.start.starts_with("N600 ")), "{:?}", carried.transports);
        say(&carried);
        println!("{}: apart {:.1e}", chart.description().name, compare(&stored, &carried));
    }
}

#[test]
#[ignore = "needs data"]
fn two_nodes_agree_at_a_new_event() {
    let new = event(["137/10", "-31/10", "-43/10", "-21/5", "-33/10"]);
    let context = RunContext::default();
    for chart in charts() {
        let result = chart.evaluate(&new, &options(None, Some(NEXT_NEAREST)), &context).unwrap();
        // The stored points of the test data have no word on their own ways.
        assert!(result.transports.iter().all(|t| t.way <= Word::Converged && t.two_starts.is_some()));
        say(&result);
        let farther = chart.evaluate(&new, &options(Some("P500"), None), &context).unwrap();
        say(&farther);
        println!("{}: apart {:.1e}", chart.description().name, compare(&result, &farther));
    }
}

/// Five events on a line and another one between them in the list.
fn scan() -> Vec<Event> {
    let mut events = rotations(&event(["127/10", "-3", "-4", "-21/5", "-29/10"]), &[-0.9, -0.4, 0.0, 0.5, 0.9]).unwrap();
    events.insert(2, event(["13", "-31/10", "-7/2", "-4", "-3"]));
    events
}

/// Lines for a chart, then every event. Gives the results and the number of transports.
fn scanned(chart: &[Chart], events: &[Event], options: &Options) -> (Vec<Evaluation>, usize, usize) {
    let (context, cache, begin) = (RunContext::default(), TransportCache::default(), Instant::now());
    let found = prepare(chart, events, options, &context, &cache).unwrap();
    println!("{} samples saved by forecast, {:.1} s for the line", found.saved_samples, begin.elapsed().as_secs_f64());
    assert_eq!(found.chords.iter().map(|c| c.places.len()).collect::<Vec<_>>(), [5]);
    assert!(found.saved_samples > 0);
    let made = cache.len();
    let results: Vec<Evaluation> = events.iter().map(|e| chart[0].evaluate_with(e, options, &context, &cache).unwrap()).collect();
    println!("{:.1} s in all", begin.elapsed().as_secs_f64());
    let from_line = |r: &&Evaluation| r.transports[0].start.ends_with("line");
    assert!(!from_line(&&results[2]), "the single event is on no line");
    assert_eq!(results.iter().filter(from_line).count(), 4, "all but the end at which the line begins");
    (results, made, cache.len() - made)
}

fn a_line_agrees_with_single_ways(chart: usize) {
    let (events, chart) = (scan(), &charts()[chart..=chart]);
    let options = options(None, None);
    let (results, made, added) = scanned(chart, &events, &options);
    assert_eq!(added * 5, made, "nothing was carried twice: only the single event was added");
    for (event, result) in events.iter().zip(&results) {
        let single = chart[0].evaluate(event, &options, &RunContext::default()).unwrap();
        let samples: usize = single.transports.iter().map(|t| t.samples).sum();
        println!("{}: from {}, apart {:.1e}, single way {samples} samples, {:.1} s", result.chart, result.transports[0].start, compare(result, &single), single.seconds_total);
    }
}

#[test]
#[ignore = "needs data"]
fn a_line_agrees_with_single_ways_gluons() {
    a_line_agrees_with_single_ways(0);
}

#[test]
#[ignore = "needs data"]
fn a_line_agrees_with_single_ways_quarks() {
    a_line_agrees_with_single_ways(1);
}

/// `evaluate_with` compares every event of the line with a way of its own.
fn a_line_passes_the_second_start(chart: usize) {
    let (results, ..) = scanned(&charts()[chart..=chart], &scan(), &options(None, Some(NEXT_NEAREST)));
    for result in &results {
        // The stored points of the test data have no word on their own ways.
        assert!(result.transports.iter().all(|t| t.way <= Word::Converged && t.two_starts.is_some()));
        say(result);
    }
}

#[test]
#[ignore = "needs data"]
fn a_line_passes_the_second_start_gluons() {
    a_line_passes_the_second_start(0);
}

#[test]
#[ignore = "needs data"]
fn a_line_passes_the_second_start_quarks() {
    a_line_passes_the_second_start(1);
}

#[test]
#[ignore = "needs data"]
fn a_run_leaves_a_node_that_the_next_run_starts_from() {
    let data = copy_of_data();
    let new = event(["15", "-33/10", "-26/5", "-51/10", "-39/10"]);
    let context = RunContext::default();
    let (library, rule) = (library(&data), GrowthRule::default());
    let (channel, name) = CHARTS[0];
    let checked = |second| Options { check: true, ..options(None, second) };
    let chart = library.chart(channel, name).unwrap();

    let untested = TransportCache::default();
    chart.evaluate_with(&new, &checked(None), &context, &untested).unwrap();
    let growth = library.keep("E671", &new, &untested, &rule).unwrap();
    assert!(growth.file.is_none() && growth.untested > 0, "one way without a guard makes no node: {growth:?}");

    let cache = TransportCache::default();
    let first = chart.evaluate_with(&new, &checked(Some(NEXT_NEAREST)), &context, &cache).unwrap();
    let growth = library.keep("E671", &new, &cache, &rule).unwrap();
    assert!(growth.file.is_none() && growth.untested > 0, "nothing is known of the ways before the starts: {growth:?}");
    let rule = GrowthRule { untested: true, ..rule };
    let growth = library.keep("E671", &new, &cache, &rule).unwrap();
    assert_eq!((growth.blocks, growth.near_already), (0, cache.len() / 2), "N600 is at the floor for this small system");
    let rule = GrowthRule { least_gain: 0, ..rule };
    let growth = library.keep("E671", &new, &cache, &rule).unwrap();
    println!("{growth:?}");
    assert_eq!((growth.blocks, growth.untested), (cache.len() / 2, 0));
    assert!(library.keep("E671", &new, &cache, &rule).is_err(), "no node is replaced");
    // With an index of the integrals the copies of the run are compared.
    assert_eq!(growth.comparison.contains("different integrals"), data.join("slots").exists());
    assert_eq!(twoloop_grid::verify(growth.file.as_ref().unwrap()).unwrap().name, "E671");

    let library = self::library(&data);
    let chart = library.chart(channel, name).unwrap();
    let again = chart.evaluate(&new, &options(None, None), &context).unwrap();
    assert!(again.transports.iter().all(|t| t.samples == 0 && t.start.starts_with("E671 ")), "{:?}", again.transports);
    // The new point knows its last way, and that nothing is known before it.
    for report in &again.transports {
        let words = report.start_ways.iter().map(|w| w.word.to_string()).collect::<Vec<_>>();
        assert!(!report.guarded && words[0] == "converged" && words[1..].contains(&"not tested".into()), "{words:?}");
    }
    println!("the node itself: apart {:.1e}", compare(&first, &again));
    let near = event(["149/10", "-33/10", "-257/50", "-51/10", "-39/10"]);
    let result = chart.evaluate(&near, &options(None, Some(NEXT_NEAREST)), &context).unwrap();
    say(&result);
    // At equal cost N600 goes first, for it was carried fewer times.
    assert!(result.transports.iter().any(|t| t.start.starts_with("E671 ")));
    std::fs::remove_dir_all(&data).unwrap();
}

/// Words for all blocks of a node: compared with an own flow there, or on converged ways from the
/// node that the block names, or from an own flow at P500 if it names none.
fn words(data: &Path, name: &str, own_flow: bool) {
    let path = |name: &str| data.join("nodes").join(format!("{name}.node"));
    let open = |name: &str| Node::open(&path(name)).unwrap();
    let node = open(name);
    let convergence = Convergence { cells: 1, samples: 50, own_error: 1e-30, pair: None };
    let piece = Segment { from: "0".into(), to: "1".into(), answer: Word::Converged, nearest: None, surfaces: String::new(), crossed: vec![], convergence: Some(convergence) };
    let way = |entry: &Entry| {
        let start = entry.from.as_ref().filter(|_| !own_flow).map(|from| open(from));
        Way {
            system: entry.system.clone(),
            placement: entry.placement,
            eps: entry.eps.clone(),
            functions: entry.functions.clone(),
            values: entry.blake3.clone(),
            from: start.as_ref().map(|n| n.head.name.clone()),
            start: start.as_ref().map(|n| n.head.invariants.clone()),
            start_values: start.as_ref().and_then(|n| Some(n.find(&entry.system, entry.placement, &entry.eps)?.blake3.clone())),
            segments: if own_flow { vec![] } else { vec![piece.clone()] },
            origin: (!own_flow && start.is_none()).then(|| "P500".into()),
            own_flow: own_flow.then(|| Compared { difference: 0.0, reason: "for a test".into() }),
        }
    };
    let ways = node.head.ways.iter().map(way).collect();
    let all = Verdicts { format: verdicts::FORMAT.into(), node: node.head.name.clone(), invariants: node.head.invariants.clone(), ways };
    std::fs::write(verdicts::path(&path(name)), serde_json::to_vec(&all).unwrap()).unwrap();
}

#[test]
#[ignore = "needs data"]
fn a_strict_request_wants_two_starts_of_different_origin() {
    let (data, context) = (copy_of_data(), RunContext::default());
    words(&data, "N600", true);
    words(&data, "T2", false);
    let library = library(&data);
    let new = event(["137/10", "-31/10", "-43/10", "-21/5", "-33/10"]);
    let strict = |start: &str, second| Options { require_guarded: true, ..options(Some(start), second) };
    for (channel, name) in CHARTS {
        let chart = library.chart(channel, name).unwrap();
        let once = chart.evaluate(&new, &options(Some("N600"), None), &context).unwrap();
        assert!(!once.guarded && once.transports.iter().all(|t| t.way == Word::Converged && t.start_guarded && !t.guarded));
        let paths = Paths::of([&once]);
        assert!(paths.converged == paths.systems && paths.warning().is_none());
        for start in ["N600", "T2"] {
            let error = chart.evaluate(&new, &strict(start, None), &context).unwrap_err().to_string();
            println!("{error}");
            assert!(error.contains("only converged") && error.contains("second_start"), "{error}");
        }
        let twice = chart.evaluate(&new, &strict("N600", Some("T2")), &context).unwrap();
        let paths = Paths::of([&twice]);
        assert!(twice.guarded && paths.regular_by_second_way == paths.systems && paths.pieces.is_empty());
        println!("{name}: apart {:.1e}", compare(&once, &twice));
        say(&twice);
        // At N600 itself nothing is carried.
        assert!(chart.evaluate(&n600(), &strict("N600", None), &context).unwrap().guarded);
    }
    // N600 was carried from T2. An own flow at T2 says nothing of that way, so their agreement does not either.
    words(&data, "T2", true);
    words(&data, "N600", false);
    let library = self::library(&data);
    let chart = library.chart(CHARTS[0].0, CHARTS[0].1).unwrap();
    for (start, second) in [("T2", "N600"), ("N600", "T2")] {
        let found = chart.evaluate(&new, &options(Some(start), Some(second)), &context).unwrap();
        let paths = Paths::of([&found]);
        assert!(!found.guarded && paths.regular_by_second_way == 0 && paths.two_starts_agree == paths.systems, "{paths:?}");
        let error = chart.evaluate(&new, &strict(start, Some(second)), &context).unwrap_err().to_string();
        assert!(error.contains("two starts of one origin agree"), "{error}");
    }
    words(&data, "T2", false);
    // Both from P500: the two starts agree, and that is not enough.
    words(&data, "N600", false);
    let library = self::library(&data);
    let chart = library.chart(CHARTS[0].0, CHARTS[0].1).unwrap();
    let found = chart.evaluate(&new, &options(Some("N600"), Some("T2")), &context).unwrap();
    let paths = Paths::of([&found]);
    assert!(!found.guarded && paths.converged == paths.systems && paths.two_starts_agree == paths.systems);
    let error = chart.evaluate(&new, &strict("N600", Some("T2")), &context).unwrap_err().to_string();
    println!("{error}");
    assert!(error.contains("two starts of one origin agree"), "{error}");
    std::fs::remove_dir_all(&data).unwrap();
}

/// The finished charts of a folder as the version before wrote them: one transport counted as two starts
/// that agree. Gives their number.
fn as_before(folder: &Path) -> usize {
    use std::io::{Read, Write};
    let mut count = 0;
    for file in std::fs::read_dir(folder).unwrap().map(|f| f.unwrap().path()) {
        let mut text = String::new();
        flate2::read::GzDecoder::new(std::fs::File::open(&file).unwrap()).read_to_string(&mut text).unwrap();
        let mut chart: serde_json::Value = serde_json::from_str(&text[64..]).unwrap();
        let Some(key) = chart["chart"].as_str().filter(|key| key.starts_with("chart 6 ")) else { continue };
        let key = key.replacen("chart 6 ", "chart 4 ", 1);
        let strict = key.replacen("\"), false, false)", "\"), false, true)", 1);
        assert_ne!(key, strict);
        for key in [key, strict] {
            (chart["chart"], chart["guarded"]) = (key.clone().into(), true.into());
            let text = serde_json::to_vec(&chart).unwrap();
            let name = format!("{}.gz", &blake3::hash(key.as_bytes()).to_hex()[..40]);
            let mut out = flate2::write::GzEncoder::new(std::fs::File::create(folder.join(name)).unwrap(), flate2::Compression::fast());
            out.write_all(blake3::hash(&text).to_hex().as_bytes()).unwrap();
            out.write_all(&text).unwrap();
            out.finish().unwrap();
        }
        std::fs::remove_file(file).unwrap();
        count += 1;
    }
    count
}

/// A named start that is also the nearest one: the second start is another stored point, or the word stays.
#[test]
#[ignore = "needs data"]
fn a_second_start_is_another_stored_point_or_none() {
    use twoloop_live::calculator::{Call, evaluate_once};
    let (data, context) = (copy_of_data(), RunContext::default());
    words(&data, "N600", true);
    words(&data, "T2", false);
    let new = event(["137/10", "-31/10", "-43/10", "-21/5", "-33/10"]);
    let save = data.join("save");
    let call = |library: &Library, options: Options| {
        let chart = [library.chart(CHARTS[1].0, CHARTS[1].1).unwrap()];
        evaluate_once(&chart, &Call::new(&new, &options, &context).unwrap()).map(|mut found| found.remove(0))
    };
    let library = library(&data);
    let nodes = |found: &Evaluation| found.transports.iter().map(|t| t.start.split(' ').next().unwrap().to_owned()).collect::<std::collections::BTreeSet<_>>();
    let nearest = nodes(&call(&library, options(None, None)).unwrap());
    assert_eq!(nearest.len(), 1, "one stored point is the nearest for all blocks, or this tests nothing");
    let first = nearest.first().unwrap().clone();
    let other = if first == "N600" { "T2" } else { "N600" };
    let once = call(&library, options(Some(&first), None)).unwrap();
    let asked = |second: &str, strict| Options { require_guarded: strict, save: Some(save.clone()), ..options(Some(&first), Some(second)) };
    let both = ["N600", "T2"].map(String::from).into();
    // Both stored points are used, whatever the second one is called.
    for second in [NEAREST, NEXT_NEAREST, other] {
        let found = call(&library, asked(second, true)).unwrap();
        assert!(found.guarded && nodes(&found) == both, "{second}: {:?}", found.transports);
        assert!(found.lines.iter().all(|l| l.second_start_difference.is_some()));
        assert_eq!(Paths::of([&found]).no_second_way, 0);
    }
    // No other stored point: the same number as with one start, and no better word.
    std::fs::remove_file(data.join("nodes").join(format!("{other}.node"))).unwrap();
    std::fs::remove_file(verdicts::path(&data.join("nodes").join(format!("{other}.node")))).unwrap();
    std::fs::remove_dir_all(&save).unwrap();
    let library = self::library(&data);
    for round in ["cold", "with charts of the version before"] {
        for second in [NEAREST, NEXT_NEAREST] {
            let found = call(&library, asked(second, false)).unwrap();
            let paths = Paths::of([&found]);
            println!("{round}: {}", paths.check().unwrap());
            assert!(!found.guarded && paths.converged == paths.systems && paths.no_second_way == paths.systems);
            assert!(found.lines.iter().zip(&once.lines).all(|(a, b)| a.values == b.values && a.second_start_difference.is_none()));
            let error = call(&library, asked(second, true)).map(|_| ()).unwrap_err().to_string();
            assert!(error.contains("no second way"), "{error}");
        }
        if round == "cold" {
            assert_eq!(as_before(&save), 2);
        }
    }
    std::fs::remove_dir_all(&data).unwrap();
}

#[test]
#[ignore = "needs data"]
fn a_line_that_cannot_be_carried_leaves_its_events_alone() {
    // Top and antitop have the same energy: the equations have a pole on the whole line.
    let events = rotations(&event(["127/10", "-3", "-4", "-41/10", "-31/10"]), &[-0.5, 0.0, 0.5]).unwrap();
    let (context, cache, options) = (RunContext::default(), TransportCache::default(), options(None, None));
    let charts = &charts()[1..];
    match prepare(charts, &events, &options, &context, &cache) {
        Ok(found) => assert_eq!(found.saved_samples, 0),
        Err(error) => println!("{error}"),
    }
    // Each way runs a little past its event then, and is read there.
    for event in &events {
        let found = charts[0].evaluate_with(event, &options, &context, &cache).unwrap();
        let other = charts[0].evaluate(event, &self::options(Some(NEXT_NEAREST), None), &context).unwrap();
        println!("apart {:.1e}", compare(&found, &other));
        assert!(found.transports.iter().zip(&other.transports).all(|(a, b)| a.start != b.start && a.steps == 1), "{:?}", found.transports);
    }
}
