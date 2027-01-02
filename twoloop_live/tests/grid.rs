//! Starts from the nearest stored event and events on a line. Needs the data folder
//! (`PP_TTH_DATA_DIR`) with several nodes and a folder for records (`PP_TTH_RECORDS`):
//! `cargo test --release --test grid -- --ignored --nocapture`.
use rug::{Complex, Rational};
use std::path::{Path, PathBuf};
use std::time::Instant;
use twoloop_live::calculator::TransportCache;
use twoloop_live::grid::{NEAREST, NEXT_NEAREST};
use twoloop_grid::GrowthRule;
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
    let (data, copy) = (folder("PP_TTH_DATA_DIR").canonicalize().unwrap(), std::env::temp_dir().join(format!("pp_tth-grow-{}", std::process::id())));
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
        assert!(result.transports.iter().all(|t| t.way.is_good() && t.guarded == t.start_guarded));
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
        assert!(result.transports.iter().all(|t| t.way.is_good() && t.guarded == t.start_guarded));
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
        assert!(!report.guarded && words[0] == "regular by a second way" && words[1..].contains(&"not tested".into()), "{words:?}");
    }
    println!("the node itself: apart {:.1e}", compare(&first, &again));
    let near = event(["149/10", "-33/10", "-257/50", "-51/10", "-39/10"]);
    let result = chart.evaluate(&near, &options(None, Some(NEXT_NEAREST)), &context).unwrap();
    say(&result);
    // At equal cost N600 goes first, for it was carried fewer times.
    assert!(result.transports.iter().any(|t| t.start.starts_with("E671 ")));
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
    for event in &events {
        let error = charts[0].evaluate_with(event, &options, &context, &cache).unwrap_err();
        println!("{error}");
    }
}
