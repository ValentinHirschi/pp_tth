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
    Options { start: start.map(Into::into), second_start: second.map(Into::into), unguarded: second.is_none(), ..Default::default() }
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
        assert!(result.guarded);
        say(&result);
        let farther = chart.evaluate(&new, &options(Some("P500"), None), &context).unwrap();
        say(&farther);
        println!("{}: apart {:.1e}", chart.description().name, compare(&result, &farther));
    }
}

#[test]
#[ignore = "needs data"]
fn events_on_a_line_share_their_transports() {
    let context = RunContext::default();
    let charts = charts();
    let mut events = rotations(&event(["127/10", "-3", "-4", "-41/10", "-31/10"]), &[-0.9, -0.4, 0.0, 0.5, 0.9]).unwrap();
    events.insert(2, event(["13", "-3", "-7/2", "-4", "-3"]));
    for second in [None, Some(NEXT_NEAREST)] {
        let options = options(None, second);
        let cache = TransportCache::default();
        let begin = Instant::now();
        let found = prepare(&charts, &events, &options, &context, &cache).unwrap();
        println!("{} samples saved by forecast, {:.1} s for the lines", found.saved_samples, begin.elapsed().as_secs_f64());
        assert_eq!(found.chords.len(), 1);
        assert_eq!(found.chords[0].places.len(), 5);
        assert!(found.saved_samples > 0);
        let made = cache.len();
        let mut from_line = 0;
        for (number, event) in events.iter().enumerate() {
            for chart in &charts {
                let result = chart.evaluate_with(event, &options, &context, &cache).unwrap();
                let single = chart.evaluate(event, &self::options(None, None), &context).unwrap();
                let samples = |r: &Evaluation| r.transports.iter().map(|t| t.samples).sum::<usize>();
                println!("event {number}, {}: from {}, apart {:.1e}, single way {} samples", result.chart, result.transports[0].start, compare(&result, &single), samples(&single));
                from_line += usize::from(result.transports[0].start.ends_with("line"));
                assert!(number != 2 || !result.transports[0].start.ends_with("line"), "the single event is on no line");
            }
        }
        assert_eq!(from_line, 4 * charts.len(), "all but the end at which the line begins");
        if second.is_none() {
            // Nothing was carried twice: only the single event was added.
            let added = cache.len() - made;
            assert!(added * 5 == made, "{made} results from lines, {added} more");
        }
    }
}

#[test]
#[ignore = "needs data"]
fn a_run_leaves_a_node_that_the_next_run_starts_from() {
    let data = copy_of_data();
    let new = event(["137/10", "-31/10", "-43/10", "-21/5", "-33/10"]);
    let context = RunContext::default();
    let (library, rule) = (library(&data), GrowthRule::default());
    let (channel, name) = CHARTS[0];
    let chart = library.chart(channel, name).unwrap();

    let untested = TransportCache::default();
    chart.evaluate_with(&new, &options(None, None), &context, &untested).unwrap();
    let growth = library.keep("E641", &new, &untested, &rule).unwrap();
    assert!(growth.file.is_none() && growth.untested > 0, "one way without a guard makes no node: {growth:?}");

    let cache = TransportCache::default();
    let first = chart.evaluate_with(&new, &options(None, Some(NEXT_NEAREST)), &context, &cache).unwrap();
    let growth = library.keep("E641", &new, &cache, &rule).unwrap();
    println!("{growth:?}");
    assert_eq!((growth.blocks, growth.untested), (cache.len() / 2, 0));
    assert!(library.keep("E641", &new, &cache, &rule).is_err(), "no node is replaced");
    assert_eq!(twoloop_grid::verify(growth.file.as_ref().unwrap()).unwrap().name, "E641");

    let library = self::library(&data);
    let chart = library.chart(channel, name).unwrap();
    let again = chart.evaluate(&new, &options(None, None), &context).unwrap();
    assert!(again.transports.iter().all(|t| t.samples == 0 && t.start.starts_with("E641 ")), "{:?}", again.transports);
    println!("the node itself: apart {:.1e}", compare(&first, &again));
    let near = event(["136/10", "-31/10", "-42/10", "-21/5", "-33/10"]);
    let result = chart.evaluate(&near, &options(None, Some(NEXT_NEAREST)), &context).unwrap();
    say(&result);
    assert!(result.transports[0].start.starts_with("E641 "));
    std::fs::remove_dir_all(&data).unwrap();
}
