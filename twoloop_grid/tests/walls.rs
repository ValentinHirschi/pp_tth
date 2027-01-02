//! The forecast of the samples against the number that stored transports took.
use serde::Deserialize;
use twoloop_grid::{Goal, Line, Placement, Walls, placed};

const MH2: f64 = 2343056035488559.0 / 4503599627370496.0;

#[derive(Deserialize)]
struct System {
    system: String,
    lines: Vec<Line>,
    sectors: Vec<usize>,
    ways: Vec<([String; 5], [String; 5], usize)>,
}

fn systems() -> Vec<System> {
    serde_json::from_str(include_str!("walls.json")).unwrap()
}

fn point(x: &[String; 5]) -> [f64; 5] {
    std::array::from_fn(|i| {
        let (a, b) = x[i].split_once('/').unwrap_or((&x[i], "1"));
        a.parse::<f64>().unwrap() / b.parse::<f64>().unwrap()
    })
}

#[test]
// These transports ended after their first round: the error of the start was the larger one.
fn the_forecast_is_the_first_round_of_stored_transports() {
    let goal = Goal { digits: 44, reserve: 9, largest_rate: 1.2, check: 2 };
    let mut tested = 0;
    for s in systems() {
        let walls = Walls::new(&s.lines, &s.sectors, MH2);
        for (from, to, samples) in &s.ways {
            let rate = walls.rate(&point(from), &point(to)).unwrap();
            assert_eq!(goal.samples(rate), *samples, "{} {to:?}", s.system);
            tested += 1;
        }
    }
    assert!(tested >= 30, "{tested}");
}

#[test]
fn a_way_over_a_threshold_is_none_and_a_short_one_is_cheap() {
    let s = &systems()[0];
    let walls = Walls::new(&s.lines, &s.sectors, MH2);
    let a = point(&s.ways[0].0);
    let mut below = a;
    below[0] = 3.9; // under the threshold of two tops
    assert_eq!(walls.rate(&a, &below), None);
    assert_eq!(walls.length(&a, &below), None);
    let b = point(&s.ways[0].1);
    let near = |t: f64| -> [f64; 5] { std::array::from_fn(|i| a[i] + t * (b[i] - a[i])) };
    let (half, tenth) = (walls.rate(&a, &near(0.5)).unwrap(), walls.rate(&a, &near(0.1)).unwrap());
    assert!(walls.rate(&a, &b).unwrap() < half && half < tenth);
    let sum = walls.length(&a, &near(0.5)).unwrap() + walls.length(&near(0.5), &b).unwrap();
    assert!((sum - walls.length(&a, &b).unwrap()).abs() < 1e-12, "lengths add up on a line");
}

#[test]
fn exchanges_are_their_own_inverse() {
    let x = [1.0, 2.0, 3.0, 4.0, 5.0];
    for p in Placement::ALL {
        assert_eq!(placed(&placed(&x, p), p), x);
    }
    assert_eq!(placed(&placed(&x, Placement::Tops), Placement::Beams), placed(&x, Placement::BeamsAndTops));
}
