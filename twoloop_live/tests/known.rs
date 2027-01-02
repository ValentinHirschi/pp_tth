//! The parts of the other crates at the test event N600, against numbers stored earlier.
use rug::Rational;
use twoloop_live::known::{Known, KnownSum, known};
use twoloop_live::{Channel, Event};

fn event() -> Event {
    let invariants = ["12", "-147/50", "-19/5", "-399/100", "-73/25"].map(|x| x.parse().expect("a fraction"));
    Event::new(invariants, Rational::from((1733, 10))).expect("a physical event")
}

/// The real part at eps^0.
fn finite(sums: &[KnownSum], name: &str) -> f64 {
    let names = sums.iter().map(|s| &s.name[..]).collect::<Vec<_>>();
    let sum = sums.iter().find(|s| s.name == name).unwrap_or_else(|| panic!("{name} is not in {names:?}"));
    sum.values[-sum.first as usize][0]
}

fn close(own: f64, stored: f64) {
    assert!((own / stored - 1.0).abs() < 1e-10, "{own:e} against {stored:e}");
}

#[test]
fn light_loop_of_the_quarks() {
    let sums = known(Known::QuarkLight, Channel::Quarks, &event(), 5, 11).unwrap();
    close(finite(&sums, "interference"), -2.7858496239054337e-7);
}

#[test]
fn two_light_loops_of_the_quarks() {
    let sums = known(Known::LightSquared, Channel::Quarks, &event(), 5, 11).unwrap();
    close(finite(&sums, "born_two_loop_hard"), -2.678492829387089e-7);
}

#[test]
fn two_light_loops_of_the_gluons() {
    let sums = known(Known::LightSquared, Channel::Gluons, &event(), 5, 11).unwrap();
    close(finite(&sums, "born_two_loop_hard"), -4.02210214049656e-9);
}

#[test]
fn square_of_one_loop() {
    // By powers of n_h and N: the coefficients at N = 3.
    let parts = [
        (2, 4.817505430375954e-7),
        (0, 1.585119366902836e-6),
        (-2, 2.57245362467424e-6),
        (1, 2.127702433320767e-7),
        (-1, 8.658543540476596e-7),
        (0, 8.57851104678548e-8),
    ];
    let stored = parts.iter().map(|(n, x)| 3f64.powi(*n) * x).sum();
    let sums = known(Known::OneLoopSquared, Channel::Quarks, &event(), 0, 11).unwrap();
    close(finite(&sums, "hard"), stored);
}
