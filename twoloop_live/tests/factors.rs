//! Quark graphs with closed top loops that are products of one-loop integrals, at N600,
//! against numbers of other programs.
use rug::Rational;
use twoloop_live::loops::Factors;
use twoloop_live::{Event, RunContext};

fn close(own: f64, stored: f64) {
    assert!((own / stored - 1.0).abs() < 1e-11, "{own:e} against {stored:e}");
}

#[test]
fn closed_top_loops_of_the_quarks() {
    let invariants = ["12", "-147/50", "-19/5", "-399/100", "-73/25"].map(|x| x.parse().expect("a fraction"));
    // The top mass of the stored numbers is the double next to 173.3.
    let event = Event::new(invariants, Rational::from_f64(173.3).expect("finite")).expect("a physical event");
    let folder = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/factors-qq-top");
    let factors = Factors::load(&[folder]).unwrap();
    let all = factors.evaluate(&event, 2, 1e-6, &RunContext::default()).unwrap();

    // Two closed top loops: the whole n_h^2 part, N^0.
    let mut sum = [0.0; 2];
    for line in all.lines.iter().filter(|l| l.name.heavy_loops == 2) {
        assert_eq!((line.name.power_of_n, line.name.light_loops), (0, 0));
        sum[0] += line.values[4].real().to_f64();
        sum[1] += line.values[4].imag().to_f64();
    }
    close(sum[0], -1.000306726065384609e-7);
    close(sum[1], 3.665062232224413996e-7);

    // Its double pole is that of two renormalisations of the coupling, 2 B (2/3)^2/(16 pi^2)^2 with
    // the Born square B without couplings: this fixes that (16 pi^2)^-2 is inside.
    let double = all.lines.iter().filter(|l| l.name.heavy_loops == 2).map(|l| l.values[2].real().to_f64()).sum::<f64>();
    let born = 0.0008167525476869868;
    close(double, 2.0 * born * (4.0 / 9.0) / (16.0 * std::f64::consts::PI.powi(2)).powi(2));

    // One graph with one closed top loop, eps^-2, calculated with two-loop integrals.
    let graph = all.lines.iter().filter(|l| l.name.graph == "D073");
    let at_three = graph.map(|l| 3f64.powi(l.name.power_of_n) * l.values[2].real().to_f64()).sum();
    close(at_three, -5.302583010241434645918e-9);
}
