//! Exact T1 numerators on one small quark-channel graph (D002), with the
//! independent checks of `exact::checks` and a negative control.
use pp_tth::exact::{
    checks::{Rng, born_ward, c1_family, c1_graph, c2_graph},
    driver::{Job, Perturbation, PointRings, image, prepare_jobs, reconstruct},
    family::Chart,
    field::{Fp2Ring, Ring, primes},
    point::ExactPoint,
};
use std::collections::{BTreeMap, BTreeSet};

fn d002() -> Vec<Job> {
    let cells: BTreeSet<String> = ["qqbar-two_loop_born-0".to_string()].into();
    let names: BTreeSet<String> = ["D002".to_string()].into();
    prepare_jobs(Some(&cells), Some(&names)).expect("D002 regenerates and maps onto T1")
}

#[test]
fn d002_exact_table_passes_independent_checks() {
    let jobs = d002();
    assert_eq!(jobs.len(), 1);
    assert_eq!(jobs[0].map.chart, Chart::Direct);
    let refs: Vec<&Job> = jobs.iter().collect();
    let point = ExactPoint::by_name("paper1").unwrap();
    let rec = reconstruct(&refs, &point, 2, 20, &mut |s| eprintln!("{s}")).unwrap();
    assert!(!rec.graphs[0].is_empty());

    // C1 at a prime the construction never used.
    let p = primes(1, 300)[0];
    assert!(!rec.primes.contains(&p) && rec.verification_prime != p);
    let ring = Fp2Ring::new(p).unwrap();
    let rings = PointRings::new(&ring, &point, &Perturbation::default()).unwrap();
    let mut rng = Rng(7);
    let c = c1_graph(&ring, &jobs[0], &rings, &rec.graphs[0], 4, &mut rng).unwrap();
    assert!(c.passed(), "{c:?}");
    // The first sample always holds out D_s = 9, unused by the construction.
    assert_eq!(c.spin_dimensions.first(), Some(&9), "{c:?}");
    let key = ("qqbar-two_loop_born-0".to_string(), Chart::Direct);
    let family = image(&ring, &rec.families[&key]).unwrap();
    let c = c1_family(&ring, &refs, &rings, (Some(&key.0), Chart::Direct), &family, 3, &mut rng).unwrap();
    assert!(c.passed(), "{c:?}");

    // Negative control: a wrong overall colour factor (× 9/8) must fail C1.
    let wrong: BTreeMap<_, _> = family
        .iter()
        .map(|(k, c)| {
            let f = ring.rational(&rug::Rational::from((9, 8))).unwrap();
            (*k, c.clone().map(|x| ring.mul(&x, &f)))
        })
        .collect();
    let c = c1_family(&ring, &refs, &rings, (Some(&key.0), Chart::Direct), &wrong, 2, &mut rng).unwrap();
    assert_eq!(c.mismatches, c.samples);

    // C2: the binary64 helicity path at real loop momenta.
    let f = c2_graph(&jobs[0], &point, &rec.graphs[0], 2, &mut rng).unwrap();
    assert!(f.max_scaled_error < 1e-10, "{f:?}");

    // Born Ward identities hold exactly; physical amplitudes do not vanish.
    let (checked, nonzero, physical) = born_ward(&ring, &point).unwrap();
    assert!(checked > 0 && nonzero == 0 && physical > 0);
}

#[test]
fn chart_maps_invert_exactly() {
    let jobs = d002();
    let point = ExactPoint::by_name("fresh").unwrap();
    let ring = Fp2Ring::new(primes(1, 5)[0]).unwrap();
    let rings = PointRings::new(&ring, &point, &Perturbation::default()).unwrap();
    let chart = rings.chart(jobs[0].map.chart);
    let mut rng = Rng(11);
    for d in [6, 9] {
        let v = |rng: &mut Rng| -> Vec<_> { (0..d).map(|_| ring.int(rng.int(30))).collect() };
        let (kt, lt) = (v(&mut rng), v(&mut rng));
        let (k, l) = chart.native(&ring, &jobs[0].map, &kt, &lt);
        let (k2, l2) = chart.t1_from_native(&ring, &jobs[0].map, &k, &l).unwrap();
        assert_eq!((k2, l2), (kt.clone(), lt.clone()));
        // ρ → momenta → ρ is the identity on the T1 lines.
        let rho = chart.rho(&ring, &kt, &lt, &rings.data(jobs[0].channel).mh2);
        let (k3, l3) = chart.t1_momenta(&ring, &rho, d).unwrap();
        assert_eq!(chart.rho(&ring, &k3, &l3, &rings.data(jobs[0].channel).mh2), rho);
    }
}

/// C4: the exact Born-density network of a one-loop graph agrees pointwise
/// with the covariant scalar targets of `numerator.rs` and with the binary64
/// helicity contraction.
#[test]
fn c4_one_loop_control() {
    use pp_tth::exact::checks::c4_one_loop;
    use pp_tth::families::{Channel, generate_diagrams, tt_h_model};
    let model = tt_h_model().unwrap();
    let point = ExactPoint::by_name("paper1").unwrap();
    let mut rng = Rng(3);
    for (channel, name) in [(Channel::Qqbar, "D01"), (Channel::Gg, "D010")] {
        let generated = generate_diagrams(channel, 1, model.clone()).unwrap();
        let g = generated.diagrams.iter().find(|g| g.name() == name).unwrap();
        let r = c4_one_loop(g, channel, &point, 3, &mut rng).unwrap();
        assert!(r.samples == 3 && r.scalar_targets > 0, "{r:?}");
        assert!(r.targets_max_scaled_error < 1e-10, "{r:?}");
        assert!(r.native_max_scaled_error < 1e-10, "{r:?}");
    }
}

/// Symbolic use (coordinator requirements 2 and 3): the D002 table modulo
/// one 62-bit prime at 24 rational points on the line paper1 → tev, where
/// all six invariants (m_H² included) are linear in t and the frame momenta
/// are irrational. Every coefficient is a rational function of t: each
/// Thiele interpolant terminates and predicts two further points.
#[test]
fn d002_coefficients_are_rational_along_a_line() {
    use pp_tth::exact::{
        driver::graph_tables,
        line::{fit_line, on_line},
    };
    let jobs = d002();
    let refs: Vec<&Job> = jobs.iter().collect();
    let (a, b) = (ExactPoint::by_name("paper1").unwrap(), ExactPoint::by_name("tev").unwrap());
    let ring = Fp2Ring::new(primes(1, 400)[0]).unwrap();
    let (mut xs, mut values) = (Vec::new(), Vec::new());
    for j in 1..=24i64 {
        let t = rug::Rational::from((j, 25));
        let rings = PointRings::new(&ring, &on_line(&a, &b, &t), &Perturbation::default()).unwrap();
        let (tables, _) = graph_tables(&ring, &refs, &rings, 1).unwrap();
        let m: BTreeMap<([i32; 11], usize), _> = tables[0]
            .requests()
            .flat_map(|(k, c)| (0..3).map(move |e| ((k, e), c[e])))
            .collect();
        xs.push(ring.rational(&t).unwrap());
        values.push(m);
    }
    let fits = fit_line(&ring, &xs, &values, 2);
    assert!(fits.len() > 100);
    for (key, fit) in &fits {
        let fit = fit.as_ref().unwrap_or_else(|| panic!("{key:?} not rational within 24 points"));
        assert!(fit.numerator_degree + fit.denominator_degree <= 20, "{key:?} {fit:?}");
    }
}
