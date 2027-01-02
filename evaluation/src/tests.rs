use super::*;

/// The first published point (500 GeV), exact invariants.
const T2: [&str; 5] = ["2343056035488559/281474976710656", "-759/625", "-11531/5000", "-57999/20000", "-4131/2500"];
/// The event of quark_nl1/tests/stored_event.txt.
const STORED: [&str; 5] = ["36000000/3003289", "-276357/50000", "-158649/100000", "-158287/100000", "-100881/20000"];

fn points(x: &[[&str; 5]]) -> Points {
    Points::Invariants(x.iter().map(|x| x.map(|t| exact(t).unwrap())).collect())
}

fn ask(channel: Channel, terms: &[&str], scheme: Scheme) -> Request {
    Request { points: points(&[T2]), channel, terms: terms.iter().map(|t| Term::parse(t).unwrap()).collect(), scheme, mu_r: vec![], normalization: Normalization::Coefficient }
}

fn calculator(n_light: u32) -> Calculator {
    Calculator::new(Parameters { n_light, ..Parameters::default() }, 1e-8, 1).unwrap()
}

fn run(c: &Calculator, r: &Request) -> Evaluation {
    let x = c.evaluate(r, &Monitor::new()).unwrap();
    assert!(x.first_failure().is_none(), "{:?}", x.first_failure());
    x
}

/// `a = b` within twice the stated errors, and these are small.
fn same(a: &Value, b: f64, error: f64, what: &str) {
    assert!((a.value - b).abs() <= 2.0 * (a.error + error) + 1e-15 * b.abs(), "{what}: {} and {b}", a.value);
    assert!(a.error <= 1e-7 * a.value.abs().max(b.abs()), "{what}: error {} of {}", a.error, a.value);
}

#[test]
fn the_tree_alone_is_the_tree_of_one_loop() {
    for channel in [Channel::Gluons, Channel::Quarks] {
        let alone = run(&calculator(5), &ask(channel, &["tree2"], Scheme::Bare));
        let shared = run(&calculator(5), &ask(channel, &["tree2", "loop1_tree"], Scheme::Bare));
        assert_eq!(alone.terms[0].calculation, Calculation::Tree);
        assert_eq!(shared.terms[0].calculation, Calculation::OneLoop);
        let b = &shared.terms[0].values[0][0];
        same(&alone.terms[0].values[0][0], b.value, b.error, "tree");
    }
}

#[test]
fn one_light_flavour_is_the_difference_of_two_numbers_of_flavours() {
    for channel in [Channel::Gluons, Channel::Quarks] {
        for scheme in Scheme::ALL {
            let r = ask(channel, &["loop1_tree", "loop1_tree_nl1"], scheme);
            let (one, none) = (run(&calculator(1), &r), run(&calculator(0), &r));
            for k in 0..4 {
                let (a, b, part) = (&one.terms[0].values[0][k], &none.terms[0].values[0][k], &one.terms[1].values[0][k]);
                let what = format!("{} {} eps^{}", channel.name(), scheme.name(), k as i32 - 2);
                let noise = a.error + b.error + 1e-14 * a.value.abs();
                assert!((a.value - b.value - part.value).abs() <= 2.0 * (noise + part.error), "{what}: {} - {} is not {}", a.value, b.value, part.value);
            }
        }
    }
}

#[test]
fn two_loops_with_a_light_quark_loop_are_the_stored_ones_and_scale_with_the_mass() {
    let mut r = ask(Channel::Quarks, &["2Re(2loop tree*)[nl^1]", "2Re(2loop tree*)[nl^1 nh^0]", "2Re(2loop tree*)[nl^1 nh^1]", "|tree|^2"], Scheme::Subtracted);
    r.points = points(&[STORED]);
    let c = Calculator::new(Parameters::default(), 1e-7, 1).unwrap();
    let x = run(&c, &r);
    let unit = (16.0 * std::f64::consts::PI.powi(2)).powi(2);
    for (t, stored) in x.terms.iter().zip([1.683649972907705299e-7, 5.988322958607478905e-7, -4.304672985699773606e-7]) {
        assert!(t.powers == (-4, 0) && t.values[0][..4].iter().all(|v| v.zero && v.met));
        same(&t.values[0][4], stored * unit, 0.0, &t.term.name());
    }
    // Twice the masses: a quarter of everything at the same invariants.
    let two = Rational::from(2);
    let p = Parameters { mt: c.parameters.mt.clone() * &two, mh: c.parameters.mh.clone() * &two, ..c.parameters.clone() };
    let y = run(&Calculator { parameters: p, ..c }, &r);
    for (a, b) in x.terms.iter().zip(&y.terms) {
        let (a, b, name) = (a.values[0].last().unwrap(), b.values[0].last().unwrap(), a.term.name());
        same(b, a.value / 4.0, a.error, &name);
    }
}

/// Momenta of the event line, as text, with the beams exchanged if asked for.
fn momenta(exchanged: bool) -> Points {
    let p = Parameters::default();
    let line = format!("NL1v1 {} 1", T2.join(" "));
    let point = Point::from_line(&line, &number(&p.mt).unwrap(), &number(&p.mh).unwrap()).unwrap();
    let mut m: [[Number; 4]; 5] = point.momenta.map(|v| v.map(|x| Number::exact(x)));
    if exchanged { m.swap(0, 1); }
    Points::Momenta(vec![m])
}

#[test]
fn momenta_invariants_and_exchanged_beams_agree() {
    let terms = ["|tree|^2", "2Re(1loop tree*)"];
    for (channel, exchanged) in [(Channel::Gluons, false), (Channel::Quarks, false), (Channel::QuarksExchanged, true)] {
        let order = if exchanged { Channel::Quarks } else { channel };
        let a = run(&calculator(5), &ask(order, &terms, Scheme::Renormalised));
        let b = run(&calculator(5), &Request { points: momenta(exchanged), ..ask(channel, &terms, Scheme::Renormalised) });
        for (a, b) in a.each_value().zip(b.each_value()) {
            same(b.3, a.3.value, a.3.error, &format!("{} {} eps^{}", channel.name(), a.1.term.name(), a.2));
        }
        // Of the request, so s and t change their places with the beams.
        let expected = if exchanged { [0, 3, 4, 1, 2] } else { [0, 1, 2, 3, 4] };
        for k in 0..5 {
            assert!((b.invariants[0][k] - a.invariants[0][expected[k]]).abs() < 1e-13);
        }
    }
}

#[test]
fn a_matrix_element_has_couplings_and_average() {
    let mut r = ask(Channel::Quarks, &["tree2", "loop1_tree"], Scheme::Renormalised);
    let a = run(&calculator(5), &r);
    r.normalization = Normalization::MatrixElement;
    let b = run(&calculator(5), &r);
    r.normalization = Normalization::Averaged;
    let c = run(&calculator(5), &r);
    let (pi, alpha) = (std::f64::consts::PI, 0.118);
    same(&c.terms[0].values[0][0], a.terms[0].values[0][0].value / 36.0, 0.0, "tree");
    same(&c.terms[1].values[0][2], a.terms[1].values[0][2].value / 36.0 / (16.0 * pi * pi), 0.0, "one loop");
    let tree = (4.0 * pi * alpha).powi(2) * 173.3f64.powi(2) * 2f64.sqrt() * 1.16639e-5 / 36.0;
    same(&b.terms[0].values[0][0], a.terms[0].values[0][0].value * tree, 0.0, "tree");
    for k in 0..4 {
        let (x, y) = (&a.terms[1].values[0][k], &b.terms[1].values[0][k]);
        assert!((y.value - x.value * tree * alpha / (4.0 * pi)).abs() <= 1e-12 * y.value.abs() + y.error);
    }
}

#[test]
fn what_is_not_there_is_refused_with_its_reason() {
    let c = calculator(5);
    let refuse = |c: &Calculator, r: Request, word: &str| match c.evaluate(&r, &Monitor::new()) {
        Err(Error::Unsupported(m)) => assert!(m.contains(word), "{m}"),
        x => panic!("{word}: {:?}", x.map(|_| ())),
    };
    for channel in [Channel::Gluons, Channel::Quarks] {
        refuse(&c, ask(channel, &["tree2", "2Re(2loop tree*)[N^1]"], Scheme::Subtracted), if cfg!(feature = "two-loop") { "only together with" } else { "not in this build" });
    }
    if cfg!(not(feature = "two-loop")) {
        for channel in [Channel::Gluons, Channel::Quarks] {
            for term in ["loop2_tree", "loop2_tree_nl0", "2Re(2loop tree*)[nl^0 nh^0 N^2]"] {
                refuse(&c, ask(channel, &["tree2", term], Scheme::Subtracted), "not in this build");
            }
        }
        refuse(&c, ask(Channel::Quarks, &["loop2_tree_nl1"], Scheme::Bare), "only in the scheme \"subtracted\"");
        refuse(&c, ask(Channel::Gluons, &["loop2_tree_poles"], Scheme::Subtracted), "only in the scheme \"renormalised\"");
        refuse(&calculator(4), ask(Channel::Gluons, &["loop2_tree_poles"], Scheme::Renormalised), "n_light = 5");
        refuse(&c, Request { mu_r: vec![exact("250").unwrap()], ..ask(Channel::Quarks, &["loop2_tree_nl1"], Scheme::Subtracted) }, "mu_r = m_t");
    }
    let heavier = Calculator { parameters: Parameters { mt: exact("172.5").unwrap(), ..Parameters::default() }, ..c };
    refuse(&heavier, ask(Channel::Quarks, &["loop2_tree_nl1"], Scheme::Subtracted), "1250/1733");
}

#[test]
fn a_bad_point_does_not_harm_the_others_and_input_is_checked() {
    let c = Calculator::new(Parameters::default(), 1e-8, 3).unwrap();
    // Below threshold in the middle.
    let low = ["5", "-759/625", "-11531/5000", "-57999/20000", "-4131/2500"];
    let r = Request { points: points(&[T2, low, STORED]), ..ask(Channel::Gluons, &["tree2"], Scheme::Bare) };
    let x = c.evaluate(&r, &Monitor::new()).unwrap();
    assert_eq!(x.failures.iter().map(Vec::len).collect::<Vec<_>>(), [0, 1, 0]);
    assert!(matches!(x.first_failure(), Some(Error::Kinematics(m)) if m.starts_with("point 1 of 3: ")));
    assert!(x.terms[0].values[1][0].value.is_nan() && x.terms[0].values[0][0].met && x.terms[0].values[2][0].met);
    for bad in [
        Request { points: points(&[]), ..r.clone() },
        Request { terms: vec![], ..r.clone() },
        Request { mu_r: vec![exact("100").unwrap(); 2], ..r.clone() },
        Request { mu_r: vec![exact("-1").unwrap()], ..r.clone() },
    ] {
        assert!(matches!(c.evaluate(&bad, &Monitor::new()), Err(Error::InvalidInput(_))));
    }
    assert!(Calculator::new(Parameters::default(), 0.0, 1).is_err() && Calculator::new(Parameters::default(), 1e-5, 0).is_err());
    assert!(Calculator::new(Parameters { mt: exact("0").unwrap(), ..Parameters::default() }, 1e-5, 1).is_err());
}

#[test]
fn a_stop_gives_cancelled_and_the_next_call_works() {
    let (c, r) = (calculator(5), ask(Channel::Gluons, &["loop1_tree"], Scheme::Bare));
    let m = Monitor::new();
    m.cancel();
    assert_eq!(c.evaluate(&r, &m).map(|_| ()), Err(Error::Cancelled));
    let m = Monitor::new();
    std::thread::scope(|s| {
        // As soon as the work has begun.
        s.spawn(|| {
            while m.snapshot().detail.is_empty() { std::thread::yield_now(); }
            m.cancel();
        });
        assert_eq!(c.evaluate(&r, &m).map(|_| ()), Err(Error::Cancelled));
    });
    run(&c, &r);
}

/// The predicted poles against those that other calculations give for every mass.
#[cfg(feature = "two-loop")]
#[test]
fn poles_of_both_ways_agree() {
    for (channel, term) in [(Channel::Gluons, "loop2_tree_poles"), (Channel::Gluons, "loop2_tree_nl1_poles"), (Channel::Quarks, "loop2_tree_nl1_poles")] {
        let mu = vec![exact("250").unwrap()];
        let c = calculator(5);
        let r = Request { mu_r: mu, ..ask(channel, &[term], Scheme::Renormalised) };
        let direct = run(&c, &r);
        assert_ne!(direct.terms[0].calculation, Calculation::Complete);
        let event = c.event(&r, 0).unwrap();
        let (predicted, report) = c.calculate(Calculation::Complete, &r, &event, &[(0, "")], &Monitor::new()).unwrap();
        assert!(report.is_none(), "poles need no data");
        for (a, b) in direct.terms[0].values[0].iter().zip(&predicted[0]) {
            let b = c.value(b, 1.0);
            assert!((a.value - b.value).abs() <= 1e-8 * a.value.abs() + 2.0 * (a.error + b.error), "{} {term}: {} and {}", channel.name(), a.value, b.value);
        }
    }
    let poles = run(&calculator(5), &ask(Channel::Quarks, &["loop2_tree_poles"], Scheme::Subtracted));
    assert!(poles.terms[0].values[0].iter().all(|v| v.zero));
}

/// Without data and without other masses there is a reason and no number.
#[cfg(feature = "two-loop")]
#[test]
fn the_complete_part_says_what_is_missing() {
    let folder = std::env::temp_dir().join(format!("pp-tth-no-data-{}", std::process::id()));
    let settings = Settings { data: Some(folder.clone()), save: Some(folder), ..Settings::default() };
    let c = Calculator { settings, ..calculator(5) };
    let x = c.evaluate(&ask(Channel::Quarks, &["tree2", "loop2_tree"], Scheme::Subtracted), &Monitor::new()).unwrap();
    assert!(x.terms[0].values[0][0].met, "the tree is there all the same");
    assert!(matches!(&x.failures[0][..], [(1, Error::MissingData(m))] if m.contains("pp_tth data fetch --channel qqbar")), "{:?}", x.failures);
    let heavier = Calculator { parameters: Parameters { mt: exact("172.5").unwrap(), ..Parameters::default() }, ..c };
    let x = heavier.evaluate(&ask(Channel::Gluons, &["loop2_tree"], Scheme::Subtracted), &Monitor::new()).unwrap();
    assert!(matches!(&x.failures[0][..], [(0, Error::Unsupported(m))] if m.contains("1250/1733")), "{:?}", x.failures);
}

/// A path that only converged is told in the table, without a warning.
#[test]
fn only_bad_or_unknown_paths_give_a_warning() {
    let report = |guarded, warn, way: &str| Some(two_loop::Report { guarded, warn, way: way.into(), ..Default::default() });
    let reports = vec![report(true, false, "checked"), report(false, false, "path check: converged"), report(false, true, "not checked"), None];
    let x = Evaluation { terms: vec![], invariants: vec![], mu_r: vec![], failures: vec![], reports, seconds: 0.0 };
    assert_eq!(x.warnings(), ["point 2: not checked"]);
}
