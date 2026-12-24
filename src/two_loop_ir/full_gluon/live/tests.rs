//! The one call against the two calls, the stored amplitude at the published anchor, the exchange of the
//! gluons, a second scale and another frame; then the same tests with planted faults.
use super::*;
use crate::calculator::published_anchor;
use crate::two_loop_ir::full_gluon::{BETA0, FullGluonInterference};
use oneloop_live::api::OneLoop;
use serde_json::Value;

/// First event of the MadLoop tables, 500 GeV.
const EVENT: [[f64; 4]; 5] = [
    [250.0, 0.0, 0.0, 250.0],
    [250.0, 0.0, 0.0, -250.0],
    [175.2342697698334, -4.433226676655815, -23.77594657580581, 9.445113415123416],
    [181.81135502226388, -35.12091059704763, -0.08258223783436236, 42.29649671119161],
    [142.95437520790279, 39.55413727370344, 23.85852881364017, -51.74161012631501],
];
const MU2: f64 = 30032.89;

fn point(p: [[f64; 4]; 5]) -> PhaseSpacePoint {
    PhaseSpacePoint::new(p, 173.3, 125.).unwrap()
}
fn amplitude(p: &PhaseSpacePoint, mu2: f64) -> OneLoop {
    crate::live::one_loop(Channel::Gg, p.momenta(), p.top_mass(), p.higgs_mass(), mu2, 5, 1)
        .unwrap()
        .1
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Fault {
    None,
    /// The factor 16π² is not applied.
    LoopFactor,
    /// H¹ of (+,+,+,+) and (+,-,+,-) exchanged.
    Helicities,
    /// TᵃTᵇ and TᵇTᵃ of H¹ exchanged.
    Colours,
    /// H¹[1] set to zero.
    EpsilonOne,
}
const FAULTS: [Fault; 4] =
    [Fault::LoopFactor, Fault::Helicities, Fault::Colours, Fault::EpsilonOne];

/// The poles with a fault in the result of the conversion.
fn poles(p: &PhaseSpacePoint, m: &OneLoop, fault: Fault) -> FullGluonPoles {
    let hard = ProjectedGluonHard::from_one_loop(p, m).unwrap();
    let c = hard.colours.as_ref().unwrap();
    let mut rows = [c.finite, c.epsilon_one.unwrap()];
    for r in &mut rows {
        match fault {
            Fault::None | Fault::EpsilonOne => {}
            Fault::LoopFactor => *r = r.map(|v| v.map(|z| z / REMOVE_LOOP_FACTOR)),
            Fault::Helicities => r.swap(15, 10),
            Fault::Colours => r.iter_mut().for_each(|v| v.swap(0, 1)),
        }
    }
    if fault == Fault::EpsilonOne {
        rows[1] = [[ZERO; 3]; 16];
    }
    let hard = ProjectedGluonHard::from_colours(p, m.mu_squared, rows[0], Some(rows[1])).unwrap();
    full_gluon_poles(p, m.mu_squared, Some(&hard)).unwrap()
}

type Four = [C64; 4];
fn four(x: &FullGluonInterference) -> Four {
    [x.fourth, x.third, x.double.unwrap(), x.single.unwrap()]
}
/// All helicities, then the HV sum.
fn rows(x: &FullGluonPoles) -> Vec<Four> {
    x.helicities.iter().map(|h| &h.interference).chain([&x.hv_spin_sum]).map(four).collect()
}
/// Largest difference per pole, relative to the largest entry of that pole.
fn miss(a: &[Four], b: &[Four]) -> f64 {
    assert_eq!(a.len(), b.len());
    (0..4)
        .map(|k| {
            let top = b.iter().map(|v| size(v[k])).fold(0., f64::max);
            a.iter().zip(b).map(|(x, y)| size(x[k] - y[k])).fold(0., f64::max) / top
        })
        .fold(0., f64::max)
}

/// `one_loop_hard` as a user builds it from the two calls, or from a stored result.
fn supplied(result: &Value) -> SuppliedGluonHard {
    let powers = result["epsilon_powers"].as_array().unwrap();
    let factor = 16. * std::f64::consts::PI.powi(2);
    let order = |n: i64| -> Value {
        let k = powers.iter().position(|v| v.as_f64() == Some(n as f64)).unwrap();
        let entry = |z: &Value| {
            serde_json::json!({"re":z["re"].as_f64().unwrap()*factor,"im":z["im"].as_f64().unwrap()*factor})
        };
        let list = |v: &Value| v.as_array().unwrap().iter().map(entry).collect::<Vec<_>>();
        result["helicities"].as_array().unwrap().iter().map(|h| list(&h["hard_amplitudes"][k])).collect()
    };
    serde_json::from_value(
        serde_json::json!({"kind":"colour_amplitudes","finite":order(0),"epsilon_one":order(1)}),
    )
    .unwrap()
}

/// The poles at the scale of `at` from those at the scale of `from`, by the running coupling alone.
/// With q=exp(-ε ln(μ'²/μ²)): M²' = q⁻² [M² - 2 r q M¹'] + finite, r = -β₀ (1-q)/ε.
fn evolved(from: &[Four], mu2: f64, at: &OneLoop) -> Vec<Four> {
    let l = (at.mu_squared / mu2).ln();
    let i = &at.helicities;
    let one = i.iter().map(|h| &h.interference[1]).chain([&at.interference[1]]);
    let q = [1., -l, l * l / 2.];
    let r = [-BETA0 * l, BETA0 * l * l / 2.];
    let rq = [r[0] * q[0], r[1] * q[0] + r[0] * q[1]];
    from.iter()
        .zip(one)
        .map(|(m2, m1)| {
            let m1: [C64; 2] =
                array::from_fn(|k| C64::new(m1.value[k].re, m1.value[k].im) * REMOVE_LOOP_FACTOR);
            let mut b = *m2;
            b[2] = b[2] - m1[0] * (2. * rq[0]);
            b[3] = b[3] - (m1[1] * rq[0] + m1[0] * rq[1]) * 2.;
            let grow = [1., 2. * l, 2. * l * l, 4. * l * l * l / 3.];
            array::from_fn(|n| (0..=n).fold(ZERO, |s, j| s + b[j] * grow[n - j]))
        })
        .collect()
}

/// The rows of the event with exchanged gluons, back in the order of the original event.
fn exchanged_back(x: &FullGluonPoles) -> Vec<Four> {
    let all = rows(x);
    (0..16usize)
        .map(|i| all[(i & 3) | (i & 8) >> 1 | (i & 4) << 1])
        .chain([all[16]])
        .collect()
}

#[test]
fn one_call_and_planted_faults() {
    let anchor = published_anchor().unwrap();
    let stored: Value = serde_json::from_str(
        &std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/benchmarks/full-virtual-buccioni.json")).unwrap(),
    )
    .unwrap();
    let stored = &stored["result"];
    let anchor_mu2 = stored["mu_squared"].as_f64().unwrap();
    let from_anchor =
        full_gluon_poles_with_input(&anchor, anchor_mu2, Some(&supplied(stored)), None).unwrap();
    let at_anchor = amplitude(&anchor, anchor_mu2);

    let p = point(EVENT);
    let mut q = EVENT;
    q.swap(0, 1);
    let exchanged = point(q);
    let (m, other) = (amplitude(&p, MU2), amplitude(&exchanged, MU2));
    let second = amplitude(&p, 2.5 * MU2);
    let two_calls = {
        let r = crate::live::full_virtual(Channel::Gg, &EVENT, 173.3, 125., MU2, 5, 1).unwrap();
        full_gluon_poles_with_input(&p, MU2, Some(&supplied(&r)), None).unwrap()
    };

    let tests = |f: Fault| -> [f64; 4] {
        let here = rows(&poles(&p, &m, f));
        [
            miss(&here, &rows(&two_calls)),
            miss(&rows(&poles(&anchor, &at_anchor, f)), &rows(&from_anchor)),
            miss(&exchanged_back(&poles(&exchanged, &other, f)), &here),
            miss(&evolved(&here, MU2, &second), &rows(&poles(&p, &second, f))),
        ]
    };
    let good = tests(Fault::None);
    println!("two calls, stored anchor, exchange of gluons, second scale: {good:?}");
    // The stored amplitude carries the errors of its integrals.
    for (miss, limit) in good.into_iter().zip([1e-14, 1e-9, 1e-12, 1e-12]) {
        assert!(miss < limit, "{good:?}");
    }
    // The exchange cannot see faults that treat both gluons alike.
    let seen = [
        [true, true, false, true],
        [true, true, true, true],
        [true, true, false, true],
        [true, true, false, true],
    ];
    for (f, seen) in FAULTS.into_iter().zip(seen) {
        let bad = tests(f);
        println!("{f:?}: {bad:?}");
        assert_eq!(bad.map(|x| x > 1e-6), seen, "{f:?} {bad:?}");
    }

    // The public call is the same calculation, and it states the errors.
    let call = full_gluon_poles_at_event(&p, MU2, None, None, false).unwrap();
    assert_eq!(miss(&rows(&call), &rows(&poles(&p, &m, Fault::None))), 0.);
    assert_eq!(call.hv_spin_sum.highest_complete_epsilon_power, -1);
    assert_eq!(call.cdr_spin_sum.highest_complete_epsilon_power, -2);
    let swapped = full_gluon_poles_at_event(&exchanged, MU2, None, None, false).unwrap();
    let (e, s) = (call.computed_one_loop.unwrap(), swapped.computed_one_loop.unwrap());
    for (a, b, x, y) in [
        (call.hv_spin_sum.double, swapped.hv_spin_sum.double, e.double.spin_sum, s.double.spin_sum),
        (call.hv_spin_sum.single, swapped.hv_spin_sum.single, e.hv_single.spin_sum, s.hv_single.spin_sum),
    ] {
        let (a, b) = (a.unwrap(), b.unwrap());
        assert!(size(a - b) <= x.abs_error + y.abs_error);
        assert!(x.abs_error > 0. && x.abs_error < 1e-11 * size(a));
        assert!(x.input_error > 0. && x.input_error < 1e-11 * size(a));
    }
}

/// Mistakes in the assignment of the loop amplitude to helicities and colours are refused before any pole.
#[test]
fn conversion_refuses_exchanged_states() {
    let p = point(EVENT);
    let good = amplitude(&p, MU2);
    assert!(ProjectedGluonHard::from_one_loop(&p, &good).is_ok());
    let refused = |change: &dyn Fn(&mut OneLoop)| {
        let mut m = good.clone();
        change(&mut m);
        ProjectedGluonHard::from_one_loop(&p, &m).is_err()
    };
    assert!(refused(&|m| {
        let (a, b) = m.helicities.split_at_mut(11);
        std::mem::swap(&mut a[10].amplitudes, &mut b[4].amplitudes);
        std::mem::swap(&mut a[10].interference, &mut b[4].interference);
    }));
    assert!(refused(&|m| {
        for h in &mut m.helicities {
            for row in &mut h.amplitudes[HARD].value {
                row.swap(0, 1);
            }
        }
    }));
    assert!(refused(&|m| m.helicities.swap(10, 15)));
    assert!(refused(&|m| m.helicities.iter_mut().for_each(|h| h.born.swap(0, 1))));
    assert!(refused(&|m| m.n_light = 4));
    assert!(refused(&|m| m.last_order = 0));
}

/// Rotation by 3-4-5 and 5-12-13 angles.
fn rotate([e, x, y, z]: [f64; 4]) -> [f64; 4] {
    let (x, y) = (0.6 * x - 0.8 * y, 0.8 * x + 0.6 * y);
    [e, x, (5. * y - 12. * z) / 13., (12. * y + 5. * z) / 13.]
}

/// The sum over helicities does not depend on the frame; single helicities of the tops do.
#[test]
fn a_general_frame_gives_the_same_sum() {
    let boost = |v: [f64; 4]| {
        let [e, x, y, z] = rotate(v);
        [1.25 * (e + 0.6 * x), 1.25 * (x + 0.6 * e), y, z]
    };
    let a = full_gluon_poles_at_event(&point(EVENT), MU2, None, None, false).unwrap();
    let b = full_gluon_poles_at_event(&point(EVENT.map(boost)), MU2, None, None, false).unwrap();
    let miss = miss(&[four(&b.hv_spin_sum)], &[four(&a.hv_spin_sum)]);
    println!("other frame: {miss:.1e}");
    assert!(miss < 1e-12);
}

#[test]
fn short_answer_and_refusals() {
    let p = point(EVENT);
    let tree = full_gluon_poles_at_event(&p, MU2, None, None, true).unwrap();
    assert_eq!(tree.hv_spin_sum.highest_complete_epsilon_power, -3);
    assert!(tree.one_loop_hard_source.is_none() && tree.computed_one_loop.is_none());
    let hard = SuppliedGluonHard::FiniteInterference { finite: Box::new([ZERO; 16]) };
    assert!(full_gluon_poles_at_event(&p, MU2, Some(&hard), None, true).is_err());
    assert!(full_gluon_poles_at_event(&p, MU2, None, Some(ZERO), true).is_err());
    // All momenta in one plane with the beams.
    let e = 17f64.sqrt();
    let mh = 12. - 2. * e;
    let plane = [[6., 0., 0., 6.], [6., 0., 0., -6.], [e, 4., 0., 0.], [e, -4., 0., 0.], [mh, 0., 0., 0.]];
    let plane = PhaseSpacePoint::new(plane, 1., mh).unwrap();
    let reason = full_gluon_poles_at_event(&plane, 1., None, None, false).err().unwrap();
    assert!(reason.contains("singular"), "{reason}");
    assert!(full_gluon_poles_at_event(&plane, 1., None, None, true).is_ok());
}

/// An antitop almost along the negative z axis: the poles agree with those of the rotated event within
/// the stated errors. The comparison of the two trees refuses the event if the tree loses its digits.
#[test]
fn antitop_near_the_negative_z_axis() {
    let event = |x: f64| {
        let (t, a) = ([50., 80., 20.], [x, x, -200.]);
        let h: [f64; 3] = array::from_fn(|i| -t[i] - a[i]);
        let on_shell = |p: [f64; 3], m: f64| {
            let e = (p.iter().map(|x| x * x).sum::<f64>() + m * m).sqrt();
            [e, p[0], p[1], p[2]]
        };
        let [t, a, h] = [on_shell(t, 173.3), on_shell(a, 173.3), on_shell(h, 125.)];
        let e = (t[0] + a[0] + h[0]) / 2.;
        [[e, 0., 0., e], [e, 0., 0., -e], t, a, h]
    };
    for x in [1., 0.02, 1e-6] {
        let a = full_gluon_poles_at_event(&point(event(x)), MU2, None, None, false).unwrap();
        let b = full_gluon_poles_at_event(&point(event(x).map(rotate)), MU2, None, None, false).unwrap();
        let (e, f) = (a.computed_one_loop.as_ref().unwrap(), b.computed_one_loop.as_ref().unwrap());
        // Rotations keep helicities, so this holds for each of them.
        let mut worst = 0f64;
        for i in 0..16 {
            let (u, v) = (&a.helicities[i].interference, &b.helicities[i].interference);
            for (u, v, e, f) in [
                (u.double, v.double, &e.double, &f.double),
                (u.single, v.single, &e.hv_single, &f.hv_single),
            ] {
                let all = |x: PoleError| x.abs_error + x.input_error;
                let ratio = size(u.unwrap() - v.unwrap()) / (all(e.by_helicity[i]) + all(f.by_helicity[i]));
                worst = worst.max(ratio);
            }
        }
        println!("{x}: trees {:.1e} {:.1e}, difference over stated error {worst:.2}", e.tree_difference, f.tree_difference);
        assert!(worst < 1. && e.tree_difference < 1e-13 && f.tree_difference < 1e-13);
    }
    let near = event(1e-6);
    let old = |p| crate::amplitude::with_old_expression(|| full_gluon_poles_at_event(&point(p), MU2, None, None, false));
    let reason = old(near).err().unwrap();
    assert!(reason.contains("trees of the two programs differ"), "{reason}");
    assert!(old(near.map(rotate)).is_ok());
}
