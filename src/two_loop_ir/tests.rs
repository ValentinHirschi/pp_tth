use super::*;
use crate::kinematics::Orientation;

fn chen1() -> PhaseSpacePoint {
    PhaseSpacePoint::from_invariants(
        [
            10.,
            -1339. / 920.,
            -2269. / 465.,
            -1951. / 620.,
            -1803. / 1810.,
        ],
        1.,
        (8_085_251_f64 / 15_486_360.).sqrt(),
        Orientation::Negative,
    )
    .unwrap()
}

#[test]
fn light_poles_keep_hv_and_cdr_distinct_and_report_missing_gluon_hard() {
    let point = chen1();
    let q = light_poles_for_flavours(Channel::Qqbar, &point, 1., 5, None).unwrap();
    assert_eq!(q.complete_through_epsilon_power, -1);
    assert!((q.cdr_spin_sum.single.unwrap().re - 5. * 96.3769979093).abs() < 2e-6);
    let g = light_poles_for_flavours(Channel::Gg, &point, 1., 1, None).unwrap();
    assert_eq!(g.complete_through_epsilon_power, -2);
    assert!(g.cdr_spin_sum.single.is_none());
    assert!(g.required_for_single_pole.is_some());
    assert!((g.cdr_spin_sum.higher_poles[2].re - 2755.8358996782).abs() < 5e-7);
    assert!((g.hv_spin_sum.higher_poles[2].re - g.cdr_spin_sum.higher_poles[2].re).abs() > 100.);
    let z = light_poles_for_flavours(Channel::Gg, &point, 1., 0, None).unwrap();
    assert_eq!(z.complete_through_epsilon_power, -1);
    assert_eq!(z.cdr_spin_sum.single, Some(ZERO));
}

#[test]
fn a_gluon_hard_input_binds_the_scale_mass_and_oriented_event() {
    let p = chen1();
    let input = GluonHardInput::new(&p, 1., true, [ZERO; 16]).unwrap();
    assert!(light_poles(Channel::Gg, &p, 4., Some(&input)).is_err());
    assert!(light_poles(Channel::Qqbar, &p, 1., Some(&input)).is_err());
    let mirror = PhaseSpacePoint::from_invariants(
        p.invariants().coordinates(),
        1.,
        p.higgs_mass(),
        Orientation::Positive,
    )
    .unwrap();
    assert!(light_poles(Channel::Gg, &mirror, 1., Some(&input)).is_err());
    let g = light_poles(Channel::Gg, &p, 1., Some(&input)).unwrap();
    assert_eq!(g.closed_top_in_gluon_hard, Some(true));
    assert!(g.cdr_spin_sum.single.is_some());
}
