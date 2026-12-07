use super::*;
use crate::{calculator::published_anchor, renormalization::PoleOperator};

#[test]
fn external_bilinears_recover_native_colours_with_independent_helicity_phases() {
    let p = published_anchor().unwrap();
    let mu = p.top_mass().powi(2);
    let born = GgBorn::from_point(&p).unwrap();
    let colours: [Vector; 16] = array::from_fn(|i| {
        array::from_fn(|j| C64::new((1 + i + j) as f64 / 31., (2 * i + j) as f64 / 17.))
    });
    let positive = colours.map(|row| row.map(|h| h * C64::new(-0.4, 0.7)));
    let products = |colours: &[Vector; 16]| {
        array::from_fn(|i| {
            let theta = 0.37 * (i + 1) as f64;
            let phase = C64::new(theta.cos(), theta.sin());
            born.helicities[i]
                .amplitudes
                .map(|b| colours[i].map(|h| (phase * b).conj() * (phase * h) * 2.))
        })
    };
    let bilinears = products(&colours);
    let hard = SuppliedGluonHard::ColourBilinears {
        finite: Box::new(bilinears),
        epsilon_one: Some(Box::new(products(&positive))),
    }
    .bind(&p, mu)
    .unwrap();
    let aligned = hard.colours.as_ref().unwrap();
    for (got, want) in [
        (&aligned.finite, &colours),
        (aligned.epsilon_one.as_ref().unwrap(), &positive),
    ] {
        for (a, b) in got.iter().flatten().zip(want.iter().flatten()) {
            let d = *a - *b;
            assert!(d.re.hypot(d.im) < 2e-15);
        }
    }
    let mut inconsistent = bilinears;
    inconsistent[3][0][2] = -inconsistent[3][0][2];
    assert!(
        SuppliedGluonHard::ColourBilinears {
            finite: Box::new(inconsistent),
            epsilon_one: None,
        }
        .bind(&p, mu)
        .is_err()
    );
}

#[test]
fn timelike_functions_match_independent_120_digit_direct_polylogs() {
    // mpmath.polylog and the original coth polynomial, evaluated at 120
    // decimals across the threshold, both Li3 algorithms and the boosted tail.
    for (eta, expect) in [
        (
            1e-14,
            [
                32.48205918258315,
                -6.003932626860494e15,
                -9.869604401089256e14,
                1.981907913670258e16,
            ],
        ),
        (
            1e-6,
            [
                32.48198022583574,
                -6.003932626797373e7,
                -9.869594176422314e6,
                8.245024076841109e7,
            ],
        ),
        (
            0.025,
            [
                30.56218727675659,
                -2398.5169863051323,
                -384.64181842227696,
                753.197384642766,
            ],
        ),
        (
            0.4,
            [
                13.359234296237412,
                -154.1430796497136,
                -15.76872078437056,
                5.76472480635092,
            ],
        ),
        (
            2.3,
            [
                59.91765509572714,
                -89.57014023491233,
                -0.1172947162462014,
                -0.22870847856718361,
            ],
        ),
        (
            20.,
            [
                552.653870135074,
                -86.81066691971596,
                3.1546182533406284e-15,
                -1.0410346844251375e-15,
            ],
        ),
    ] {
        let (g, h) = cusp::timelike(eta);
        for (got, target) in [g.re, g.im, h.re, h.im].into_iter().zip(expect) {
            assert!(
                (got - target).abs() <= 5e-14 * target.abs(),
                "η={eta} {got} vs {target}"
            );
        }
    }
}

#[test]
fn ordered_colour_mixing_matches_all_six_one_loop_charge_operators() {
    let p = published_anchor().unwrap();
    for scale in [37., p.top_mass().powi(2), 4e6] {
        let m = SoftMatrix::new(&p, scale).unwrap();
        let z = PoleOperator::new(&p, scale, 5).unwrap();
        for u in [[C64::new(1., 2.), ZERO], [ZERO, C64::new(-1.3, 0.28)]] {
            let g = m.gamma0([u[0], u[1], ZERO]);
            for (got, expected) in g.into_iter().zip(z.gg(u).single) {
                let delta = got - expected * (2. * super::super::REMOVE_LOOP_FACTOR);
                assert!(delta.re.hypot(delta.im) < 2e-12);
            }
        }
    }
}

#[test]
fn spin_averaging_and_positive_order_require_their_own_hard_inputs() {
    let p = published_anchor().unwrap();
    let mt2 = p.top_mass().powi(2);
    let b = full_gluon_poles(&p, mt2, None).unwrap();
    assert_eq!(b.cdr_spin_sum.highest_complete_epsilon_power, -3);
    let scalar = ProjectedGluonHard::new(&p, mt2, [ZERO; 16]).unwrap();
    assert!(full_gluon_poles(&p, 2. * mt2, Some(&scalar)).is_err());
    let c = full_gluon_poles(&p, mt2, Some(&scalar)).unwrap();
    assert_eq!(c.hv_spin_sum.highest_complete_epsilon_power, -2);
    let colours = [[ZERO; 3]; 16];
    let colour = ProjectedGluonHard::from_colours(&p, mt2, colours, Some(colours)).unwrap();
    let h = full_gluon_poles(&p, mt2, Some(&colour)).unwrap();
    assert_eq!(h.hv_spin_sum.highest_complete_epsilon_power, -1);
    assert_eq!(h.cdr_spin_sum.highest_complete_epsilon_power, -2);
    let inclusive = C64::new(0.16, -0.8);
    let colour = colour.with_cdr_epsilon_one(inclusive).unwrap();
    let d = full_gluon_poles(&p, mt2, Some(&colour)).unwrap();
    let delta = d.cdr_spin_sum.single.unwrap()
        - h.cdr_spin_sum.single_without_one_loop
        - inclusive * (GAMMA_PRIME / 4.);
    assert!(delta.re.hypot(delta.im) < 3e-14);
}
