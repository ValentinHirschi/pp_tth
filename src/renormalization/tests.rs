use super::*;
use crate::amplitude::{colour_generator, gg_colour_components, qqbar_colour_components};

#[test]
fn publication_conversion_requires_the_top_mass_scale() {
    let native = [C64::new(1., -2.); 5];
    assert!(gluon_publication(native, 1., 5, 175.0_f64.powi(2), 175.00000000000017).is_ok());
    for (mu2, mt) in [(4., 1.), (1., -1.), (0., 1.), (f64::NAN, 1.)] {
        assert!(gluon_publication(native, 1., 5, mu2, mt).is_err());
    }
}

#[test]
fn hard_amplitude_subtracts_every_colour_component_before_interference() {
    use crate::amplitude::GgBorn;
    let k: f64 = 0.4;
    let et = k.hypot(1.);
    let beam = et + 0.35;
    let p = PhaseSpacePoint::new(
        [
            [beam, 0., 0., beam],
            [beam, 0., 0., -beam],
            [et, k, 0., 0.],
            [et, -k, 0., 0.],
            [0.7, 0., 0., 0.],
        ],
        1.,
        0.7,
    )
    .unwrap();
    let v = VirtualProjector::new(&p, 1., 5, TopCoupling::Decoupled).unwrap();
    let h = &GgBorn::from_point(&p).unwrap().helicities[0];
    let [a, b] = h.amplitudes;
    let [da, db] = h.internal_mass_insertion;
    let ir = v.infrared.gg([a, b]);
    let uv = UvCounterterms::new(Channel::Gg, 1., 1., 5, TopCoupling::Decoupled).unwrap();
    let ct = uv.renormalize(&[[ZERO; 3]; 5], &[a, b, ZERO], &[da, db, ZERO]);
    // A complex finite remainder in all three gluon colour tensors.
    let hard: [[_; 3]; 5] = array::from_fn(|k| {
        array::from_fn(|c| {
            if k < 2 {
                ZERO
            } else {
                C64::new((2 * k + c) as f64, (k + 3 * c) as f64) * 0.01
            }
        })
    });
    let expected = [ir.double, ir.single, hard[2], hard[3], hard[4]];
    let bare = array::from_fn(|k| array::from_fn(|c| expected[k][c] - ct[k][c]));
    let result = v.gg(h, &bare);
    for k in 0..5 {
        for c in 0..3 {
            assert!((result.hard_amplitude[k][c] - hard[k][c]).norm_squared() < 1e-26);
        }
        let cross = colour_inner_product(&[a, b, ZERO], &GG_COLOUR_GRAM, &hard[k]) * 2.;
        assert!((cross - result.hard_interference[k]).norm_squared() < 1e-26);
    }
}

#[test]
fn massive_phase_is_resolved_near_threshold() {
    let point = |k: f64| {
        let et = k.hypot(1.);
        let beam = et + 0.35;
        PhaseSpacePoint::new(
            [
                [beam, 0., 0., beam],
                [beam, 0., 0., -beam],
                [et, k, 0., 0.],
                [et, -k, 0., 0.],
                [0.7, 0., 0., 0.],
            ],
            1.,
            0.7,
        )
        .unwrap()
    };
    assert!(PoleOperator::new(&point(0.), 1., 5).is_err());
    let k = 1e-9;
    let ir = PoleOperator::new(&point(k), 1., 5).unwrap();
    assert!((ir.kinematic[5].re + 1.).abs() < 1e-14);
    assert!((ir.kinematic[5].im * 2. * k / PI - 1.).abs() < 1e-14);
}

#[test]
fn higher_uv_terms_match_published_os_mass_and_decoupling_expansions() {
    // Agarwal et al., Eqs. (43)-(45), converted from αs/(2π) to αs/(4π).
    for l in [-1.7_f64, 0., 2.1] {
        let m: f64 = 175.;
        let mu2 = m * m * l.exp();
        let quark = UvCounterterms::new(Channel::Qqbar, m, mu2, 5, TopCoupling::Decoupled).unwrap();
        let active = UvCounterterms::new(Channel::Qqbar, m, mu2, 5, TopCoupling::Active).unwrap();
        let gluon = UvCounterterms::new(Channel::Gg, m, mu2, 5, TopCoupling::Decoupled).unwrap();
        let p2 = PI * PI;
        let mass = [
            0.,
            -3.,
            -4. - 3. * l,
            -8. - 4. * l - 1.5 * l * l - p2 / 4.,
            -16. - 8. * l - 2. * l * l - l.powi(3) / 2. - p2 / 3. - p2 * l / 4. + ZETA_3,
        ];
        let matching = [
            0.,
            0.,
            4. * l / 3.,
            2. * l * l / 3. + p2 / 9.,
            2. * l.powi(3) / 9. + p2 * l / 9. - 4. * ZETA_3 / 9.,
        ];
        for i in 0..5 {
            assert!((quark.mass_insertion[i] / LOOP_FACTOR - CF * mass[i]).abs() < 1e-12);
            assert!(
                ((quark.born[i] - active.born[i]) / LOOP_FACTOR - TF * matching[i]).abs() < 1e-12
            );
            let beta = if i == 1 { -beta_0(5) } else { 0. };
            assert!((gluon.born[i] / LOOP_FACTOR - (2. * CF * mass[i] + beta)).abs() < 1e-12);
        }
    }
}

// Independently apply an SU(3) generator to each external colour index.
// This resolves singlet directions which the Born interference can miss.
fn gg_generator(c: usize, a: usize, b: usize) -> C64 {
    // [T^a,T^c]=G^c_{ab}T^b.
    let mut trace = ZERO;
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                trace += (colour_generator(a, i, j) * colour_generator(c, j, k)
                    - colour_generator(c, i, j) * colour_generator(a, j, k))
                    * colour_generator(b, k, i);
            }
        }
    }
    trace * 2.
}

fn fixed_colour<const N: usize>(basis: [C64; N], components: [C64; N]) -> C64 {
    basis
        .into_iter()
        .zip(components)
        .map(|(a, b)| a * b)
        .fold(ZERO, |a, b| a + b)
}

#[test]
fn individual_colour_dipoles_match_explicit_index_actions() {
    let a = C64::new(0.25, -0.75);
    let b = C64::new(-0.35, 0.6);
    let pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
    let gg: [[[C64; 8]; 8]; 8] =
        array::from_fn(|c| array::from_fn(|i| array::from_fn(|j| gg_generator(c, i, j))));
    for channel in [Channel::Qqbar, Channel::Gg] {
        let tree = |colours| match channel {
            Channel::Qqbar => fixed_colour(qqbar_colour_components(colours).unwrap(), [a, ZERO]),
            Channel::Gg => fixed_colour(gg_colour_components(colours).unwrap(), [a, b, ZERO]),
        };
        let n_colours = |leg| {
            if channel == Channel::Gg && leg < 2 {
                8
            } else {
                3
            }
        };
        let generator = |leg: usize, c: usize, i: usize, j: usize| {
            if channel == Channel::Gg && leg < 2 {
                gg[c][i][j]
            } else if leg == 3 || leg == 0 {
                -colour_generator(c, j, i)
            } else {
                colour_generator(c, i, j)
            }
        };
        let diag = if channel == Channel::Gg {
            -beta_0(5)
        } else {
            -3. * CF
        } - 2. * CF;
        for (pair, &(i, j)) in pairs.iter().enumerate() {
            let mut op = PoleOperator {
                kinematic: [ZERO; 6],
                n_light: 5,
            };
            op.kinematic[pair] = C64::new(1., 0.);
            let pp_qq = op.qqbar(a);
            let pp_gg = op.gg([a, b]);
            for colours in [
                [0, 0, 0, 0],
                [0, 0, 2, 2],
                [1, 1, 0, 0],
                [0, 2, 0, 2],
                [2, 1, 2, 1],
                [0, 1, 1, 1],
            ] {
                let acted = match channel {
                    Channel::Qqbar => {
                        fixed_colour(qqbar_colour_components(colours).unwrap(), pp_qq.single)
                    }
                    Channel::Gg => {
                        fixed_colour(gg_colour_components(colours).unwrap(), pp_gg.single)
                    }
                };
                let predicted = (acted / LOOP_FACTOR - tree(colours) * diag) / 2.;
                let mut reference = ZERO;
                for c in 0..8 {
                    for ii in 0..n_colours(i) {
                        for jj in 0..n_colours(j) {
                            let mut x = colours;
                            x[i] = ii;
                            x[j] = jj;
                            reference += generator(i, c, colours[i], ii)
                                * generator(j, c, colours[j], jj)
                                * tree(x);
                        }
                    }
                }
                assert!(
                    (reference - predicted).norm_squared().sqrt() < 1e-13,
                    "{channel:?} pair ({i},{j}) colours {colours:?}: {predicted:?} vs {reference:?}"
                );
            }
        }
    }
}
