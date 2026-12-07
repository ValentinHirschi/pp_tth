use pp_tth_reduction::ibp::{BubbleProbe, TRIANGLE_TARGETS, TriangleProbe};
use pp_tth_reduction::parametric::Projection;
use pp_tth_reduction::triangle_de::{PHYSICAL_MASS_RATIO, TriangleConnection};
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
use symbolica::domains::{Field, Ring, RingOps};

#[test]
fn massless_trace_derivative_and_repeated_dot_match() -> Result<(), String> {
    let probe = BubbleProbe::new()?;
    let rules = probe.index_rules()?;
    let deep = probe.0.for_targets(&[[3, 1], [2, 2], [1, 3]])?;
    for (p, d, s) in [(2_147_483_647, 11, 19), (1_000_000_007, 17, 29)] {
        let f = Zp64::new(p);
        let m = |n| f.to_element(n);
        let dim = m(d);
        let inv = m(s);
        let dot = f.neg(&f.div(&f.sub(&dim, &m(3)), &inv));
        let de = f.div(&f.sub(&dim, &m(4)), &f.mul(&m(2), &inv));
        let vp = f.div(
            &f.mul(&f.neg(&m(2)), &f.sub(&dim, &m(2))),
            &f.sub(&dim, &f.one()),
        );
        let expected = [dot, dot, de, vp].map(|v| f.from_element(&v));
        assert_eq!(probe.sample(p, &[d, s])?, expected);
        assert_eq!(probe.sample_parametric(&rules, p, &[d, s])?.0, expected);
        let (values, stats) =
            rules.table(p, &[d, s], &deep.targets, &deep.masters, Projection::Full)?;
        assert_eq!(values, deep.table(p, &[d, s])?.values);
        assert!(stats.index_systems >= 2);
    }
    assert!(probe.sample(91, &[3, 7]).is_err());
    assert!(probe.sample(1_000_000_007, &[5, 0]).is_err());
    assert!(probe.sample(1_000_000_007, &[1, 13]).is_err());
    Ok(())
}

#[test]
fn multiscale_triangle_keeps_all_pinches() -> Result<(), String> {
    let probe = TriangleProbe::new()?;
    let rules = probe.index_rules()?;
    let p = 1_000_000_007;
    let point = [11, p - 5, p - 7];
    let table = probe.0.table(p, &point)?;
    let (all, stats) = rules.table(
        p,
        &point,
        &TRIANGLE_TARGETS,
        &table.masters,
        Projection::Full,
    )?;
    assert_eq!(all, table.values);
    assert_eq!(table.masters.len(), 6);
    assert!(stats.index_systems > 1);
    Ok(())
}

#[test]
fn triangle_connection_obeys_independent_two_point_derivative() -> Result<(), String> {
    let conn = TriangleConnection::new(PHYSICAL_MASS_RATIO)?;
    let p = 1_000_000_007;
    let point = [13, p - 7, p - 5];
    let values = conn.sample(p, &point)?;
    let f = Zp64::new(p);
    let d = f.to_element(point[0]);
    let two = f.to_element(2);
    let four = f.to_element(4);
    let one = f.one();
    for axis in 0..2 {
        let s = f.to_element(point[1 + axis]);
        let den = f.mul(&f.mul(&two, &s), &f.sub(&s, &one));
        let top = f.div(
            &f.add(&f.mul(&f.sub(&d, &four), &s), &f.sub(&d, &two)),
            &den,
        );
        let tad = f.div(&f.neg(&f.sub(&d, &two)), &den);
        // Independent one-scale formula for the off-shell massless/massive bubble.
        // B'(s)=[((d-4)s+d-2) B(s)-(d-2) Tad]/[2s(s-1)].
        for row in 1..5 {
            let mut expected = [0u64; 5];
            if row == axis + 1 {
                expected[row] = f.from_element(&top);
                expected[4] = f.from_element(&tad);
            }
            let begin = axis * 25 + row * 5;
            assert_eq!(&values[begin..begin + 5], &expected);
        }
    }
    Ok(())
}

#[test]
fn physical_gluon_triangle_rank_two_moments() -> Result<(), String> {
    let probe = pp_tth_reduction::ibp::GluonTriangleProbe::new()?;
    let bubble = BubbleProbe::new()?;
    let p = 1_000_000_007;
    let f = Zp64::new(p);
    let s = f.to_element(19);
    let (one, two, three, four) = (f.one(), f.to_element(2), f.to_element(3), f.to_element(4));
    for dim in [4, 11] {
        let d = f.to_element(dim);
        let den = f.mul(&f.sub(&d, &two), &f.sub(&d, &one));
        let want = f.div(&f.mul(&two, &f.mul(&d, &f.sub(&d, &three))), &den);
        let mom1 = f.div(&f.neg(&s), &two);
        let mom2 = f.div(&f.mul(&d, &f.mul(&s, &s)), &f.mul(&four, &f.sub(&d, &one)));
        let actual = probe.sample(p, &[dim, 19])?;
        assert_eq!(actual, [want, mom1, mom2].map(|x| f.from_element(&x)));
        let vp = bubble.sample(p, &[dim, 19])?[3];
        let sum = f.add(&want, &f.to_element(vp));
        assert_eq!(sum, f.div(&f.mul(&two, &f.sub(&d, &four)), &den));
    }
    Ok(())
}

#[test]
fn routed_linear_isp_matches_tensor_triangle() -> Result<(), String> {
    use pp_tth_reduction::ibp::GluonTriangleProbe;
    use pp_tth_reduction::routed::{Coordinate, Line, Mass, RoutedFamily};
    let family = RoutedFamily {
        propagators: vec![
            Line {
                mass: Mass::Zero,
                shift: [0; 4],
            },
            Line {
                mass: Mass::Zero,
                shift: [1, 1, 0, 0],
            },
        ],
    };
    let targets = [[1, 1, 0, 0, 0], [1, 1, -1, 0, 0], [1, 1, -2, 0, 0]];
    let probe = family.probe(&targets)?;
    assert_eq!(probe.coordinates[2], Coordinate::Isp(1));
    let p = 1_000_000_007;
    let full = probe.laporta.table(p, &[11, 17, 19, 7, 23, 31, 37])?;
    assert_eq!(full.masters, [[1, 1, 0, 0, 0]]);
    let moments = GluonTriangleProbe::new()?.sample(p, &[11, 19])?;
    assert_eq!(full.values, [vec![1], vec![moments[1]], vec![moments[2]]]);
    Ok(())
}
