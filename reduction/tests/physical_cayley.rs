//! Independent one-loop geometry from the generated edge shifts and external physical dot products.
use pp_tth_reduction::{
    ibp::{BoxProbe, MASS_RATIO, PentagonProbe, TriangleProbe},
    triangle_de::TriangleConnection,
};
use rustred::algebra::reconstruct::{rational_image, reconstruction_primes};
use serde::Deserialize;
use symbolica::domains::finite_field::{FiniteFieldCore, FiniteFieldElement, Zp64};
use symbolica::domains::{Field, Ring, RingOps};
use symbolica::prelude::Rational;
use symbolica::tensors::matrix::Matrix;

#[derive(Deserialize)]
struct Edge {
    native_loop_sign: i64,
    native_shift: [i64; 4],
    mass: String,
}
#[derive(Deserialize)]
struct Chords {
    native_edges: Vec<Edge>,
}
fn published() -> Vec<[Rational; 5]> {
    let q = |n, d| Rational::from((n, d));
    [
        [q(778, 21), q(-119, 16), q(232, 17), q(111, 43), q(-184, 25)],
        [q(509, 20), q(-187, 15), q(156, 23), q(97, 29), q(-300, 29)],
    ]
    .into_iter()
    .map(|[s, z23, z35, z45, z14]| {
        let x13 = &s - &z45 + &z23;
        let x24 = &s - &z35 + &z14;
        [s, x13, -z14, -z23, x24]
    })
    .collect()
}
fn cayley(
    edges: &[Edge],
    keep: &[usize],
    f: &Zp64,
    g: &[[FiniteFieldElement<u64>; 4]; 4],
    d: FiniteFieldElement<u64>,
) -> Result<Vec<u64>, String> {
    let size = keep.len() as u32;
    let mut y = Matrix::new(size, size, f.clone());
    for (i, &li) in keep.iter().enumerate() {
        for (j, &lj) in keep.iter().enumerate() {
            let x = &edges[li];
            let z = &edges[lj];
            let delta: [i64; 4] = std::array::from_fn(|k| {
                x.native_loop_sign * x.native_shift[k] - z.native_loop_sign * z.native_shift[k]
            });
            let mut square = f.zero();
            for a in 0..4 {
                for b in 0..4 {
                    let v = delta[a] * delta[b];
                    let m = f.to_element(v.unsigned_abs());
                    let m = if v < 0 { f.neg(&m) } else { m };
                    square = f.add(&square, &f.mul(&m, &g[a][b]));
                }
            }
            let mass = u64::from(x.mass == "top") + u64::from(z.mass == "top");
            y[(i as u32, j as u32)] = f.sub(&f.to_element(mass), &square);
        }
    }
    let c = f.sub(&d, &f.to_element(size as u64 + 1));
    let rhs = Matrix::from_linear(vec![c; size as usize], size, 1, f.clone())?;
    let solution = y.solve(&rhs).map_err(|e| format!("Cayley: {e:?}"))?;
    Ok((0..size)
        .map(|i| f.from_element(&solution[(i, 0)]))
        .collect())
}

#[test]
fn native_edge_cayley_checks_and_triangle_derivative_fresh_pivots() -> Result<(), String> {
    let native: Chords = serde_json::from_str(include_str!("../fixtures/d099-native-chords.json"))
        .map_err(|e| e.to_string())?;
    let triangle = TriangleProbe::new()?;
    let bx = BoxProbe::new()?;
    let pent = PentagonProbe::new()?;
    let de = TriangleConnection::new(MASS_RATIO)?;
    let rules = de.index_rules()?;
    for event in published() {
        for prime in reconstruction_primes(2) {
            for dimension in [Rational::from((13, 5)), Rational::from((17, 3))] {
                let f = Zp64::new(prime);
                let convert = |v: &Rational| rational_image(v, &f).ok_or("singular rational event");
                let d = convert(&dimension)?;
                let [s, x13, x14, x23, x24] = event.clone().map(|v| convert(&v).unwrap());
                let zero = f.zero();
                let one = f.one();
                let two = f.to_element(2);
                let h = convert(&Rational::from(MASS_RATIO))?;
                let half = |v| f.div(&v, &two);
                let pair = half(f.add(
                    &f.sub(&f.sub(&h, &s), &two),
                    &f.add(&f.add(&x13, &x14), &f.add(&x23, &x24)),
                ));
                let gram = [
                    [zero, half(s), half(x13), half(x14)],
                    [half(s), zero, half(x23), half(x24)],
                    [half(x13), half(x23), one, pair],
                    [half(x14), half(x24), pair, one],
                ];
                let tr = [d, f.sub(&one, &x13), f.sub(&one, &x24)].map(|v| f.from_element(&v));
                let bc = [
                    d,
                    s,
                    f.sub(&f.sub(&s, &x13), &x14),
                    f.sub(&f.sub(&s, &x23), &x24),
                ]
                .map(|v| f.from_element(&v));
                let pc = [d, s, x13, x14, x23, x24].map(|v| f.from_element(&v));
                assert_eq!(
                    triangle.sample(prime, &tr)?,
                    cayley(&native.native_edges, &[0, 2, 3], &f, &gram, d)?
                );
                assert_eq!(
                    bx.sample(prime, &bc)?,
                    cayley(&native.native_edges, &[1, 2, 3, 4], &f, &gram, d)?
                );
                assert_eq!(
                    pent.sample(prime, &pc)?,
                    cayley(&native.native_edges, &[0, 1, 2, 3, 4], &f, &gram, d)?
                );
                let laporta = de.sample(prime, &tr)?;
                assert_eq!(laporta, de.sample_with_pivots(prime, &tr, true)?);
                assert_eq!(laporta, de.sample_parametric(&rules, prime, &tr)?);
            }
        }
    }
    Ok(())
}

#[test]
fn closed_top_rank_two_propagator_moments() -> Result<(), String> {
    use pp_tth_reduction::triangle_de::PHYSICAL_MASS_RATIO;
    let triangle = TriangleConnection::closed_top(PHYSICAL_MASS_RATIO)?;
    let moments = triangle.laporta.for_targets(&[
        [-1, 1, 1],
        [1, -1, 1],
        [1, 1, -1],
        [1, 0, 0],
        [0, 1, 0],
        [0, 0, 1],
    ])?;
    let index = triangle.index_rules()?;
    for prime in reconstruction_primes(2) {
        let f = Zp64::new(prime);
        let (s, u) = (f.to_element(23), f.to_element(11));
        let h = rational_image(&Rational::from(PHYSICAL_MASS_RATIO), &f).unwrap();
        let point = [17, 23, 11];
        let v = triangle.sample(prime, &point)?;
        assert_eq!(v, triangle.sample_parametric(&index, prime, &point)?);
        let tab = moments.residue_table(prime, &point, true)?;
        let distances = [[f.zero(), s, u], [s, f.zero(), h], [u, h, f.zero()]];
        for (i, n) in moments.targets.iter().enumerate() {
            let mut predicted = f.zero();
            let mut expected = f.zero();
            let mut tad = f.zero();
            for (master, &v) in tab.masters.iter().zip(&tab.values[i]) {
                let active = master.iter().filter(|&&x| x == 1).count();
                if active == 1 {
                    tad = f.add(&tad, &f.to_element(v));
                } else if active == 2 {
                    let Some(slot) = n.iter().position(|&v| v < 0) else {
                        assert_eq!(v, 0);
                        continue;
                    };
                    if master[slot] == 0 {
                        predicted = f.to_element(v);
                    } else {
                        assert_eq!(v, 0);
                    }
                } else {
                    assert_eq!(v, 0);
                }
            }
            if let Some(slot) = n.iter().position(|&v| v < 0) {
                let j = (slot + 1) % 3;
                let k = (slot + 2) % 3;
                expected = f.div(
                    &f.sub(
                        &f.add(&distances[slot][j], &distances[slot][k]),
                        &distances[j][k],
                    ),
                    &f.to_element(2),
                );
            }
            assert_eq!(expected, predicted);
            assert_eq!(tad, f.one());
        }
    }
    Ok(())
}

#[test]
fn fixed_event_reselection_recovers_vanishing_generic_minor() -> Result<(), String> {
    use pp_tth_reduction::routed::{Line, Mass, RoutedFamily};
    let family = RoutedFamily {
        propagators: [
            [-1, -1, 0, 1],
            [-1, -1, 0, 0],
            [-1, -1, 1, 1],
            [0, -1, 0, 0],
            [0; 4],
        ]
        .into_iter()
        .enumerate()
        .map(|(i, shift)| Line {
            mass: if i == 0 { Mass::Zero } else { Mass::Top },
            shift,
        })
        .collect(),
    };
    let mut targets = vec![[1; 5], [1, 1, 1, 1, -1], [2, 1, 1, 1, 0]];
    for i in 0..5 {
        let mut n = [1; 5];
        n[i] = 2;
        targets.push(n);
    }
    targets.sort();
    let probe = family.probe(&targets)?;
    let q = |n, d| Rational::from((n, d));
    let point = [
        q(13, 3),
        q(11, 30),
        q(20, 1),
        q(-22, 3),
        q(-3, 1),
        q(-17, 3),
        q(-29, 5),
    ];
    let p = reconstruction_primes(1)[0];
    let original = probe.laporta.rational_table(p, &point, false).unwrap_err();
    assert!(original.contains("unlucky"), "{original}");
    let fresh = probe.fresh_at_point(p, &point)?;
    assert_eq!(fresh.masters, probe.laporta.masters);
    assert_eq!(
        fresh.rational_table(p, &[], false)?.values,
        fresh.rational_table(p, &[], true)?.values
    );
    Ok(())
}
