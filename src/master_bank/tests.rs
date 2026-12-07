use super::*;
use crate::numerator::Coordinate;
use symbolica::prelude::*;

#[test]
fn tensor_moments_preserve_dimension_and_loop_translation() {
    let tadpole = |shift| Family {
        propagators: vec![Propagator {
            shift,
            mass: Mass::Top,
        }],
    };
    let f = tadpole([0; 4]);
    let moved = tadpole([1, 0, 0, 0]);
    let catalog = SectorCatalog::from_families([f.clone(), moved.clone()]);
    let d = Rational::from((7, 2));
    let mut bank = CommonBank::new(
        &catalog,
        Q,
        [1, 1, 19, -4, -3, -5, -6].map(Rational::from),
        d.clone(),
    )
    .unwrap();
    let layout = [
        Coordinate::Propagator(0),
        Coordinate::Isp(1),
        Coordinate::Isp(2),
        Coordinate::Isp(3),
        Coordinate::Isp(4),
    ];
    // In D dimensions ∫4(k·pt)²/(k²−1)=(4/D) A(1), pt²=1.
    let a2 = bank.reduce_target(&f, &layout, &[1, 0, 0, -2, 0]).unwrap();
    assert_eq!(a2, BTreeMap::from([(0, Rational::from(4) / &d)]));
    let odd = bank.reduce_target(&f, &layout, &[1, 0, 0, -1, 0]).unwrap();
    assert!(odd.is_empty());
    // Shifting the tadpole by p1 gives −2p1·pt=−(1−t13).
    let linear = bank
        .reduce_target(&moved, &layout, &[1, 0, 0, -1, 0])
        .unwrap();
    assert_eq!(linear, BTreeMap::from([(0, Rational::from(-5))]));
    assert!(
        bank.reduce_target(&f, &layout, &[-1, 0, 0, -2, 0])
            .unwrap()
            .is_empty()
    );
}

#[test]
fn crossed_gg_and_quark_banks_have_their_own_physical_ranks() {
    let inventory: serde_json::Value =
        serde_json::from_str(include_str!("../../benchmarks/one-loop-families.json")).unwrap();
    for (channel, local, physical) in [("gg", 87, 82), ("qqbar", 33, 33)] {
        let graph: Inventory =
            serde_json::from_value(inventory["channels"][channel]["inventory"].clone()).unwrap();
        let catalog = SectorCatalog::new(&graph);
        let field = Zp64::new(1_000_000_007);
        let mut x = [1, 0, 31, -4, -7, -2, -6].map(|a| field.nth(a.into()));
        x[1] = field.div(&field.nth(12.into()), &field.nth(23.into()));
        let mut bank = CommonBank::new(&catalog, field.clone(), x, field.nth(11.into())).unwrap();
        assert_eq!(bank.local_rank(), local);
        assert_eq!(bank.masters().count(), physical);
        let matrices = bank.connection().unwrap();
        assert!(matrices.iter().all(|m| m.len() == physical));
        let plan = bank.boundary_plan().unwrap();
        let mut columns: Vec<_> = plan
            .groups
            .iter()
            .flat_map(|g| g.targets.iter().map(|(i, _)| *i))
            .collect();
        columns.sort_unstable();
        assert_eq!(columns, (0..physical).collect::<Vec<_>>());
    }
}

/// Gauss–Legendre on [0,1], independent of the IBP and differential equations.
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut z = (std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            let mut derivative = 0.;
            for _ in 0..12 {
                let (mut a, mut b) = (1., z);
                for k in 2..=n {
                    let next = ((2 * k - 1) as f64 * z * b - (k - 1) as f64 * a) / k as f64;
                    a = b;
                    b = next;
                }
                derivative = n as f64 * (z * b - a) / (z * z - 1.);
                let dz = b / derivative;
                z -= dz;
                if dz.abs() < 2e-16 {
                    break;
                }
            }
            ((1. + z) / 2., 1. / ((1. - z * z) * derivative * derivative))
        })
        .collect()
}

fn scalar_parameter_integral(
    key: &ScalarSector,
    invariants: &[f64; 7],
    dimension: f64,
    nodes: &[(f64, f64)],
) -> f64 {
    let n = key.masses.len();
    let m: Vec<_> = key
        .masses
        .iter()
        .map(|mass| match mass {
            Mass::Zero => 0.,
            Mass::Top => 1.,
            Mass::Higgs => invariants[1],
        })
        .collect();
    let mut slots = (0..n).collect::<Vec<_>>();
    // Group the massive pair so u→0 resolves the shared lightlike singularity.
    slots.sort_by_key(|&i| key.masses[i] == Mass::Zero);
    let distances: Vec<f64> = key
        .intervals
        .iter()
        .map(|c| {
            c.iter()
                .zip(invariants)
                .map(|(&w, x)| f64::from(w) * x)
                .sum()
        })
        .collect();
    let mut total = 0.;
    let eval = |v: &[f64]| {
        let mut f = v.iter().zip(&m).map(|(xi, mi)| xi * mi).sum::<f64>();
        let mut k = 0;
        for i in 0..n {
            for j in i + 1..n {
                f -= v[i] * v[j] * distances[k];
                k += 1;
            }
        }
        assert!(f > 0., "nonpositive F={f} for {key:?} at {v:?}");
        f.powf(dimension / 2. - n as f64)
    };
    for &(z, wz) in nodes {
        let u = z * z;
        for &(v, wv) in nodes {
            let mut x = vec![0.; n];
            x[slots[0]] = u * v;
            x[slots[1]] = u * (1. - v);
            let weight = wz * wv * 2. * z * u;
            if n == 3 {
                x[slots[2]] = 1. - u;
                total += weight * eval(&x);
            } else {
                for &(w, ww) in nodes {
                    x[slots[2]] = (1. - u) * w;
                    x[slots[3]] = (1. - u) * (1. - w);
                    total += weight * (1. - u) * ww * eval(&x);
                }
            }
        }
    }
    total
}

#[test]
fn five_cross_family_integration_constants_vanish_in_a_common_euclidean_region() {
    // Common Γ(n-D/2)(−1)^n cancels within each equal-rank relation.
    // D=7 is away from the gamma poles and its parameter integrands are
    // integrable even at the lightlike corners of the boxes.
    let nodes = gauss_legendre(64);
    // Keeping the timelike top-pair recoil below 4 also places the all-heavy
    // triangles of the fifth relation on the real, subthreshold branch.
    let x = [1., 12. / 23., -0.07, 0.75, 0.81, 0.73, 0.78];
    for (i, relation) in super::symmetries::relations().into_iter().enumerate() {
        let mut sum = 0.;
        let mut scale = 0.;
        for (sector, coefficient) in relation {
            let value = scalar_parameter_integral(&sector, &x, 7., &nodes);
            let c: f64 = coefficient
                .iter()
                .zip(&x)
                .map(|(&v, w)| f64::from(v) * w)
                .sum();
            sum += c * value;
            scale += (c * value).abs();
        }
        assert!(
            sum.abs() < 1e-10 * scale,
            "relation {i}: normalized residual {}",
            sum.abs() / scale
        );
    }
}

#[test]
fn a_singular_physical_sample_cannot_change_the_symbolic_master_order() {
    let family = Family {
        propagators: [[0; 4], [1, 1, 0, 0]]
            .into_iter()
            .map(|shift| Propagator {
                mass: Mass::Zero,
                shift,
            })
            .collect(),
    };
    let catalog = SectorCatalog::from_families([family]);
    let x = [1, 2, 15, -3, -5, -7, -11].map(Rational::from);
    let generic = CommonBank::new(&catalog, Q, x.clone(), Rational::from(9)).unwrap();
    assert_eq!(generic.masters().count(), 1);
    let mut special = x;
    special[2] = Rational::from(0);
    let error = CommonBank::new(&catalog, Q, special, Rational::from(9))
        .err()
        .unwrap();
    assert!(error.contains("fixed physical master basis is singular") && error.contains("Cayley"));
}

#[test]
fn derivative_checkpoints_recover_the_same_polynomials_after_reordering_columns() {
    let bubble = |mass| Family {
        propagators: [[0; 4], [1, 1, 0, 0]]
            .map(|shift| Propagator { mass, shift })
            .to_vec(),
    };
    let heavy = bubble(Mass::Top);
    let key = ScalarSector::from_family(&heavy);
    let smaller = SectorCatalog::from_families([heavy.clone()]);
    let larger = SectorCatalog::from_families([heavy, bubble(Mass::Zero)]);
    let field = physical::RatField::new(Z);
    let poly = |a: Atom| a.to_rational_polynomial(&Q, &Z, None);
    let mut x = [1, 2, 15, -3, -5, -7, -11].map(|v| poly(Atom::num(v)));
    x[2] = poly(Atom::var(symbol!("pp_tth::checkpoint_s")));
    let d = poly(Atom::num(4) - Atom::var(symbol!("pp_tth::checkpoint_e")) * 2);
    let mut small = CommonBank::new(&smaller, field.clone(), x.clone(), d.clone()).unwrap();
    let mut large = CommonBank::new(&larger, field.clone(), x.clone(), d.clone()).unwrap();
    assert_ne!(
        small.masters().position(|k| k == &key),
        large.masters().position(|k| k == &key)
    );
    let directory = std::env::temp_dir().join(format!(
        "pp-tth-de-row-test-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let (_, first, _) = row_cache::assemble(&directory, &mut small).unwrap();
    assert_eq!(first, 0);
    let exact = large.connection().unwrap();
    let (restored, hits, _) = row_cache::assemble(&directory, &mut large).unwrap();
    assert_eq!(hits, 2);
    // Symbolica may store the polynomial generators in a different order
    // after a portable expression has been parsed in a fresh catalogue.
    let canonical = |matrices: &[Vec<Expansion<physical::Poly>>; 5]| {
        matrices
            .iter()
            .map(|axis| {
                axis.iter()
                    .map(|row| {
                        row.iter()
                            .map(|(&c, p)| (c, p.to_expression()))
                            .collect::<Vec<_>>()
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>()
    };
    assert_eq!(canonical(&restored), canonical(&exact));
    let mut repeat = CommonBank::new(&larger, field, x, d).unwrap();
    let (restored, hits, _) = row_cache::assemble(&directory, &mut repeat).unwrap();
    assert_eq!(hits, 3);
    assert_eq!(canonical(&restored), canonical(&exact));
}

#[test]
fn pentagon_derivatives_match_the_original_projective_and_dotted_reduction() {
    let inventory: serde_json::Value =
        serde_json::from_str(include_str!("../../benchmarks/one-loop-families.json")).unwrap();
    let graphs: Inventory =
        serde_json::from_value(inventory["channels"]["gg"]["inventory"].clone()).unwrap();
    let catalog = SectorCatalog::new(&graphs);
    for (prime, t) in [(1000000007u64, 0i64), (1000000009, 3), (2147483647, 8)] {
        let f = Zp64::new(prime);
        let mut x = [1, 0, 31 + t, -4 - t, -7 + t, -2 - 2 * t, -6 - t].map(|v| f.nth(v.into()));
        x[1] = f.div(&f.nth(12.into()), &f.nth(23.into()));
        let mut bank = ScalarBank::new(&catalog, f.clone(), x, f.nth((7 + t).into())).unwrap();
        let columns = bank
            .masters()
            .enumerate()
            .filter_map(|(i, k)| (k.masses.len() == 5).then_some(i))
            .collect::<Vec<_>>();
        assert_eq!(columns.len(), 12);
        for i in columns {
            let left = bank.connection_row(i).unwrap();
            let right = super::row_cache::pentagon::row(&mut bank, i).unwrap();
            assert_eq!(
                left, right,
                "five physical derivatives of gg pentagon {i} at p={prime}"
            );
        }
    }
}
