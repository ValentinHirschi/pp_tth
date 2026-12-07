use super::*;
use std::fs;
use std::time::{SystemTime, UNIX_EPOCH};
use symbolica_amflow::transport_cache::BoundaryIdentity;

#[test]
fn stationary_source_and_a_loop_with_monodromy() -> Result<()> {
    // y' = y/(2x) has the branch y(x) = (2−3i) sqrt(x) about x=1.
    let x = symbol!("pp_tth::identity_test_x");
    let system = AlgebraicKinematicSystem {
        epsilon: symbol!("pp_tth::identity_test_eps"),
        derivatives: BTreeMap::from([(x, vec![vec![Atom::num(1) / (Atom::var(x) * 2)]])]),
        roots: vec![],
    };
    let coord = |re, im| {
        BTreeMap::from([(
            x,
            Atom::num(Complex::new(Rational::from(re), Rational::from(im))),
        )])
    };
    let anchor = coord(1, 0);
    let precision = Precision::decimal(40)?;
    let value = precision.complex(2, -3);
    let uncertainty = precision.tolerance(24);
    let initial = LaurentExpansion {
        coefficients: BTreeMap::from([(0, value.clone())]),
        comparison_errors: BTreeMap::from([(0, uncertainty.clone())]),
        verified_digits: Some(20),
        working_bits: precision.bits,
        samples: 0,
        validation_samples: 0,
        refinements: 0,
    };
    let options = FlowOptions {
        digits: 12,
        workers: 1,
        ..Default::default()
    };
    let context = RunContext::default();
    let identity = BoundaryIdentity::with_algebraic_conditions(
        &system,
        &[Atom::var(symbol!("pp_tth::identity_test_y"))],
        &Atom::num(1),
        Prescription::PlusI0,
        "analytic square root at x=1",
        &[Atom::var(x)],
    )?;
    let stamp = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let directory =
        std::env::temp_dir().join(format!("pp-tth-identity-{}-{stamp}", std::process::id()));
    fs::create_dir(&directory)?;
    let (fresh, hit) = SharedMasters::cached_or_prepare_window(
        &directory,
        identity.clone(),
        &anchor,
        &system,
        &options,
        &context,
        0,
        0,
        || {
            SharedMasters::from_boundary_window(
                anchor.clone(),
                &system,
                &[initial],
                Duration::ZERO,
                &options,
                &context,
                0,
                0,
            )
        },
    )?;
    assert!(!hit);
    assert!(!fresh.preparation().kernel_cache_hit);
    let prepared_key = fresh.preparation().kernel_cache_key.clone().unwrap();
    let (restored, hit) = SharedMasters::cached_or_prepare_window(
        &directory,
        identity.clone(),
        &anchor,
        &system,
        &options,
        &context,
        0,
        0,
        || panic!("a source reopened from disk must bypass the solver"),
    )?;
    assert!(hit);
    assert!(restored.preparation().kernel_cache_hit);
    assert_eq!(
        restored.preparation().kernel_cache_key.as_deref(),
        Some(prepared_key.as_str())
    );
    let file = directory
        .join("prepared-connections")
        .join(format!("connection-{prepared_key}.bin"));
    let mut corrupted = fs::read(&file)?;
    *corrupted.last_mut().unwrap() ^= 1;
    fs::write(&file, corrupted)?;
    let damaged = SharedMasters::cached_or_prepare_window(
        &directory,
        identity,
        &anchor,
        &system,
        &options,
        &context,
        0,
        0,
        || panic!("corrupt prepared data must not enter a numerical solve"),
    );
    assert!(matches!(damaged, Err(Error::Cache(_))));
    fs::remove_dir_all(directory)?;
    for masters in [&fresh, &restored] {
        let here = masters.evaluate(&anchor, &[], &options, &context)?;
        assert_eq!(here.coefficients[0][0], value);
        assert_eq!(here.errors[0][0], uncertainty);
        assert_eq!(here.transport_errors[0][0], precision.real(0));
        assert_eq!(here.verified_digits, 20);
        assert_eq!(here.working_bits, precision.bits);
        assert_eq!(here.diagnostics.steps, 0);
        assert_eq!(here.diagnostics.amplification, 1.);
        let excessive = FlowOptions {
            digits: 21,
            ..options.clone()
        };
        assert!(matches!(
            masters.evaluate(&anchor, &[], &excessive, &context),
            Err(Error::Accuracy(_))
        ));
    }
    let path = [coord(0, 1), coord(-1, 0), coord(0, -1)];
    let around = restored.evaluate(&anchor, &path, &options, &context)?;
    let from_memory = fresh.evaluate(&anchor, &path, &options, &context)?;
    assert_eq!(around.coefficients, from_memory.coefficients);
    assert_eq!(around.errors, from_memory.errors);
    assert_eq!(around.transport_errors, from_memory.transport_errors);
    assert_eq!(around.diagnostics.steps, from_memory.diagnostics.steps);
    assert!(around.diagnostics.steps >= 4);
    let difference = precision.norm(&precision.add(&around.coefficients[0][0], &value));
    assert!(difference <= around.errors[0][0]);
    Ok(())
}
