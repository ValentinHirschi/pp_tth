use super::*;
use crate::{
    families::{Family, Mass, Propagator},
    master_bank::PublishedBoundary,
};
use symbolica_amflow::algebraic::KernelDiagnostics;

#[test]
fn different_integrations_of_one_measured_cell_must_match_transport_only_errors() -> Result<()> {
    let p = Precision::decimal(40)?;
    let cell = |z| MasterSolution {
        coefficients: vec![vec![p.i(z)]],
        errors: vec![vec![p.real(10)]],
        transport_errors: vec![vec![p.tolerance(12)]],
        working_bits: p.bits,
        verified_digits: 12,
        germ: None,
        diagnostics: KernelDiagnostics::default(),
    };
    let mut merged = merge::Merged::new(1, -2, p)?;
    merged.add(&[0], &cell(2))?;
    assert!(matches!(
        merged.add(&[0], &cell(3)),
        Err(Error::Accuracy(_))
    ));
    Ok(())
}

#[test]
#[ignore = "one-worker native AMF integration and optional persistent-cache replay"]
fn native_one_master_block_has_the_genuine_massive_tadpole_boundary() -> Result<()> {
    let catalog = SectorCatalog::from_families([Family {
        propagators: vec![Propagator {
            mass: Mass::Top,
            shift: [0; 4],
        }],
    }]);
    let at = PublishedBoundary::point();
    let ctx = RunContext::default();
    let options = FlowOptions {
        digits: 7,
        workers: 1,
        ..Default::default()
    };
    let directory =
        std::env::var_os("PP_TTH_TEST_NATIVE_BLOCK_CACHE").map(std::path::PathBuf::from);
    let build = || -> Result<(BlockedBank, bool)> {
        let c = match &directory {
            Some(d) => PhysicalConnection::standard_cached(d, &catalog, at.clone())?,
            None => PhysicalConnection::standard(&catalog, at.clone())?,
        };
        BlockedBank::prepare_native(c, &catalog, directory.as_deref(), 0, &options, &ctx)
    };
    let start = std::time::Instant::now();
    let (bank, restored) = build()?;
    let first_seconds = start.elapsed().as_secs_f64();
    assert_eq!(bank.source_provenance(), BankSource::NativeAmf { restored });
    assert_eq!((bank.compiled_kernels(), bank.closed_subsystems()), (1, 1));
    let row = bank.evaluate_at(&at, &options, &ctx)?;
    assert_eq!(row.diagnostics.steps, 0);
    // The one-scale AMF can be much more accurate than its requested digits.
    // Keep the independent MPFR Euler-constant evaluation above that precision.
    let p = Precision {
        bits: row
            .working_bits
            .checked_add(64)
            .ok_or_else(|| Error::Limit("reference precision overflow".into()))?,
    };
    let gamma = p.parse(
        &rug::Float::with_val(p.bits, rug::float::Constant::Euler).to_string_radix(10, None),
        "0",
    )?;
    let denominator = rug::Integer::from(1) << (p.bits - 4);
    let rounding_bound = p
        .rational(&Rational::from(rug::Rational::from((1, denominator))))
        .re;
    let mut checks = Vec::new();
    for (w, reference) in [p.i(0), p.i(1), p.sub(&p.i(1), &gamma)]
        .into_iter()
        .enumerate()
    {
        let error = p.norm(&p.sub(&row.coefficients[w][0], &reference));
        let reference_error = if w == 2 {
            rounding_bound.clone()
        } else {
            p.real(0)
        };
        let allowance = row.errors[w][0].clone() + &reference_error;
        assert!(
            error <= allowance,
            "native massive tadpole coefficient epsilon^{} has error {error}, allowance {allowance}",
            w as i32 - 2
        );
        checks.push(serde_json::json!({"power":w as i32 - 2,
            "coefficient":[row.coefficients[w][0].re.to_string(),row.coefficients[w][0].im.to_string()],
            "absolute_difference":error.to_string(),"source_error":row.errors[w][0].to_string(),"reference_rounding_bound":reference_error.to_string()}));
    }
    if directory.is_some() {
        let start = std::time::Instant::now();
        let (reopened, hit) = build()?;
        let reload_seconds = start.elapsed().as_secs_f64();
        assert!(hit && reopened.preparation().kernel_cache_hit);
        assert_eq!(
            reopened.source_provenance(),
            BankSource::NativeAmf { restored: true }
        );
        let again = reopened.evaluate_at(&at, &options, &ctx)?;
        assert_eq!(again.coefficients, row.coefficients);
        assert_eq!(again.errors, row.errors);
        assert_eq!(again.transport_errors, row.transport_errors);
        eprintln!(
            "native blocked tadpole {}",
            serde_json::json!({"first_seconds":first_seconds,"first_boundary_restored":restored,
            "first_kernel_restored":bank.preparation().kernel_cache_hit,"second_prepare_seconds":reload_seconds,
            "second_boundary_restored":hit,"second_kernel_restored":reopened.preparation().kernel_cache_hit,
            "working_bits":row.working_bits,"reference_bits":p.bits,"verified_digits":row.verified_digits,"checks":checks})
        );
    }
    Ok(())
}
