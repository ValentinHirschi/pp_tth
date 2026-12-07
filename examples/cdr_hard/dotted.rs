use pp_tth::{master_bank::PublishedBoundary, ordered_solution::OrderedPhysicalSolution};
use serde_json::json;
use std::{error::Error, path::Path};
use symbolica::prelude::Rational;

/// Feed an ordinary physical Laurent solution to the independently published
/// 82-column dotted tensors, at paired nonzero regulator values. The authors'
/// tensor program can use the resulting JSON with no fresh integration.
pub fn run(source: &Path, authors: &Path) -> Result<(), Box<dyn Error>> {
    let bank = OrderedPhysicalSolution::load(source)?;
    if bank.last_power < 2 {
        return Err(
            "the one-loop epsilon¹ check requires master coefficients through epsilon²".into(),
        );
    }
    let eps: Vec<_> = [-4, -3, -2, -1, 1, 2, 3, 4]
        .into_iter()
        .map(|n| Rational::from((n, 10_000)))
        .collect();
    let values = PublishedBoundary::dotted_samples(authors, &bank, &eps)?;
    let mut coordinates = bank.point.coordinates.to_vec();
    let s34 = bank.point.higgs_mass_squared.clone() + Rational::from(4)
        - coordinates.iter().fold(Rational::from(0), |sum, k| sum + k);
    coordinates.extend([s34, Rational::from(1)]);
    let samples = values
        .into_iter()
        .map(|row| {
            row.into_iter()
                .map(|z| [z.re.to_string(), z.im.to_string()])
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let output = json!({"source":"ordinary physical scalar Laurent coefficients, converted by exact finite-regulator dimension-D dotted IBP; mt²=1",
        "event":bank.event,"kinematic_keys":["s12","s13","s14","s23","s24","s34","mt2"],
        "kinematic_values":coordinates.iter().map(ToString::to_string).collect::<Vec<_>>(),
        "regulators":eps.iter().map(ToString::to_string).collect::<Vec<_>>(),"working_bits":bank.working_bits,
        "first_scalar_power":bank.first_power,"last_scalar_power":bank.last_power,"samples":samples});
    println!("{}", serde_json::to_string(&output)?);
    Ok(())
}
