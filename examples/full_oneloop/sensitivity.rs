use pp_tth::{master_bank::BankPoint, virtual_amplitude::VirtualProjection};
use serde_json::{Value, json};
use symbolica::domains::float::RealLike;
use symbolica_amflow::{LaurentExpansion, Precision};

/// Evaluate the linear bare interference for a perturbation in one measured
/// scalar coefficient. The full physical comparison uses the unmodified bank.
/// Linear sensitivity has no counterterm contribution because the Born process
/// and the counterterms are independent of the supplied scalar data.
pub fn finite_contributions(
    weights: &VirtualProjection<'_>,
    at: &BankPoint,
    measured: &[LaurentExpansion],
    mu_squared: f64,
) -> Result<Vec<Value>, String> {
    let prec = Precision::decimal(50).map_err(|e| e.to_string())?;
    let mut pulse = measured.to_vec();
    for row in &mut pulse {
        for z in row.coefficients.values_mut() {
            *z = prec.zero();
        }
        for e in row.comparison_errors.values_mut() {
            *e = prec.real(0);
        }
    }
    let mut contributions = Vec::new();
    for (column, order) in weights.required_master_orders().into_iter().enumerate() {
        for epsilon in 1..=order.unwrap_or(0) {
            let z = measured[column].coefficients.get(&epsilon).ok_or_else(|| {
                format!("missing measured positive coefficient in {column} at {epsilon}")
            })?;
            let err = &measured[column].comparison_errors[&epsilon];
            pulse[column].coefficients.insert(epsilon, z.clone());
            pulse[column].comparison_errors.insert(epsilon, err.clone());
            let result = weights.assemble_supplied(
                at,
                weights.master_order(),
                &pulse,
                "Linear response to a single measured positive scalar coefficient",
                mu_squared,
            )?;
            let finite = result
                .epsilon_powers
                .iter()
                .position(|e| *e == 0)
                .ok_or("finite sensitivity requires epsilon^0")?;
            let mut max_absolute = 0_f64;
            let mut max_scaled = 0_f64;
            let mut amplitude = 0_f64;
            let mut signed = Vec::with_capacity(result.helicities.len());
            for row in &result.helicities {
                let x = row.bare_interference[finite];
                let magnitude = x.re.hypot(x.im);
                signed.push(json!({"helicities":row.helicities,"value":[x.re,x.im]}));
                max_absolute = max_absolute.max(magnitude);
                max_scaled = max_scaled.max(magnitude / row.born.max(1e-12 * result.born));
                for z in &row.bare_amplitudes[finite] {
                    amplitude = amplitude.max(z.re.hypot(z.im));
                }
            }
            let sum = result.bare_interference[finite];
            contributions.push(json!({"column":column,"lines":weights.master_order()[column].masses.len(),"epsilon":epsilon,"measured":[z.re.to_f64(),z.im.to_f64()],"max_colour_amplitude":amplitude,"max_helicity_absolute":max_absolute,"max_helicity_over_born":max_scaled,"spin_sum":[sum.re,sum.im],"spin_sum_propagated_scalar_error":result.master_abs_error[finite],"signed_helicity_contributions":signed}));
            pulse[column].coefficients.insert(epsilon, prec.zero());
            pulse[column]
                .comparison_errors
                .insert(epsilon, prec.real(0));
        }
    }
    Ok(contributions)
}
