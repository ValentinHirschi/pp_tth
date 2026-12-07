//! Rational maps of multiscale IBP coefficients from prime-field numerical reductions.
pub mod box_connection;
mod curvature;
pub use curvature::{
    check_connection_curvature, check_connection_curvature_exact,
    check_connection_curvature_modular,
};
const VERIFICATION_SEED: u64 = 0x8dce2f00b473;
mod fit;
mod polynomial;
mod sampling;
mod sparse;
use fit::{Basis, train};
pub use polynomial::Factor;
use polynomial::Fraction;
use rustred::algebra::reconstruct::reconstruction_primes;
use sampling::{Count, Oracle, discover, discover_axes, random_points, to_elements};
use serde_json::{Value, json};
use sparse::discover_support;
use std::collections::HashSet;
use std::time::Instant;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};

/// Both fits start with identical slice-degree information. The second fit also
/// knows the candidate factors that divide the reconstructed slice denominators.
pub fn compare(
    variables: &[&str],
    labels: &[&str],
    factors: &[Factor],
    oracle: impl Fn(u64, &[u64]) -> Result<Vec<u64>, String>,
) -> Result<(Value, Value), String> {
    compare_verified(
        variables,
        labels,
        factors,
        &oracle,
        &oracle,
        "same IBP algorithm at independent primes and multivariate coordinates",
    )
}

/// Supply an independently implemented reduction for held-out probes. The verifier
/// is never called for degree discovery, coefficient fitting or lifting.
pub fn compare_verified(
    variables: &[&str],
    labels: &[&str],
    factors: &[Factor],
    oracle: impl Fn(u64, &[u64]) -> Result<Vec<u64>, String>,
    verifier: impl Fn(u64, &[u64]) -> Result<Vec<u64>, String>,
    verifier_description: &str,
) -> Result<(Value, Value), String> {
    let unique = |v: &[&str]| {
        !v.is_empty()
            && v.iter().all(|x| !x.is_empty())
            && v.iter().copied().collect::<HashSet<_>>().len() == v.len()
    };
    if !unique(variables) || !unique(labels) {
        return Err("variables and labels must be nonempty and unique".into());
    }
    let dims = variables.len();
    let mut names = HashSet::new();
    for f in factors {
        if !names.insert(&f.name)
            || f.polynomial.keys().any(|p| p.len() != dims)
            || !f.polynomial.keys().any(|p| p.iter().any(|i| *i > 0))
        {
            return Err(format!(
                "malformed or duplicate denominator factor {}",
                f.name
            ));
        }
    }
    let budget = |name: &str, default: usize| -> Result<usize, String> {
        match std::env::var(name) {
            Err(std::env::VarError::NotPresent) => Ok(default),
            Ok(v) => v
                .parse::<usize>()
                .ok()
                .filter(|x| *x > 0)
                .ok_or_else(|| format!("{name} must be a positive integer")),
            Err(e) => Err(e.to_string()),
        }
    };
    let matrix_cap = budget("PP_TTH_DENSE_UNKNOWNS", 1300)?;
    let sparse_cap = budget("PP_TTH_SPARSE_CANDIDATES", 100_000)?;
    let sequence_cap = budget("PP_TTH_SPARSE_SAMPLES", 8192)?;
    let lift_budget = budget("PP_TTH_LIFT_PRIMES", 32)?;
    if !(2..=4096).contains(&lift_budget) {
        return Err("PP_TTH_LIFT_PRIMES must be between 2 and 4096".into());
    }
    let extra = lift_budget.saturating_sub(8);
    // Reserve 12..24 for validation, variable-degree and sparse-support
    // discovery. 48..50 are reserved for the modular connection curvature.
    let tail = extra.saturating_sub(24);
    let primes = reconstruction_primes(50 + tail);
    let training_primes: Vec<_> = primes[4..4 + lift_budget.min(8)]
        .iter()
        .chain(&primes[24..24 + extra.min(24)])
        .chain(&primes[50..50 + tail])
        .copied()
        .collect();
    let discovery_start = Instant::now();
    let (degrees, slices) = discover(
        &oracle,
        dims,
        labels.len(),
        factors,
        &primes[..4],
        0x3dab8d7a7dec,
    )?;
    let discovery_wall = discovery_start.elapsed().as_secs_f64();
    let bases = |guided| {
        degrees
            .iter()
            .map(|d| Basis::from_degrees(dims, d, factors, guided, matrix_cap, None))
            .collect::<Result<Vec<_>, _>>()
    };
    let (blind, blind_metrics) = match bases(false) {
        Ok(b) => {
            let (m, r) = train(&oracle, dims, labels, &b, &training_primes, 0xd90c3aa59)?;
            (Some(m), r)
        }
        Err(error) => (None, json!({"skipped":error})),
    };
    let mut axis_runs = Vec::new();
    let mut axis_bounds = Value::Null;
    let mut sparse_runs = Vec::new();
    let mut sparse_wall = 0.0;
    let mut coordinate_limit = Value::Null;
    let axis_start = Instant::now();
    let guided_bases = match bases(true) {
        Ok(b) => b,
        Err(_) => {
            let (num, den, runs) =
                discover_axes(&oracle, dims, &degrees, factors, &primes[16..20])?;
            axis_runs = runs;
            axis_bounds = json!({"numerator":num,"residual_denominator":den});
            let bounded = degrees
                .iter()
                .enumerate()
                .map(|(i, d)| {
                    Basis::from_degrees(
                        dims,
                        d,
                        factors,
                        true,
                        matrix_cap,
                        Some((&num[i], &den[i])),
                    )
                    .map_err(|e| {
                        format!(
                            "{}: total degrees {}/{}, coordinate bounds {:?}/{:?}, {e}",
                            labels[i], d.numerator, d.remaining_denominator, num[i], den[i]
                        )
                    })
                })
                .collect::<Result<Vec<_>, _>>();
            match bounded {
                Ok(b) => b,
                Err(reason) => {
                    coordinate_limit = json!(reason);
                    let sparse_start = Instant::now();
                    let (support, runs) = discover_support(
                        &oracle,
                        dims,
                        &degrees,
                        factors,
                        &num,
                        &primes[20..24],
                        sparse_cap,
                        sequence_cap,
                    ).map_err(|e|{
                        let sparse=serde_json::from_str::<Value>(&e).unwrap_or_else(|_|json!({"reason":e}));
                        json!({"schema":"pp-tth-sparse-attempt-v1","variables":variables,"labels":labels,"degree_profiles":degrees,
                            "dense_unknown_limit":matrix_cap,"coordinate_dense_rejection":coordinate_limit,
                            "sparse_candidate_limit":sparse_cap,"sequence_limit":sequence_cap,
                            "affine_line_probes":slices,"coordinate_line_probes":axis_runs,"sparse_support":sparse,
                            "elapsed_discovery_seconds":discovery_start.elapsed().as_secs_f64()}).to_string()
                    })?;
                    sparse_wall = sparse_start.elapsed().as_secs_f64();
                    sparse_runs = runs;
                    degrees.iter().zip(support).enumerate().map(|(i,(d,m))|{
                        if d.remaining_denominator==0 {Basis::with_support(dims,d,factors,m)}
                        else{Basis::from_degrees(dims,d,factors,true,matrix_cap,Some((&num[i],&den[i]))).map_err(|err|format!("{} has unmatched residual denominator and an oversized rational fit: {err}",labels[i]))}
                    }).collect::<Result<Vec<_>,_>>()?
                }
            }
        }
    };
    let axis_wall = axis_start.elapsed().as_secs_f64() - sparse_wall;
    let (map, guided_metrics) = train(
        &oracle,
        dims,
        labels,
        &guided_bases,
        &training_primes,
        0xd90c3aa59,
    )?;
    if blind.as_ref().is_some_and(|m| m != &map) {
        return Err("exact dense and denominator-guided maps disagree".into());
    }
    let verification_start = Instant::now();
    let validation = validate(
        &verifier,
        dims,
        labels,
        &map,
        &primes[12..16],
        VERIFICATION_SEED,
    )?;
    let validation_wall = verification_start.elapsed().as_secs_f64();
    let selected: Vec<_> = labels
        .iter()
        .zip(&degrees)
        .map(|(label, d)| json!({"label":label,"shape":d}))
        .collect();
    let coefficients: Vec<_> = labels
        .iter()
        .zip(&map)
        .map(|(name, fraction)| fraction.json(name, dims))
        .collect();
    let hypotheses: Vec<_> = factors.iter().map(|f| &f.name).collect();
    let phase_attempts = |data: &Value| {
        data["prime_runs"].as_array().map(|runs| {
            runs.iter()
                .map(|r| r["samples"]["attempted"].as_u64().unwrap())
                .sum::<u64>()
        })
    };
    let validation_calls = validation
        .iter()
        .map(|r| r["samples"]["attempted"].as_u64().unwrap())
        .sum::<u64>();
    let common_calls = slices.iter().map(|c| c.attempted as u64).sum::<u64>() + validation_calls;
    let axis_calls = axis_runs
        .iter()
        .map(|r| r["samples"]["attempted"].as_u64().unwrap())
        .sum::<u64>();
    let sparse_calls = sparse_runs
        .iter()
        .map(|r| r["samples"]["attempted"].as_u64().unwrap())
        .sum::<u64>();
    let dense_calls = phase_attempts(&blind_metrics);
    let guided_calls =
        phase_attempts(&guided_metrics).expect("completed guided training has prime runs");
    Ok((
        json!({"schema":"pp-tth-rational-map-v1","variables":variables,"coefficients":coefficients}),
        json!({"schema":"pp-tth-reconstruction-benchmark-v1","variables":variables,"denominator_hypotheses":hypotheses,"shapes":selected,
             "shared_discovery":{"prime_runs":slices,"wall_seconds":discovery_wall},
             "additional_guided_axis_discovery":{"prime_runs":axis_runs,"bounds":axis_bounds,"wall_seconds":axis_wall},
             "guided_sparse_numerator_support":{"prime_runs":sparse_runs,"wall_seconds":sparse_wall,"coordinate_dense_limit":coordinate_limit},
             "dense_total_degree":blind_metrics,"denominator_guided":guided_metrics,
             "exact_dense_guided_agreement":blind.is_some(),
             "limits":{"dense_independent_unknowns":matrix_cap,"training_prime_budget":training_primes.len(),"sparse_candidate_monomials_per_output":sparse_cap,"sparse_sequence_budget_per_prime":sequence_cap},
             "shared_off_slice_validation":{"verifier":verifier_description,"prime_runs":validation,"wall_seconds":validation_wall},
             "attempted_oracle_calls":{"standalone_dense":dense_calls.map(|v|v+common_calls),"standalone_guided":guided_calls+common_calls+axis_calls+sparse_calls,
                 "comparison_actual_including_repeated_training_inputs":dense_calls.unwrap_or(0)+guided_calls+common_calls+axis_calls+sparse_calls},
             "counting":"One accepted probe returns all output coefficients; prime_runs refer to actual calls. Dense and guided training use identical point streams for comparison. Discovery and final validation each run once for both methods."}),
    ))
}

fn validate(
    oracle: &Oracle<'_>,
    dims: usize,
    labels: &[&str],
    map: &[Fraction],
    primes: &[u64],
    seed: u64,
) -> Result<Vec<Value>, String> {
    let mut diagnostics = Vec::new();
    let mut successful = 0;
    for (i, &prime) in primes.iter().enumerate() {
        let field = Zp64::new(prime);
        let mut count = Count::new(prime, seed.wrapping_add(i as u64));
        let mut verified = 0;
        let mut undefined = 0;
        for point in random_points(dims, 24, prime, count.seed) {
            let Some(values) = count.sample(oracle, &point, labels.len())? else {
                continue;
            };
            let coord = to_elements(&field, &point);
            let Some(fitted) = map
                .iter()
                .map(|f| f.image(&field, &coord))
                .collect::<Option<Vec<_>>>()
            else {
                undefined += 1;
                continue;
            };
            for ((label, &actual), prediction) in labels.iter().zip(&values).zip(fitted) {
                let prediction = field.from_element(&prediction);
                if prediction != actual {
                    return Err(format!(
                        "held-out mismatch for {label} at p={prime}, point={point:?}: reconstructed {prediction}, oracle {actual}"
                    ));
                }
            }
            verified += 1;
            if verified == 8 {
                break;
            }
        }
        diagnostics.push(
            json!({"samples":count,"verified":verified,"fitted_denominator_undefined":undefined}),
        );
        if verified == 8 {
            successful += 1;
        }
        if successful == 2 {
            return Ok(diagnostics);
        }
    }
    Err(format!(
        "could not validate eight nonsingular samples on two unused primes: {}",
        json!(diagnostics)
    ))
}

#[cfg(test)]
mod tests;

/// Measure actual line degrees and combinatorial fit sizes without allocating
/// the potentially enormous dense matrices of an all-sector survey.
pub fn degree_survey(
    variables: &[&str],
    labels: &[&str],
    factors: &[Factor],
    oracle: impl Fn(u64, &[u64]) -> Result<Vec<u64>, String>,
) -> Result<(Value, Value), String> {
    let start = Instant::now();
    let dims = variables.len();
    let p = reconstruction_primes(20);
    let (shapes, lines) = discover(
        &oracle,
        dims,
        labels.len(),
        factors,
        &p[..4],
        0x3dab8d7a7dec,
    )?;
    let (numerators, denominators, axes) =
        discover_axes(&oracle, dims, &shapes, factors, &p[16..20])?;
    fn count(total: usize, bounds: &[usize]) -> Result<u64, String> {
        let mut counts = vec![0u64; total + 1];
        counts[0] = 1;
        for &bound in bounds {
            let mut next = vec![0u64; total + 1];
            for (i, &n) in counts.iter().enumerate() {
                for j in 0..=bound.min(total - i) {
                    next[i + j] = next[i + j]
                        .checked_add(n)
                        .ok_or("support census overflow")?;
                }
            }
            counts = next;
        }
        counts.into_iter().try_fold(0u64, |s, v| {
            s.checked_add(v).ok_or("support census overflow".into())
        })
    }
    let rows=labels.iter().enumerate().map(|(i,&label)|{
        let d=&shapes[i];
        let num=count(d.numerator,&vec![d.numerator;dims])?;
        let den=count(d.denominator,&vec![d.denominator;dims])?;
        let rden=count(d.remaining_denominator,&vec![d.remaining_denominator;dims])?;
        Ok(json!({"label":label,"degree":d,"coordinate_numerator_degrees":numerators[i],"coordinate_residual_denominator_degrees":denominators[i],
            "dense_unknowns":num+den-1,"denominator_guided_unknowns":num+rden-1,
            "coordinate_guided_unknowns":count(d.numerator,&numerators[i])?+count(d.remaining_denominator,&denominators[i])?-1}))
    }).collect::<Result<Vec<_>,String>>()?;
    let total: u64 = lines.iter().map(|r| r.attempted as u64).sum::<u64>()
        + axes
            .iter()
            .map(|r| r["samples"]["attempted"].as_u64().unwrap())
            .sum::<u64>();
    Ok((
        json!({"schema":"pp-tth-degree-survey-v1","variables":variables,"denominator_hypotheses":factors.iter().map(|f|&f.name).collect::<Vec<_>>(),"profiles":rows}),
        json!({"schema":"pp-tth-degree-survey-benchmark-v1","affine_line_probes":lines,"coordinate_line_probes":axes,"attempted_oracle_calls":total,"discovery_wall_seconds":start.elapsed().as_secs_f64()}),
    ))
}
