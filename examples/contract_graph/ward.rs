#[allow(dead_code)]
#[path = "../support/ordered_scalar_bank.rs"]
mod ordered_scalar_bank;
use super::*;
use feynkit_model::Model;
use ordered_scalar_bank::OrderedBank;
use std::collections::BTreeMap;
use std::path::Path;
use std::sync::Arc;
use symbolica::domains::float::RealLike;
pub(super) fn check(
    p: &PhaseSpacePoint,
    model: Arc<Model>,
    table_path: Option<&str>,
    scalar_event: Option<&str>,
) -> Result<(), String> {
    let channel = Channel::Gg;
    let graphs = generate_diagrams(channel, 1, model.clone())?;
    let families = graphs
        .diagrams
        .iter()
        .map(|g| route_diagram(g).map(|r| r.family))
        .collect::<Result<Vec<_>, _>>()?;
    let catalog = SectorCatalog::from_families(families);
    let table = table_path.map(PointReductionTable::open).transpose()?;
    let mut projections = Vec::new();
    for _ in 0..2 {
        let bank = MasterProjection::new(&catalog, &p, 4)?;
        projections.push(match &table {
            Some(t) => bank.with_table(t, MissingTableRows::ExactReduction)?,
            None => bank,
        });
    }
    let start = Instant::now();
    for g in &graphs.diagrams {
        let projector = DiagramProjector::new(g, channel)?;
        for (leg, bank) in projections.iter_mut().enumerate() {
            bank.add(&projector.gluon_ward(&p, leg)?)?;
        }
    }
    let unit = PhaseSpacePoint::new(
        p.momenta().map(|v| v.map(|y| y / p.top_mass())),
        1.,
        p.higgs_mass() / p.top_mass(),
    )
    .map_err(|e| e.to_string())?;
    let tree = generate_diagrams(channel, 0, model)?;
    let waves = ExternalStates::from_point(channel, &unit)?;
    let physical_states = [waves.beam1, waves.beam2, waves.top_bar, waves.antitop];
    let mut ward_states = [physical_states; 2];
    for (leg, states) in ward_states.iter_mut().enumerate() {
        let q = unit.momenta()[leg];
        states[leg] = [q.map(|x| C64::new(x / q[0], 0.)); 2];
    }
    let mut insertion = [[[C64::default(); 3]; 16]; 2];
    let mut check_insertion = [[C64::default(); 3]; 16];
    for g in &tree.diagrams {
        let native = GraphContraction::new(g, channel, 4)?;
        for (states, output) in std::iter::once((&physical_states, &mut check_insertion))
            .chain(ward_states.iter().zip(&mut insertion))
        {
            let dm = native.tree_mass_insertion_with_states(&unit, states)?;
            for (h, row) in dm.iter().enumerate() {
                for (c, v) in row.iter().enumerate() {
                    output[h][c] += C64::new(-v.im, v.re);
                }
            }
        }
    }
    let born = GgBorn::from_point(&unit)?;
    let mut insertion_check = 0_f64;
    for (h, refrow) in born.helicities.iter().enumerate() {
        for (c, v) in refrow.internal_mass_insertion.iter().enumerate() {
            insertion_check =
                insertion_check.max(norm(check_insertion[h][c] - *v) / (1. + norm(*v)));
        }
    }
    let tolerance = 1e-9;
    let mut passed = insertion_check < tolerance;
    let scalar_measured = scalar_event
        .map(|tag| {
            OrderedBank::load(Path::new("benchmarks/oracle"))?.series(
                tag,
                "gg",
                &projections[0].masters,
            )
        })
        .transpose()?;
    let largest_born = born
        .helicities
        .iter()
        .flat_map(|h| h.amplitudes)
        .map(norm)
        .fold(0., f64::max);
    for (leg, bank) in projections.iter().enumerate() {
        let mut rows = Vec::new();
        let mut worst = 0_f64;
        let mut max_abs = 0_f64;
        let mut checked = 0;
        let mut by_power = BTreeMap::<i32, [f64; 2]>::new();
        let mut largest_corrected = 0_f64;
        let mut largest_corrected_scaled = 0_f64;
        let mut largest_bare_non_tadpole = 0_f64;
        for m in 0..bank.masters.len() {
            let mut residual = 0_f64;
            let mut scaled = 0_f64;
            let mut corrected_residual = 0_f64;
            let mut corrected_scaled = 0_f64;
            let tadpole = bank.masters[m].masses == [pp_tth::families::Mass::Top];
            for power in bank.first_weight_power().unwrap_or(0)..=4 {
                if let (Some(w), Some(terms)) = (bank.row(power, m), bank.weight_term_sum(power, m))
                {
                    // The raw unit tadpole is Γ(1+ε)/(ε(1−ε)). Dividing the
                    // on-shell mass counterterm by it gives CF(1−ε)(3−2ε)/(1−2ε)
                    // in the same stripped native convention as the bare graph weights.
                    let coefficient = if tadpole {
                        (4. / 3.)
                            * match power {
                                ..0 => 0.,
                                0 => 3.,
                                1 => 1.,
                                n => 2_f64.powi(n),
                            }
                    } else {
                        0.
                    };
                    for ((z, t), dm) in w
                        .iter()
                        .flatten()
                        .zip(terms.iter().flatten())
                        .zip(insertion[leg].iter().flatten())
                    {
                        let ct = *dm * coefficient;
                        let corrected = norm(*z + ct);
                        let bin = by_power.entry(power).or_default();
                        bin[0] = bin[0].max(corrected);
                        bin[1] = bin[1].max(corrected / (1. + norm(ct) + t));
                        corrected_residual = corrected_residual.max(corrected);
                        corrected_scaled = corrected_scaled.max(corrected / (1. + norm(ct) + t));
                        residual = residual.max(norm(*z));
                        scaled = scaled.max(norm(*z) / (1. + t));
                        checked += 1;
                    }
                }
            }
            largest_corrected = largest_corrected.max(corrected_residual);
            largest_corrected_scaled = largest_corrected_scaled.max(corrected_scaled);
            if !tadpole {
                largest_bare_non_tadpole = largest_bare_non_tadpole.max(residual);
            }
            worst = worst.max(scaled);
            max_abs = max_abs.max(residual);
            rows.push(json!({"column":m,"lines":bank.masters[m].masses.len(),"largest_absolute":residual,"largest_over_one_plus_term_sum":scaled,"with_mass_counterterm":corrected_residual,"with_mass_counterterm_scaled":corrected_scaled}));
        }
        let mut integrated = Vec::new();
        if let Some(masters) = &scalar_measured {
            let mut coefficients = Vec::new();
            let mut errors = Vec::new();
            for (m, measured) in masters.iter().enumerate() {
                let last = bank.first_power_for_master(m).map_or(0, |x| (-x).max(0));
                coefficients.push(
                    (-2..=last)
                        .map(|q| {
                            measured.coefficients.get(&q).cloned().ok_or_else(|| {
                                format!("missing independent scalar {m} epsilon^{q}")
                            })
                        })
                        .collect::<Result<Vec<_>, _>>()?,
                );
                errors.push(
                    (-2..=last)
                        .map(|q| {
                            measured.comparison_errors.get(&q).cloned().ok_or_else(|| {
                                format!("missing independent scalar error {m} epsilon^{q}")
                            })
                        })
                        .collect::<Result<Vec<_>, _>>()?,
                );
            }
            let raw = bank.project_values(&bank.masters, &coefficients, &errors, -2, -3, 0)?;
            let tad = bank
                .masters
                .iter()
                .position(|s| s.masses == [pp_tth::families::Mass::Top])
                .ok_or("missing top tadpole")?;
            let mut corrected_series = vec![[[C64::default(); 3]; 16]; 4];
            for power in -3_i32..=0 {
                let j = (power + 3) as usize;
                let mut ct_factor = C64::default();
                for (k, c) in [3., 1., 4.].into_iter().enumerate() {
                    let sq = power - k as i32;
                    if sq >= -2 {
                        let z = &masters[tad].coefficients[&sq];
                        ct_factor += C64::new(z.re.to_f64(), z.im.to_f64()) * ((4. / 3.) * c);
                    }
                }
                let mut max_raw = 0_f64;
                let mut max_corrected = 0_f64;
                let mut max_over_terms = 0_f64;
                for h in 0..16 {
                    for c in 0..3 {
                        let ct = insertion[leg][h][c] * ct_factor;
                        let v = raw.coefficients[j][h][c];
                        let z = v + ct;
                        corrected_series[j][h][c] = z;
                        max_raw = max_raw.max(norm(v));
                        max_corrected = max_corrected.max(norm(z));
                        max_over_terms = max_over_terms
                            .max(norm(z) / (1. + raw.absolute_term_sum[j][h][c] + norm(ct)));
                    }
                }
                let mut exp = 1.;
                let mut physical = [[C64::default(); 3]; 16];
                for n in 0..=j {
                    if n > 0 {
                        exp *= 0.5772156649015329 / n as f64;
                    }
                    for h in 0..16 {
                        for c in 0..3 {
                            physical[h][c] += corrected_series[j - n][h][c] * exp;
                        }
                    }
                }
                let phys = physical.into_iter().flatten().map(norm).fold(0., f64::max);
                integrated.push(json!({"power":power,"bare_max":max_raw,"with_mass_counterterm_max":max_corrected,"max_over_one_plus_scalar_term_sum":max_over_terms,"MSbar_at_mu_mt_before_common_loop_factor_over_max_transverse_Born":phys/largest_born,"passes_1e_minus_9_of_Born":phys/largest_born<tolerance}));
            }
        }
        passed &= largest_corrected_scaled < tolerance;
        println!(
            "{}",
            json!({"channel":channel,"longitudinal_beam":leg,"diagrams":bank.graphs,"masters":bank.masters.len(),"complex_coefficients":checked,
                    "elapsed_seconds_both_beams":start.elapsed().as_secs_f64(),"numerator_accuracy":bank.numerator_accuracy(1e-10)?,
                    "integrated_scalar_event":scalar_event,"integrated_ward":integrated,"corrected_by_weight_power_absolute_and_scaled":by_power,"modular_targets":bank.table_target_count(),"exact_targets":bank.exact_target_count(),"relative_tolerance":tolerance,"passes_after_mass_counterterm":largest_corrected_scaled<tolerance && insertion_check<tolerance,"mass_insertion_physical_helicity_comparison":insertion_check,"max_non_tadpole_bare":largest_bare_non_tadpole,"max_after_mass_counterterm":largest_corrected,"max_scaled_after_mass_counterterm":largest_corrected_scaled,"max_coefficient":max_abs,"max_over_one_plus_term_sum":worst,"columns":rows})
        );
    }

    if passed {
        Ok(())
    } else {
        Err("one-loop gluon Ward cancellation exceeds the declared tolerance".into())
    }
}
