use crate::{comparison::compare_detail, ray::Destination};
use pp_tth::{
    master_bank::{PreparedBank, PublishedBoundary},
    transport::MasterSolution,
    virtual_amplitude::VirtualProjection,
};
use serde_json::{Value, json};
use std::time::Instant;
use symbolica::prelude::{Complex, Rational, RealLike};
use symbolica_amflow::{FlowOptions, Precision, RunContext};

pub fn kernel(solution: &MasterSolution) -> Value {
    let d = &solution.diagnostics;
    json!({"scalar_verified_digits":solution.verified_digits,"return_bits":solution.working_bits,"working_bits":d.working_bits,"local_budget_digits":d.budget_digits,"series_order":d.series_order,"accepted_steps":d.steps,"rejected_steps":d.rejected_steps,"precision_escalations":d.precision_escalations,"budget_relaxations":d.budget_relaxations,"inherited_error":d.inherited_error,"truncation_error":d.truncation_error,"rounding_error":d.rounding_error,"integrated_norm":d.integrated_norm,"amplification":d.amplification})
}

fn scalar_change(a: &MasterSolution, b: &MasterSolution) -> Result<Vec<Value>, String> {
    let p = Precision::decimal(80).map_err(|e| e.to_string())?;
    if a.coefficients.len() != b.coefficients.len() {
        return Err("different diagnostic Laurent windows".into());
    }
    a.coefficients.iter().zip(&b.coefficients).enumerate().map(|(j,(x,y))|{
        if x.len()!=y.len(){return Err("different diagnostic scalar bases".into());}
        let mut max_abs=0.0_f64;let mut max_scaled=0.0_f64;let mut max_ratio=0.0_f64;
        for (k,(u,v)) in x.iter().zip(y).enumerate(){let delta=p.norm(&p.sub(u,v)).to_f64();let bound=a.errors[j][k].to_f64()+b.errors[j][k].to_f64();
            if !delta.is_finite()||bound<0.0||!bound.is_finite()||(bound==0.0&&delta>0.0){return Err("invalid diagnostic error at transported coefficient".into());}
            max_abs=max_abs.max(delta);max_scaled=max_scaled.max(delta/p.norm(u).to_f64().max(1.0));if bound>0.0 {max_ratio=max_ratio.max(delta/bound);}
        }
        Ok(json!({"power":j as i32-2,"columns":x.len(),"max_absolute_difference":max_abs,"max_scaled_difference":max_scaled,"max_difference_over_combined_error":max_ratio}))
    }).collect()
}

pub struct Validation<'a, 'w> {
    pub events: &'a [Destination],
    pub weights: &'a [(VirtualProjection<'w>, VirtualProjection<'w>)],
    pub baseline: &'a [(MasterSolution, MasterSolution)],
    pub madloop: &'a str,
    pub oracle: Option<&'a crate::ordered_scalar_bank::OrderedBank>,
    pub mu_squared: f64,
}
impl Validation<'_, '_> {
    fn trial(
        &self,
        bank: &PreparedBank,
        options: &FlowOptions,
        ctx: &RunContext,
        reports: &mut [Value],
        kind: &str,
        omitted: Option<usize>,
    ) -> Result<(), String> {
        for (i, dst) in self.events.iter().enumerate() {
            let z = &dst.parameter;
            let via = [vec![Complex::new(
                z / &Rational::from(2),
                z / &Rational::from(4),
            )]];
            let mut paths = Vec::new();
            for (label, waypoints, central) in [
                ("real", &[][..], &self.baseline[i].0),
                ("complex", &via[..], &self.baseline[i].1),
            ] {
                let t = Instant::now();
                let alternative = bank
                    .evaluate(std::slice::from_ref(z), waypoints, options, ctx)
                    .map_err(|e| format!("{kind} {}/{}: {e}", dst.name, label))?;
                let solve = t.elapsed().as_secs_f64();
                if kind == "fresh_precision"
                    && dst.parameter != Rational::from(0)
                    && alternative.diagnostics.working_bits <= central.diagnostics.working_bits
                {
                    return Err(format!(
                        "higher-precision diagnostic failed to raise actual working precision at {}/{}",
                        dst.name, label
                    ));
                }
                let scalars = scalar_change(central, &alternative)?;
                let independent = if kind == "fresh_precision"
                    && let Some(o) = self.oracle
                {
                    let controls = o.series(&dst.name, "gg", &bank.connection.masters)?;
                    let (summary, ok) = crate::control::compare_masters(
                        &bank.connection.masters,
                        &controls,
                        &alternative,
                    )?;
                    json!({"per_order":summary["per_order"],"within_combined_allowance":ok})
                } else {
                    Value::Null
                };
                let mut channels = Vec::new();
                for (c, (channel, w)) in [("qqbar", &self.weights[i].0), ("gg", &self.weights[i].1)]
                    .into_iter()
                    .enumerate()
                {
                    let v = w.assemble_shared(
                        &dst.at,
                        &bank.connection.masters,
                        &alternative,
                        "RustFlow independent transport diagnostic",
                        self.mu_squared,
                    )?;
                    let d = compare_detail(&v, channel, &dst.name, self.madloop)?;
                    let prior = reports[i]["channels"][c][format!("{label}_signed_helicities")]
                        .as_array()
                        .ok_or("missing central helicities")?;
                    if prior.len() != d.helicities.len() {
                        return Err("diagnostic helicity count differs".into());
                    }
                    let mut sum = [0.0_f64; 3];
                    let mut signed = [0.0_f64; 3];
                    for (a, b) in prior.iter().zip(&d.helicities) {
                        if a["helicity"] != b["helicity"] {
                            return Err("diagnostic helicity ordering differs".into());
                        }
                        let ra = a["residuals"]
                            .as_array()
                            .ok_or("missing baseline coefficients")?;
                        let rb = b["residuals"]
                            .as_array()
                            .ok_or("missing fresh coefficients")?;
                        let born = a["computed_born"]
                            .as_f64()
                            .ok_or("missing Born square")?
                            .max(v.born * 1e-12);
                        for (ac, bc) in ra.iter().zip(rb) {
                            if ac["scheme"] != bc["scheme"] || ac["epsilon"] != bc["epsilon"] {
                                return Err(
                                    "diagnostic amplitude coefficient ordering differs".into()
                                );
                            }
                            let j = (ac["epsilon"].as_i64().ok_or("missing epsilon")? + 2) as usize;
                            let diff = |k: usize| -> Result<f64, String> {
                                Ok(ac["computed"][k]
                                    .as_f64()
                                    .ok_or("missing central component")?
                                    - bc["computed"][k]
                                        .as_f64()
                                        .ok_or("missing fresh component")?)
                            };
                            let abs = diff(0)?.hypot(diff(1)?);
                            if a["helicity"].as_str() == Some("sum") {
                                sum[j] = sum[j].max(abs);
                            } else {
                                signed[j] = signed[j].max(abs / born);
                            }
                        }
                    }
                    channels.push(json!({"channel":channel,"central_to_trial_max_helicity_change_over_born":signed,"central_to_trial_max_spin_sum_absolute_change":sum,"trial_to_madloop":d.summary}));
                }
                paths.push(json!({"path":label,"stationary_source_lookup":dst.parameter==Rational::from(0),"transport_seconds":solve,"kernel":kernel(&alternative),"scalar_change_by_order":scalars,"independent_scalar_controls":independent,"channels":channels}));
            }
            let row = json!({"omitted_regulator_index":omitted,"paths":paths});
            if let Some(data) = reports[i][kind].as_array_mut() {
                data.push(row);
            } else {
                reports[i][kind] = json!([row]);
            }
        }
        Ok(())
    }
    pub fn run(
        &self,
        bank: &mut PreparedBank,
        source: &PublishedBoundary,
        options: &FlowOptions,
        ctx: &RunContext,
        reports: &mut [Value],
        mode: &str,
    ) -> Result<Value, String> {
        let t = Instant::now();
        let high = FlowOptions {
            guard_digits: options.guard_digits + 4,
            arithmetic_guard_digits: options.arithmetic_guard_digits + 45,
            ..options.clone()
        };
        if matches!(mode, "all" | "precision") {
            self.trial(
                bank,
                &high,
                &RunContext::default(),
                reports,
                "fresh_precision",
                None,
            )?;
        }
        let fresh_seconds = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let mut fits = 0;
        if matches!(mode, "all" | "fits") {
            fits = source.report["all_sample_count"]
                .as_u64()
                .ok_or("missing regulator count")? as usize;
            for omitted in 0..fits {
                let series = source
                    .leave_one_out_series(omitted)
                    .map_err(|e| e.to_string())?;
                bank.rebind_supplied(&source.point, &source.masters, series)
                    .map_err(|e| e.to_string())?;
                self.trial(
                    bank,
                    options,
                    ctx,
                    reports,
                    "coherent_leave_one_out",
                    Some(omitted),
                )?;
            }
        }
        Ok(
            json!({"mode":mode,"central_digits":options.digits,"central_guard_digits":options.guard_digits,"central_arithmetic_guard_digits":options.arithmetic_guard_digits,"fresh_digits":high.digits,"fresh_guard_digits":high.guard_digits,"fresh_arithmetic_guard_digits":high.arithmetic_guard_digits,"fresh_precision_seconds":fresh_seconds,"coherent_leave_one_out_source_vectors":fits,"coherent_fit_transport_and_comparison_seconds":t.elapsed().as_secs_f64()}),
        )
    }
}
