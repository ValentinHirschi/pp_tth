//! Combine disjoint native CDR projections when the shared solver is used
//! in short time slices. Require the complete native diagram catalogue.
use pp_tth::{
    amplitude::C64,
    calculator::published_anchor,
    families::Channel,
    master_bank::PublishedBoundary,
    two_loop_ir::full_gluon::{
        evanescent::{EvanescentProcess, external_counterterms},
        full_gluon_poles_from_amplitude,
    },
    virtual_amplitude::VirtualProcess,
};
use serde_json::{Value, json};
use std::{
    collections::BTreeSet,
    error::Error,
    fs::File,
    io::BufReader,
    path::{Path, PathBuf},
    time::Instant,
};

pub fn run(directory: &Path, files: Vec<PathBuf>) -> Result<(), Box<dyn Error>> {
    let start = Instant::now();
    let p = published_anchor()?;
    let catalogue = EvanescentProcess::new()?;
    let expected = catalogue
        .diagrams()
        .iter()
        .map(|g| g.name().to_owned())
        .collect::<BTreeSet<_>>();
    let mut seen = BTreeSet::new();
    let mut sums: [[rug::Float; 2]; 4] =
        std::array::from_fn(|_| std::array::from_fn(|_| rug::Float::with_val(128, 0)));
    let mut error = [0.; 4];
    let mut sensitivity = [0.; 4];
    let mut roundoff = [0.; 4];
    let mut elapsed = 0.;
    let mut holdout = 0_f64;
    let mut held_out_points = 0usize;
    for path in &files {
        let report: Value = serde_json::from_reader(BufReader::new(File::open(path)?))?;
        let b = &report["bare"];
        let labels: Vec<String> = serde_json::from_value(report["labels"].clone())?;
        if report["point"] != serde_json::to_value(p.invariants())?
            || report["top_mass"] != p.top_mass()
            || report["higgs_mass"] != p.higgs_mass()
            || b["colour"] != "All"
            || b["graphs"].as_u64() != Some(labels.len() as u64)
            || b["mu_squared"] != p.top_mass().powi(2)
            || labels.is_empty()
            || b["master_count"] != 82
            || b["epsilon_powers"] != json!([-2, -1, 0, 1])
        {
            return Err(format!("mismatched native graph batch {}", path.display()).into());
        }
        for l in labels {
            if !expected.contains(&l) || !seen.insert(l.clone()) {
                return Err(format!("duplicate or foreign graph {l}").into());
            }
        }
        let v: [C64; 4] = serde_json::from_value(b["signed"].clone())?;
        let bound: [f64; 4] = serde_json::from_value(b["scalar_abs_error"].clone())?;
        let fitted: [f64; 4] = serde_json::from_value(b["numerator_roundoff_sensitivity"].clone())?;
        let rnd: [f64; 4] = serde_json::from_value(b["projection_roundoff_estimate"].clone())?;
        for i in 0..4 {
            sums[i][0] += &rug::Float::with_val(128, v[i].re);
            sums[i][1] += &rug::Float::with_val(128, v[i].im);
            error[i] += bound[i];
            sensitivity[i] += fitted[i];
            roundoff[i] += rnd[i];
        }
        holdout = holdout.max(
            b["numerator_accuracy"]["worst_target_residual"]
                .as_f64()
                .ok_or("missing holdout")?,
        );
        held_out_points += b["numerator_accuracy"]["held_out_sites"]
            .as_u64()
            .ok_or("missing holdout count")? as usize;
        elapsed += report["seconds"]
            .as_f64()
            .ok_or("missing evaluation time")?;
    }
    if seen != expected {
        return Err(format!(
            "incomplete native diagram catalogue: {} of {}",
            seen.len(),
            expected.len()
        )
        .into());
    }
    let bare = sums.map(|[r, i]| C64::new(r.to_f64(), i.to_f64()));
    let mu2 = p.top_mass().powi(2);
    let uv_ir = external_counterterms(&p, mu2)?;
    let delta: [C64; 4] =
        std::array::from_fn(|i| bare[i] + uv_ir.ultraviolet_shift[i] - uv_ir.minimal_ir_shift[i]);
    let process = VirtualProcess::new(Channel::Gg)?;
    let w = process.project_at(&p, 1)?;
    let bank =
        PublishedBoundary::load(directory, w.master_order(), w.highest_master_power_needed())?;
    let hv = w.assemble_supplied(
        &bank.point,
        &bank.masters,
        &bank.ordered,
        "Buccioni 82 scalar masters",
        mu2,
    )?;
    let j = hv
        .epsilon_powers
        .iter()
        .position(|p| *p == 1)
        .ok_or("missing physical hard ε^1")?;
    let hv1 = hv.hard_interference[j] * (16. * std::f64::consts::PI.powi(2));
    let cdr = hv1 + delta[3];
    let poles = full_gluon_poles_from_amplitude(&p, &hv, Some(cdr))?;
    println!(
        "{}",
        serde_json::to_string_pretty(
            &json!({"graph_count":seen.len(),"batches":files.len(),"bare":bare,
        "counterterms":uv_ir,"hard_difference":delta,"hv_hard_epsilon_one":hv1,"cdr_hard_epsilon_one":cdr,"hv":poles.hv_spin_sum,"cdr":poles.cdr_spin_sum,
        "scalar_abs_error_conservative_across_batches":error,"projection_roundoff_estimate":roundoff,"numerator_roundoff_sensitivity":sensitivity,
        "worst_numerator_holdout":holdout,"held_out_sites":held_out_points,"batch_seconds":elapsed,"final_seconds":start.elapsed().as_secs_f64()})
        )?
    );
    Ok(())
}
