//! Reconstruct the inclusive native gg CDR external-spin correction.
use pp_tth::{
    amplitude::gg_cdr_commutator_interference,
    calculator::published_anchor,
    contraction::{EvanescentColour, EvanescentProjector},
    families::{Channel, route_diagram},
    master_bank::PublishedBoundary,
    two_loop_ir::full_gluon::{evanescent::EvanescentProcess, full_gluon_poles_from_amplitude},
    virtual_amplitude::VirtualProcess,
};
use serde_json::json;
use std::{error::Error, path::PathBuf, time::Instant};
#[path = "cdr_hard/batches.rs"]
mod batches;
#[path = "cdr_hard/dotted.rs"]
mod dotted;
#[allow(dead_code)]
#[path = "support/full_comparison.rs"]
mod full_comparison;
#[path = "cdr_hard/massive_finite.rs"]
mod massive_finite;
#[allow(dead_code)]
#[path = "support/ordered_scalar_bank.rs"]
mod ordered_scalar_bank;
#[path = "cdr_hard/transported.rs"]
mod transported;

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args().skip(1);
    let dir = PathBuf::from(args.next().ok_or(
        "usage: cdr_hard <ancillary-directory> <light|closed-higgs|full|labels|range|counterterms> [labels or offsets]; cdr_hard <ordered-scalar-solution.json> <transported|transported-mirror> <event>",
    )?);
    let mode = args
        .next()
        .ok_or("an explicit graph selection is required")?;
    if mode == "dotted-samples" {
        let authors = PathBuf::from(
            args.next()
                .ok_or("dotted-samples needs the directory containing the authors' calc.wl")?,
        );
        return dotted::run(&dir, &authors);
    }
    if matches!(mode.as_str(), "transported" | "transported-mirror") {
        return transported::run(
            &dir,
            &args
                .next()
                .ok_or("transported requires a Chen or Wang point label")?,
            mode == "transported-mirror",
        );
    }
    if mode == "massive-finite" {
        return massive_finite::run(args.next().as_deref().unwrap_or("all"));
    }
    if mode == "batches" {
        return batches::run(&dir, args.map(PathBuf::from).collect());
    }
    let start = Instant::now();
    let p = published_anchor()?;
    let mu2 = p.top_mass().powi(2);
    if mode == "counterterms" {
        let value = pp_tth::two_loop_ir::full_gluon::evanescent::external_counterterms(&p, mu2)?;
        println!("{}", serde_json::to_string_pretty(&value)?);
        return Ok(());
    }
    let proc = EvanescentProcess::new()?;
    if mode == "audit" {
        let projector = EvanescentProjector::new(&p, EvanescentColour::All)?;
        let mut rows = Vec::new();
        for name in args {
            let graph = proc
                .diagrams()
                .iter()
                .find(|g| g.name() == name)
                .ok_or("unknown graph")?;
            let (fit, check) = projector.audited_graph(graph)?;
            let route = pp_tth::families::route_diagram(graph)?;
            rows.push(json!({"graph":name,"rank":fit.check.rank,"relative_to_colour_terms":fit.check.largest_scaled_error,"absolute":check,"routed":route}));
        }
        println!("{}", serde_json::to_string_pretty(&rows)?);
        return Ok(());
    }
    if mode == "ninth" {
        let projector = EvanescentProjector::new(&p, EvanescentColour::All)?;
        let mut measured = Vec::new();
        for name in args {
            let g = proc
                .diagrams()
                .iter()
                .find(|g| g.name() == name)
                .ok_or("unknown labelled gg graph")?;
            let fit = projector.graph(g)?;
            let error = projector.ninth_dimension_check(g, &fit)?;
            if !error.is_finite() || error > 1e-7 {
                return Err(format!("failed independent D_s=9 holdout for {name}: {error}").into());
            }
            measured
                .push(json!({"graph":name,"rank":fit.check.rank,"D9_max_relative_error":error}));
        }
        if measured.is_empty() {
            return Err("the ninth-dimension holdout needs a graph label".into());
        }
        println!(
            "{}",
            serde_json::to_string_pretty(
                &json!({"held_out":measured,"seconds":start.elapsed().as_secs_f64()})
            )?
        );
        return Ok(());
    }
    let source =
        "Buccioni et al. independently measured 82 raw scalar masters at their ancillary point";
    if mode == "full" {
        let weights = proc.project(&p)?;
        let process = VirtualProcess::new(Channel::Gg)?;
        let hv_weights = process.project_at(&p, 1)?;
        let needed = weights
            .highest_master_power()
            .max(hv_weights.highest_master_power_needed());
        let bank = PublishedBoundary::load(&dir, weights.master_order(), needed)?;
        let hv =
            hv_weights.assemble_supplied(&bank.point, &bank.masters, &bank.ordered, source, mu2)?;
        let hard = weights.hard_supplied(&bank.point, &bank.masters, &bank.ordered, source, &hv)?;
        let poles = full_gluon_poles_from_amplitude(&p, &hv, Some(hard.cdr_hard_epsilon_one))?;
        println!(
            "{}",
            serde_json::to_string_pretty(
                &json!({"hard":hard,"cdr":poles.cdr_spin_sum,"hv":poles.hv_spin_sum,"seconds":start.elapsed().as_secs_f64()})
            )?
        );
        return Ok(());
    }
    let mut names = Vec::new();
    let mut colour = EvanescentColour::All;
    match mode.as_str() {
        "labels" => names.extend(args),
        "range" => {
            let first: usize = args.next().ok_or("missing first graph index")?.parse()?;
            let end: usize = args
                .next()
                .ok_or("missing exclusive last graph index")?
                .parse()?;
            let graphs = proc
                .diagrams()
                .get(first..end)
                .ok_or("invalid gg diagram range")?;
            names.extend(graphs.iter().map(|g| g.name().to_owned()));
        }
        "light" => {
            for g in proc.diagrams() {
                let route = route_diagram(g)?;
                if route
                    .edges
                    .iter()
                    .filter(|e| e.slot.is_some())
                    .all(|e| e.pdg.abs() == 1)
                {
                    names.push(route.name);
                }
            }
        }
        "closed-higgs" => {
            for g in proc.diagrams() {
                let route = route_diagram(g)?;
                if pp_tth::two_loop::closed_higgs_three_gluon::classify_parent(&route)?.is_some() {
                    names.push(route.name);
                }
            }
            colour = EvanescentColour::AntisymmetricOctet;
        }
        _ => return Err("unknown graph selection".into()),
    }
    let weights = proc.project_subset(&p, &names, colour)?;
    let bank =
        PublishedBoundary::load(&dir, weights.master_order(), weights.highest_master_power())?;
    let bare = weights.bare_supplied(&bank.point, &bank.masters, &bank.ordered, source, mu2)?;
    let expected = (mode == "light")
        .then(|| gg_cdr_commutator_interference(&p).map(|row| row[1] * (-1. / 3.)))
        .transpose()?;
    println!(
        "{}",
        serde_json::to_string_pretty(
            &json!({"labels":names,"point":p.invariants(),"top_mass":p.top_mass(),"higgs_mass":p.higgs_mass(),"bare":bare,"independent_light_1":expected,"seconds":start.elapsed().as_secs_f64()})
        )?
    );
    if let Some(finite) = expected {
        let born = pp_tth::amplitude::GgBorn::from_point(&p)?.spin_colour_sum;
        for (i, z) in bare.signed.iter().enumerate() {
            let delta = if i == 3 { *z - finite } else { *z };
            if delta.re.hypot(delta.im) > 1e-7 * born + 5. * bare.scalar_abs_error[i] {
                return Err(format!(
                    "the native light-loop CDR correction failed its independent ε^{} control",
                    bare.epsilon_powers[i]
                )
                .into());
            }
        }
    }
    Ok(())
}
