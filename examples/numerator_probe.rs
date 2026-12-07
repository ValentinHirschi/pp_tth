//! Exact one-loop numerator projection on a physical rational ttH phase-space point.
use pp_tth::families::{Channel, generate_diagrams, route_diagram, tt_h_model};
use pp_tth::numerator::{LoopNumerator, ProjectionFrame};
use serde_json::json;
use std::time::Instant;
use symbolica::atom::{AtomCore, AtomView};
#[path = "numerator_probe/physical.rs"]
mod physical;
#[path = "numerator_probe/validation.rs"]
mod validation;

fn main() -> Result<(), String> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    for arg in &args {
        if ![
            "--all",
            "--qqbar",
            "--gg",
            "--support-only",
            "--targets",
            "--weights",
            "--check-contract",
            "--check-contract-all",
        ]
        .contains(&arg.as_str())
        {
            return Err(format!("unknown numerator_probe option {arg}"));
        }
    }
    let all = args.iter().any(|a| a == "--all");
    let support_only = args.iter().any(|a| a == "--support-only");
    let model = tt_h_model()?;
    for channel in [Channel::Qqbar, Channel::Gg] {
        if args.iter().any(|a| a == "--gg") && channel != Channel::Gg
            || args.iter().any(|a| a == "--qqbar") && channel != Channel::Qqbar
        {
            continue;
        }
        let result = generate_diagrams(channel, 1, model.clone())?;
        for diagram in &result.diagrams {
            let r = route_diagram(diagram)?;
            let cycle: Vec<_> = r.edges.iter().filter(|e| e.slot.is_some()).collect();
            let selected = match channel {
                Channel::Qqbar => cycle.len() == 2 && cycle.iter().all(|e| e.pdg.abs() == 1),
                Channel::Gg => r.name == "D099",
            };
            if all || selected {
                let start = Instant::now();
                let n = LoopNumerator::from_diagram(diagram)?;
                let frame =
                    ProjectionFrame::for_integrals(&n.route.family, validation::invariants())?;
                let weights = n.targets(&frame)?;
                let projection_s = start.elapsed().as_secs_f64();
                let checks = if selected && !support_only {
                    if channel == Channel::Qqbar {
                        validation::bubble_trace(&n, &frame)?;
                    }
                    let hv = ProjectionFrame::new(&n.route.family, validation::invariants())?;
                    vec![
                        validation::verify(&n, &hv, 5)?,
                        validation::verify(&n, &hv, 6)?,
                    ]
                } else {
                    Vec::new()
                };
                if args.iter().any(|a| a == "--targets") {
                    println!(
                        "{}",
                        json!({"channel":channel,"graph":r.name,"id":r.id,"target_powers":weights.terms.keys().collect::<Vec<_>>()})
                    );
                    continue;
                }
                let mut nodes = 0usize;
                let mut arithmetic = [0usize; 3];
                for atom in weights.terms.values() {
                    atom.visitor(&mut |node| {
                        nodes += 1;
                        match node {
                            AtomView::Add(a) => arithmetic[0] += a.iter().count() - 1,
                            AtomView::Mul(m) => arithmetic[1] += m.iter().count() - 1,
                            AtomView::Pow(_) => arithmetic[2] += 1,
                            _ => (),
                        }
                        true
                    });
                }
                let powers: Vec<_> = weights.terms.keys().collect();
                let scaled = powers.iter().filter(|p| weights.has_scale(p)).count();
                let mut report = json!({"channel":channel,"graph":r.name,"id":r.id,"rank":n.rank(),"external_rank":frame.external_rank(),"loop_monomials":n.components.len(),"raw_scalar_targets":weights.terms.len(),"non_scaleless_targets":scaled,"weight_expression_nodes":nodes,"unoptimized_add_mul_pow":arithmetic,"projection_seconds":projection_s,"checked_monomials_D5_D6":checks,"target_powers":powers});
                if args.iter().any(|a| a == "--weights") {
                    report["common_factor"] = json!(weights.common_factor.to_canonical_string());
                    report["coefficients"] = json!(
                        weights
                            .terms
                            .values()
                            .map(|a| a.to_canonical_string())
                            .collect::<Vec<_>>()
                    );
                    report["coordinate_basis"] =
                        json!(weights.coordinates.map(|c| format!("{c:?}")));
                }
                if r.name == "D099"
                    && channel == Channel::Gg
                    && args
                        .iter()
                        .any(|a| a == "--check-contract" || a == "--check-contract-all")
                {
                    report["fixed_helicity_comparison"] = physical::pentagon(
                        diagram,
                        &weights,
                        args.iter().any(|a| a == "--check-contract-all"),
                    )?;
                }
                println!("{report}");
            }
        }
    }
    Ok(())
}
