use super::*;
use feynkit_graph::FeynmanDiagram;
use feynkit_model::Model;
use pp_tth::contraction::{TwoLoopGraphInfo, TwoLoopNumerator};
use pp_tth::two_loop::inventory::{FullGrouping, generate_full_gg, generate_one_light};
use std::{path::Path, sync::Arc};

pub(super) fn run(
    channel: Channel,
    model: Arc<Model>,
    p: &PhaseSpacePoint,
    selection: &str,
    budget: usize,
    no_closed_quark: bool,
) -> Result<(), String> {
    let t = Instant::now();
    let (diagrams, explicit) = if Path::new(selection).is_file() {
        let dot = std::fs::read_to_string(selection).map_err(|e| e.to_string())?;
        (
            vec![FeynmanDiagram::from_dot(model, &dot).map_err(|e| e.to_string())?],
            true,
        )
    } else if no_closed_quark {
        (
            generate_full_gg(model, 1, FullGrouping::Labelled)?.diagrams,
            false,
        )
    } else {
        (generate_one_light(channel, model)?.diagrams, false)
    };
    let mut pool = Vec::new();
    for (i, g) in diagrams.iter().enumerate() {
        let info = TwoLoopGraphInfo::from_diagram(g)?;
        let flavour_selected = if no_closed_quark {
            info.closed_quark_flavours.is_empty()
        } else {
            info.closed_quark_flavours.len() == 1
                && (1..=5).contains(&info.closed_quark_flavours[0])
        };
        if info.loop_directions.len() >= 3 && flavour_selected {
            let quark_props = info
                .edges
                .iter()
                .filter(|e| (1..=6).contains(&e.pdg.abs()) && e.loops != [0, 0])
                .count();
            pool.push((i, info, quark_props));
        }
    }
    let elapsed = t.elapsed().as_secs_f64();
    if let Some(dir) = std::env::var_os("PP_TTH_TWO_LOOP_DOTS") {
        use std::io::Write;
        let dir = Path::new(&dir);
        std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
        let parent = dir.parent().unwrap_or(dir);
        let tag = if no_closed_quark {
            "gg-no-closed-quark"
        } else if channel == Channel::Gg {
            "gg"
        } else {
            "qq"
        };
        let mut writer = std::io::BufWriter::new(
            std::fs::File::create(parent.join(format!("two-loop-{tag}-inventory.jsonl")))
                .map_err(|e| e.to_string())?,
        );
        for (_, v, _) in &pool {
            writeln!(
                writer,
                "{}",
                json!({"channel":channel,"graph":v,"generation_seconds":elapsed})
            )
            .map_err(|e| e.to_string())?;
        }
        writer.flush().map_err(|e| e.to_string())?;
    }
    let index = |five: bool| -> Result<usize, String> {
        pool.iter()
            .filter(|(_, v, _)| !five || (v.external_attachments == 5 && v.internal_bridges == 0))
            .min_by_key(|(_, v, quarks)| {
                if five {
                    (0, usize::MAX - v.loop_denominators, *quarks, 0, &v.id)
                } else {
                    let gluons = v
                        .edges
                        .iter()
                        .filter(|e| e.loops != [0, 0] && e.pdg == 21)
                        .count();
                    let gauge_kite =
                        v.loop_denominators == 5 && v.loop_propagators == 5 && gluons == 5;
                    let light_kite = v.loop_denominators == 5
                        && v.loop_propagators == 5
                        && v.closed_quark_edges.len() == 1
                        && v.closed_quark_edges[0].len() == 4
                        && gluons == 1;
                    (
                        usize::from(if no_closed_quark {
                            !gauge_kite
                        } else {
                            !light_kite
                        }),
                        v.loop_denominators,
                        v.external_attachments,
                        *quarks,
                        &v.id,
                    )
                }
            })
            .map(|(i, _, _)| *i)
            .ok_or_else(|| {
                format!(
                    "no native coupled graph for {} selection",
                    if five { "five-point" } else { "short" }
                )
            })
    };
    let selected = if explicit {
        vec![0]
    } else {
        match selection {
            "both" => vec![index(false)?, index(true)?],
            "short" => vec![index(false)?],
            "five-point" | "five-point-slice" => vec![index(true)?],
            "inventory" => {
                for (_, v, _) in &pool {
                    println!(
                        "{}",
                        json!({"channel":channel,"graph":v,"generation_seconds":elapsed})
                    );
                }
                return Ok(());
            }
            name => vec![
                pool.iter()
                    .find(|(_, v, _)| v.name == name || v.id == name)
                    .map(|(i, _, _)| *i)
                    .ok_or_else(|| {
                        format!("unknown coupled native graph in this flavour selection {name}")
                    })?,
            ],
        }
    };
    for i in selected {
        let g = &diagrams[i];
        let graph = TwoLoopGraphInfo::from_diagram(g)?;
        eprintln!(
            "native {:?} {} {} has {} loop denominators, {} external attachments",
            channel, graph.name, graph.id, graph.loop_denominators, graph.external_attachments
        );
        if let Some(dir) = std::env::var_os("PP_TTH_TWO_LOOP_DOTS") {
            std::fs::create_dir_all(&dir).map_err(|e| e.to_string())?;
            std::fs::write(
                Path::new(&dir).join(format!("{}.dot", graph.id)),
                g.to_dot().map_err(|e| e.to_string())?,
            )
            .map_err(|e| e.to_string())?;
        }
        if graph.external_attachments == 5
            && (selection == "five-point" || selection == "both" || selection == "five-point-slice")
        {
            let cartesian = [0.31, -0.62, 0.17, 0.73, -0.82, 0.19, -0.11, 0.48];
            let n = TwoLoopNumerator::at_cartesian(g, channel, p, cartesian, budget)?;
            println!(
                "{}",
                json!({"stage":"fixed_cartesian_transverse_polynomial","point":point_identity(p),"model_fingerprint":g.model().structure_fingerprint().to_string(),"channel":channel,"native_graph":n.graph,"cartesian":cartesian,"training_dimensions":[6,7,8],"held_out_spin_dimension":9,"coefficient_monomials":n.coefficients.len(),"check":n.check})
            );
            if n.check.max_scaled_error > 1e-9
                || n.check.max_rotation_error > 1e-9
                || n.check.max_independent_colour_error > 1e-9
                || n.check.max_coherent_spin_error > 1e-9
            {
                return Err("transverse-slice numerator failed its held-out checks".into());
            }
            if selection == "five-point-slice" {
                continue;
            }
        }
        let n = TwoLoopNumerator::from_diagram(g, channel, p, budget)?;
        if let Some(dir) = std::env::var_os("PP_TTH_TWO_LOOP_WEIGHTS") {
            use std::io::Write;
            std::fs::create_dir_all(&dir).map_err(|e| e.to_string())?;
            let path = Path::new(&dir).join(format!("{}.jsonl", graph.id));
            let mut f =
                std::io::BufWriter::new(std::fs::File::create(path).map_err(|e| e.to_string())?);
            for (powers, w) in &n.coefficients {
                writeln!(f, "{}", json!({"powers":powers,"epsilon_coefficients":w}))
                    .map_err(|e| e.to_string())?;
            }
            f.flush().map_err(|e| e.to_string())?;
        }
        println!(
            "{}",
            json!({"stage":"cartesian_and_transverse_polynomial","point":point_identity(p),"model_fingerprint":g.model().structure_fingerprint().to_string(),"channel":channel,"native_graph":n.graph,"generation_seconds":elapsed,"generated_graphs":diagrams.len(),"coupled_graphs_in_flavour_selection":pool.len(),"closed_quark_selection":if no_closed_quark{"zero"}else{"one light"},"training_dimensions":[6,7,8],"held_out_spin_dimension":9,"coefficient_monomials":n.coefficients.len(),"check":n.check})
        );
        if n.check.max_scaled_error > 1e-9
            || n.check.max_rotation_error > 1e-9
            || n.check.max_independent_colour_error > 1e-9
            || n.check.max_coherent_spin_error > 1e-9
        {
            return Err("two-loop loop-momentum, transverse rotation or external colour holdout exceeded the 1e-9 scaled tolerance".into());
        }
    }
    Ok(())
}
