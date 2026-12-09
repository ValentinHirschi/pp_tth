//! Directed two-loop ttH graphs with two closed top traces, at five light flavours.
//! `double_heavy_qqbar_census OUT.json` selects quark annihilation. Add `--gg`
//! for the unrestricted labelled gg generator. Both emit only the selected routes.
use pp_tth::{
    families::{Channel, tt_h_model},
    two_loop::{
        inventory::{FullGrouping, fermion_components, generate_flavours, generate_full_gg, ghost_components},
        routing::route_diagram,
    },
};
use serde_json::json;
use std::{collections::BTreeMap, time::Instant};

fn main() -> Result<(), String> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let (path, gluons) = match args.as_slice() {
        [path] => (path, false),
        [path, flag] if flag == "--gg" => (path, true),
        _ => return Err("usage: double_heavy_qqbar_census OUT.json [--gg]".into()),
    };
    let start = Instant::now();
    let model = tt_h_model()?;
    let result = if gluons {
        generate_full_gg(model, 5, FullGrouping::Labelled)?
    } else {
        generate_flavours(Channel::Qqbar, model, 5)?
    };
    if !result.report.completed {
        return Err("generation incomplete".into());
    }
    let mut counts = BTreeMap::<String, usize>::new();
    let mut routes = Vec::new();
    for graph in &result.diagrams {
        let fermions = fermion_components(graph)?;
        let light = fermions
            .iter()
            .filter(|f| f.external.is_empty() && f.pdg <= 5)
            .count();
        let heavy = fermions
            .iter()
            .filter(|f| f.external.is_empty() && f.pdg == 6)
            .count();
        let ghosts = ghost_components(graph)?.len();
        let key = if gluons {
            format!("light{light}_top{heavy}_ghost{ghosts}")
        } else {
            format!("light{light}_top{heavy}")
        };
        *counts.entry(key).or_default() += 1;
        if (light, heavy, ghosts) == (0, 2, 0) {
            let route = route_diagram(graph)?;
            if !route.external_insertions().is_empty() {
                return Err(format!(
                    "two-heavy selection includes external insertion {}",
                    route.name
                ));
            }
            routes.push(route);
        }
    }
    if routes.len() != if gluons { 44 } else { 6 } {
        return Err(format!("unexpected number of two-heavy routes: {}", routes.len()));
    }
    let mut doc = json!({
        "channel": if gluons {"gg"} else {"qqbar"}, "active_light_flavours": 5,
        "generated": result.diagrams.len(), "closed_trace_counts": counts,
        "selection": if gluons {"full-labelled"} else {"light0_top2"},
        "routes": routes, "seconds": start.elapsed().as_secs_f64()
    });
    if gluons {
        doc["generation"] = serde_json::to_value(&result.report).map_err(|e| e.to_string())?;
    }
    std::fs::write(path, serde_json::to_vec_pretty(&doc).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    eprintln!(
        "{} generated, {} double-heavy directed graphs",
        result.diagrams.len(),
        routes.len()
    );
    Ok(())
}
