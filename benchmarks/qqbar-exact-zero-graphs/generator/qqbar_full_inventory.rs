//! Full q qbar census: ordinary two-loop q qbar -> t tbar H graphs at fixed labels with N_ACTIVE light
//! flavours, WITHOUT the closed-fermion-loop filter of generate_flavours, so pure gauge/ghost, single-heavy,
//! double-heavy, linear- and quadratic-light graphs are all emitted with native routes.
//! usage: qqbar_full_inventory N_ACTIVE OUT.json
use pp_tth::{
    families::tt_h_model,
    two_loop::{
        inventory::{fermion_components, generate_full_qqbar, ghost_components},
        routing::route_diagram,
    },
};
use serde_json::json;
use std::{collections::BTreeMap, time::Instant};

fn main() -> Result<(), String> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() != 2 {
        return Err("usage: qqbar_full_inventory N_ACTIVE OUT.json".into());
    }
    let nl: usize = a[0].parse().map_err(|e: std::num::ParseIntError| e.to_string())?;
    let t = Instant::now();
    let model = tt_h_model()?;
    let result = generate_full_qqbar(model, nl)?;
    if !result.report.completed {
        return Err("generation incomplete".into());
    }
    let mut counts = BTreeMap::<String, usize>::new();
    let mut routes = Vec::new();
    for g in &result.diagrams {
        let f = fermion_components(g)?;
        let light = f.iter().filter(|c| c.external.is_empty() && c.pdg <= 5).count();
        let heavy = f.iter().filter(|c| c.external.is_empty() && c.pdg == 6).count();
        let ghosts = ghost_components(g)?.len();
        let key = format!("light{light}_top{heavy}_ghost{ghosts}");
        *counts.entry(key.clone()).or_default() += 1;
        let r = route_diagram(g)?;
        let ins = r.external_insertions();
        let mut v = serde_json::to_value(&r).map_err(|e| e.to_string())?;
        v["trace_class"] = json!(key);
        v["external_insertions"] = serde_json::to_value(&ins).map_err(|e| e.to_string())?;
        v["proven_scaleless"] = json!(r.family.proven_scaleless());
        routes.push(v);
    }
    let doc = json!({"channel": "qqbar", "active_light_flavours": nl, "selection": "full (no closed-loop filter)",
        "generated": result.diagrams.len(), "trace_counts": counts,
        "generation": serde_json::to_value(&result.report).map_err(|e| e.to_string())?,
        "routes": routes, "seconds": t.elapsed().as_secs_f64()});
    std::fs::write(&a[1], serde_json::to_vec(&doc).map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
    eprintln!("{} generated in {:.1}s: {:?}", result.diagrams.len(), t.elapsed().as_secs_f64(), counts);
    Ok(())
}
