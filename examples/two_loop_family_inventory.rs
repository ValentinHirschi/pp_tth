//! Generate the labelled linear closed-light-flavour sector and native edge maps.
//! two_loop_family_inventory qqbar 1 /tmp/qqbar.json
use pp_tth::{
    families::{Channel, tt_h_model},
    two_loop::{
        inventory::{fermion_components, generate_flavours},
        routing::{Family, route_diagram},
    },
};
use serde_json::json;
use std::collections::BTreeMap;
use std::time::Instant;
fn main() -> Result<(), String> {
    let a = std::env::args().skip(1).collect::<Vec<_>>();
    if a.len() != 3 {
        return Err("usage: two_loop_family_inventory gg|qqbar N_ACTIVE OUTPUT.json".into());
    }
    let channel = match a[0].as_str() {
        "gg" => Channel::Gg,
        "qqbar" => Channel::Qqbar,
        _ => return Err("choose gg or qqbar".into()),
    };
    let nl = a[1].parse::<usize>().map_err(|e| e.to_string())?;
    let t = Instant::now();
    let result = generate_flavours(channel, tt_h_model()?, nl)?;
    if !result.report.completed {
        return Err("generation incomplete".into());
    }
    eprintln!(
        "{} {} active flavours, {} retained graphs, {:.2}s",
        a[0],
        nl,
        result.diagrams.len(),
        t.elapsed().as_secs_f64()
    );
    let mut traces = BTreeMap::new();
    let mut families = BTreeMap::<Family, usize>::new();
    let mut hist = BTreeMap::new();
    let mut routes = Vec::new();
    let mut pairs = BTreeMap::new();
    for g in &result.diagrams {
        let fermions = fermion_components(g)?;
        let light = fermions
            .iter()
            .filter(|c| c.external.is_empty() && c.pdg <= 5)
            .count();
        let heavy = fermions
            .iter()
            .filter(|c| c.external.is_empty() && c.pdg == 6)
            .count();
        *traces
            .entry(format!("light{light}_top{heavy}"))
            .or_insert(0usize) += 1;
        if light != 1 {
            continue;
        }
        let route = route_diagram(g)?;
        *hist
            .entry(format!(
                "{}_rank{}",
                route.family.propagators.len(),
                route.rank
            ))
            .or_insert(0usize) += 1;
        pairs
            .entry((route.family.propagators.len(), route.rank))
            .or_insert_with(std::collections::BTreeSet::new)
            .insert(route.family.clone());
        *families.entry(route.family.clone()).or_default() += 1;
        routes.push(route);
    }
    let distinct = pairs
        .into_iter()
        .map(|((n, r), sets)| (format!("{n}_rank{r}"), sets.len()))
        .collect::<BTreeMap<_, _>>();
    let doc = json!({"channel":a[0],"active_light_flavours":nl,"trace_multiplicities":traces,"generation":result.report,"linear_graph_count":routes.len(),"family_count":families.len(),"graphs_by_denominators_rank":hist,"families_by_denominators_rank":distinct,"routes":routes});
    std::fs::write(&a[2], serde_json::to_vec(&doc).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    Ok(())
}
