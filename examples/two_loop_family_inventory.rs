//! Generate the labelled linear closed-light-flavour sector and native edge maps.
//! two_loop_family_inventory qqbar 1 /tmp/qqbar.json
use pp_tth::{
    families::{Channel, tt_h_model},
    two_loop::{
        inventory::{FullGrouping, fermion_components, generate_flavours, generate_full_gg},
        routing::{Family, route_diagram},
    },
};
use serde_json::json;
use std::collections::BTreeMap;
use std::time::Instant;
fn main() -> Result<(), String> {
    let a = std::env::args().skip(1).collect::<Vec<_>>();
    if !(3..=4).contains(&a.len()) {
        return Err("usage: two_loop_family_inventory gg|qqbar N_ACTIVE OUTPUT.json [full-labelled|full-symmetrized|full-grouped]".into());
    }
    let channel = match a[0].as_str() {
        "gg" => Channel::Gg,
        "qqbar" => Channel::Qqbar,
        _ => return Err("choose gg or qqbar".into()),
    };
    let nl = a[1].parse::<usize>().map_err(|e| e.to_string())?;
    let t = Instant::now();
    let mode = a.get(3).map(String::as_str).unwrap_or("linear");
    let model = tt_h_model()?;
    let result = match (channel, mode) {
        (_, "linear") => generate_flavours(channel, model, nl),
        (Channel::Gg, "full-labelled") => generate_full_gg(model, nl, FullGrouping::Labelled),
        (Channel::Gg, "full-symmetrized") => {
            generate_full_gg(model, nl, FullGrouping::ExternalSymmetry)
        }
        (Channel::Gg, "full-grouped") => generate_full_gg(model, nl, FullGrouping::ScalarGrouping),
        _ => return Err("full-census modes apply to the gg channel".into()),
    }?;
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
    let mut by_ghosts = BTreeMap::new();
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
        if mode == "linear" && light != 1 {
            continue;
        }
        let route = route_diagram(g)?;
        *by_ghosts
            .entry(format!(
                "light{light}_top{heavy}_ghost{}",
                route.ghosts.len()
            ))
            .or_insert(0usize) += 1;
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
    let linear: usize = traces
        .iter()
        .filter(|(k, _)| k.starts_with("light1_"))
        .map(|(_, v)| v)
        .sum();
    let doc = json!({"channel":a[0],"selection":mode,"active_light_flavours":nl,"trace_multiplicities":traces,"quark_and_ghost_traces":by_ghosts,"generation":result.report,"linear_graph_count":linear,"selected_count":routes.len(),"group_source_count":result.groups.iter().map(|g|g.members.len()).sum::<usize>(),"family_count":families.len(),"graphs_by_denominators_rank":hist,"families_by_denominators_rank":distinct,"routes":routes});
    std::fs::write(&a[2], serde_json::to_vec(&doc).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())?;
    Ok(())
}
