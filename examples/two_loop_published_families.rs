//! Bind every graph in a labelled two-loop inventory to the published planar
//! families when an exact integer change of loop variables exists. Input is
//! JSONL with the channel and native TwoLoopGraphInfo in each row.
use pp_tth::{
    contraction::TwoLoopGraphInfo,
    families::Channel,
    two_loop::published_families::{PaperFamily, PublishedMatch, graph_propagators},
};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::File,
    io::{BufRead, BufReader},
    time::Instant,
};

#[derive(Deserialize)]
struct Input {
    channel: Channel,
    graph: TwoLoopGraphInfo,
}

#[derive(Default, Serialize)]
struct Coverage {
    graphs: usize,
    with_embedding: usize,
    with_embedding_by_distinct_lines: BTreeMap<usize, usize>,
    supplied_by_distinct_lines: BTreeMap<usize, usize>,
    by_parent: BTreeMap<String, usize>,
    by_parent_and_sector_mask: BTreeMap<String, BTreeMap<usize, usize>>,
    proper_pinches_to_published_top_sector: BTreeMap<String, Vec<Value>>,
    witnesses: BTreeMap<String, Value>,
    first_unmatched_by_distinct_lines: BTreeMap<usize, String>,
}

fn verify(g: &TwoLoopGraphInfo, mapping: &PublishedMatch) -> Result<(), String> {
    let lines = mapping.family.propagators();
    let edges = g
        .edges
        .iter()
        .filter(|e| !e.external && e.loops != [0, 0])
        .map(|e| (e.edge, e))
        .collect::<BTreeMap<_, _>>();
    if mapping.edges.len() != edges.len() || mapping.powers.iter().sum::<usize>() != edges.len() {
        return Err(format!(
            "incorrect propagator multiplicity on graph {}",
            g.id
        ));
    }
    for bound in &mapping.edges {
        let e = edges
            .get(&bound.edge)
            .ok_or("missing native edge in embedding")?;
        let [a, b] = e.loops;
        let [p, q, t, u] = e.shift;
        let published = lines[bound.rho - 1];
        let expected = published
            .coeff
            .map(|v| i32::from(bound.sign) * i32::from(v));
        if mapping.to_paper_momentum([a, b, p, q, t, u]) != expected
            || (published.mass == pp_tth::families::Mass::Zero) != e.massless
        {
            return Err(format!(
                "incorrect signed line or mass on {} edge {}",
                g.id, e.edge
            ));
        }
    }
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let paths = std::env::args().skip(1).collect::<Vec<_>>();
    if paths.is_empty() {
        return Err("usage: two_loop_published_families INVENTORY.jsonl [...]".into());
    }
    let start = Instant::now();
    let mut seen = BTreeSet::new();
    let mut coverage: BTreeMap<String, Coverage> = BTreeMap::new();
    let mut excluded = 0;
    for path in &paths {
        let mut count = 0;
        for record in BufReader::new(File::open(path)?).lines() {
            let Input { channel, graph } = serde_json::from_str(&record?)?;
            let channel = match channel {
                Channel::Gg => "gg",
                Channel::Qqbar => "qqbar",
            };
            if !seen.insert((channel, graph.id.clone())) {
                return Err(format!("duplicate {} graph {}", channel, graph.id).into());
            }
            count += 1;
            let light = graph
                .closed_quark_flavours
                .iter()
                .filter(|x| (1..=5).contains(&x.abs()))
                .count();
            let heavy = graph
                .closed_quark_flavours
                .iter()
                .filter(|x| x.abs() == 6)
                .count();
            if light != 1 {
                excluded += 1;
                continue;
            }
            let multiplicity = match heavy {
                0 => "one_light",
                1 => "one_light_one_top",
                _ => return Err("too many closed top loops".into()),
            };
            let summary = coverage
                .entry(format!("{channel}_{multiplicity}"))
                .or_default();
            let n = graph.loop_denominators;
            summary.graphs += 1;
            *summary.supplied_by_distinct_lines.entry(n).or_default() += 1;
            let mut matched = false;
            let native_edges = graph_propagators(&graph)?;
            for family in PaperFamily::ALL {
                if n > family.physical_lines() {
                    if let Some(pinch) = family.proper_pinch(&native_edges) {
                        summary
                            .proper_pinches_to_published_top_sector
                            .entry(family.ancillary_name().into())
                            .or_default()
                            .push(json!({"graph":graph.name,"id":graph.id,"pinch":pinch}));
                    }
                    continue;
                }
                let Some(mapping) = family.match_lines(&native_edges) else {
                    continue;
                };
                verify(&graph, &mapping)?;
                matched = true;
                let name = family.ancillary_name().to_owned();
                *summary.by_parent.entry(name.clone()).or_default() += 1;
                let mask: usize = mapping
                    .powers
                    .iter()
                    .enumerate()
                    .map(|(i, &p)| usize::from(p != 0) << i)
                    .sum();
                *summary
                    .by_parent_and_sector_mask
                    .entry(name.clone())
                    .or_default()
                    .entry(mask)
                    .or_default() += 1;
                summary
                    .witnesses
                    .entry(format!("{name}_{n}_lines"))
                    .or_insert_with(
                        || json!({"graph":graph.name,"id":graph.id,"embedding":mapping}),
                    );
            }
            if matched {
                summary.with_embedding += 1;
                *summary
                    .with_embedding_by_distinct_lines
                    .entry(n)
                    .or_default() += 1;
            } else {
                summary
                    .first_unmatched_by_distinct_lines
                    .entry(n)
                    .or_insert_with(|| format!("{} ({})", graph.name, graph.id));
            }
        }
        if count == 0 {
            return Err(format!("empty inventory {path}").into());
        }
    }
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "reference":"Febres Cordero et al., arXiv:2312.08131v2, propagators in Sec. 3",
            "inputs":paths,"rows":seen.len(),"excluded_light_multiplicities":excluded,
            "scope":"All loop-dependent edges of each supplied graph, fixed external labels, one unimodular affine shift. Direct embeddings do not count further IBP or partial-fraction reductions.",
            "coverage":coverage,"elapsed_seconds":start.elapsed().as_secs_f64()
        }))?
    );
    Ok(())
}
