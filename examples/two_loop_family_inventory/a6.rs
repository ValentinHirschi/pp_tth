use pp_tth::{
    families::Mass,
    two_loop::routing::{Propagator, RoutedGraph, embed_subset},
};
use serde_json::{Value, json};
use std::collections::BTreeMap;

fn denominators(crossed: bool) -> Vec<Propagator> {
    [
        [1, 0, 0, 0, 0, 0],
        [0, 1, 0, 0, 0, 0],
        [1, 0, -1, -1, 0, 0],
        [1, -1, 0, 0, 0, 0],
        [1, -1, 0, -1, 0, 0],
        [0, 1, -1, 0, 0, 0],
    ]
    .map(|mut coeff| {
        if crossed {
            coeff.swap(2, 3);
        }
        Propagator {
            mass: Mass::Zero,
            coeff,
        }
    })
    .to_vec()
}

fn match_graph(graph: &RoutedGraph, target: &[Propagator]) -> Option<Value> {
    let edges: Vec<_> = graph.edges.iter().filter(|e| e.slot.is_some()).collect();
    let available: Vec<_> = edges
        .iter()
        .map(|e| Propagator {
            mass: e.mass,
            coeff: e.coeff,
        })
        .collect();
    let binding = embed_subset(target, &available)?;
    let mut retained = Vec::new();
    let mut pinched = Vec::new();
    let mut powers = vec![0; target.len()];
    for e in edges {
        let coeff = binding.available_to_required.apply(e.coeff);
        let matched = target.iter().enumerate().find_map(|(i, p)| {
            if e.mass != p.mass {
                return None;
            }
            if p.coeff == coeff {
                Some((i, 1))
            } else if p.coeff.map(|v| -v) == coeff {
                Some((i, -1))
            } else {
                None
            }
        });
        if let Some((i, sign)) = matched {
            retained.push(json!({"edge": e.edge, "denominator": i + 1, "sign":sign}));
            powers[i] += 1;
        } else {
            pinched.push(e.edge);
        }
    }
    Some(json!({
        "name": graph.name, "id": graph.id,
        "target_loops_in_native": binding.available_to_required,
        "powers": powers, "retained_edges": retained, "pinched_edges": pinched,
        "direct": pinched.is_empty(),
    }))
}

fn lower_sector(graph: &RoutedGraph, target: &[Propagator]) -> Option<Value> {
    let n = graph.family.propagators.len();
    if n >= target.len() {
        return None;
    }
    let edges: Vec<_> = (0..n)
        .map(|i| graph.edges.iter().find(|e| e.slot == Some(i)).unwrap())
        .collect();
    let required: Vec<_> = edges
        .iter()
        .map(|e| Propagator {
            mass: e.mass,
            coeff: e.coeff,
        })
        .collect();
    let map = embed_subset(&required, target)?;
    let retained: Vec<_> = graph
        .edges
        .iter()
        .filter_map(|e| {
            e.slot.map(|i| {
                let mapped = map.available_to_required.apply(target[map.slots[i]].coeff);
                let sign = if mapped == e.coeff {
                    1
                } else {
                    assert_eq!(mapped, e.coeff.map(|v| -v));
                    -1
                };
                json!({"edge":e.edge, "denominator": map.slots[i]+1, "sign":sign})
            })
        })
        .collect();
    let missing: Vec<_> = (0..target.len())
        .filter(|i| !map.slots.contains(i))
        .map(|i| i + 1)
        .collect();
    Some(
        json!({"name": graph.name, "id":graph.id, "native_loops_in_target":map.available_to_required,
                "retained_edges":retained,"pinched_target_denominators":missing}),
    )
}

pub fn run(input: &str, output: &str) -> Result<(), String> {
    let saved = super::read_inventory(input)?;
    let mut charts = BTreeMap::new();
    for (label, crossed) in [("fixed_beams", false), ("exchanged_beams", true)] {
        let target = denominators(crossed);
        let mut exact = Vec::new();
        let mut pinches = Vec::new();
        let mut lower = BTreeMap::new();
        let mut lower_examples = BTreeMap::new();
        for g in &saved.routes {
            if let Some(witness) = match_graph(g, &target) {
                if witness["direct"] == true {
                    exact.push(witness);
                } else {
                    pinches.push(witness);
                }
            }
            if let Some(witness) = lower_sector(g, &target) {
                let n = g.family.propagators.len();
                *lower.entry(n).or_insert(0usize) += 1;
                lower_examples.entry(n).or_insert(witness);
            }
        }
        charts.insert(label, json!({"required":target,"direct":exact,"native_to_complete_a6_pinches":pinches,
            "proper_lower_a6_sector_graph_counts":lower,"proper_lower_a6_sector_examples":lower_examples}));
    }
    let result = json!({"channel":saved.channel,"selection":saved.selection,"graphs_examined":saved.routes.len(),"charts":charts});
    std::fs::write(
        output,
        serde_json::to_vec_pretty(&result).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())
}
