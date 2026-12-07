//! Identify the two-loop H-on-closed-top cycles and their native one-loop parents.
pub(super) use pp_tth::two_loop::closed_higgs_three_gluon::{
    ClosedHiggsParents as Parents, GluonBridge as Bridge, ParentClass as Class,
};
use pp_tth::two_loop::routing::RoutedGraph as TwoLoopGraph;
use serde::Deserialize;
use std::{collections::BTreeMap, path::Path};

#[derive(Deserialize)]
struct Inventory {
    active_light_flavours: usize,
    routes: Vec<TwoLoopGraph>,
}

/// Verify the bubble's two equal tree bridge momenta or the genuine triangle
/// incidence, then map the collapsed graph back to its native one-loop class.
pub(super) fn two_loop_classes(path: &Path) -> Result<BTreeMap<String, Vec<String>>, String> {
    let file = std::fs::File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let input: Inventory =
        serde_json::from_reader(std::io::BufReader::new(file)).map_err(|e| e.to_string())?;
    if input.active_light_flavours != 1 {
        return Err("the inventory must contain one explicit light flavour".into());
    }
    let mut out = BTreeMap::<String, Vec<String>>::new();
    for g in input.routes {
        let closed: Vec<_> = g
            .fermions
            .iter()
            .filter(|f| f.external.is_empty())
            .collect();
        let Some(top) = closed.iter().find(|f| f.pdg.unsigned_abs() == 6) else {
            continue;
        };
        let Some(light) = closed
            .iter()
            .find(|f| (1..=5).contains(&f.pdg.unsigned_abs()))
        else {
            continue;
        };
        if closed.len() != 2 {
            return Err(format!("unexpected excess cycles in {}", g.name));
        }
        let h = g.external_vertices[4];
        if !g
            .edges
            .iter()
            .any(|e| top.edges.contains(&e.edge) && (e.source == h || e.target == h))
        {
            continue;
        }
        let trees = g.edges.iter().filter(|e| e.slot.is_none());
        let top_tree = trees.clone().filter(|e| e.pdg.unsigned_abs() == 6).count();
        let mut counts = BTreeMap::<Bridge, usize>::new();
        for e in trees.filter(|e| e.pdg == 21) {
            if e.coeff[..2] != [0, 0] {
                return Err(format!("loop-dependent bridge in {}", g.name));
            }
            let q = std::array::from_fn(|i| e.coeff[i + 2]);
            *counts.entry(Bridge::from_shift(q)?).or_default() += 1;
        }
        let class =
            Class::from_topology(top.edges.len(), top_tree, counts.keys().copied().collect())?;
        let duplicates = counts.iter().filter(|(_, n)| **n > 1).collect::<Vec<_>>();
        let name = match (light.edges.len(), duplicates.as_slice()) {
            (2, [(q, 2)]) => format!("{class:?}/bubble({q:?})"),
            (3, []) if matches!(class, Class::Triangle(_)) => format!("{class:?}/light_triangle"),
            _ => return Err(format!("unexpected light-cycle incidence in {}", g.name)),
        };
        out.entry(name).or_default().push(g.name);
    }
    if out.values().map(Vec::len).sum::<usize>() != 38 || out.len() != 12 {
        return Err(format!(
            "unexpected native mixed closed-Higgs groups {out:?}"
        ));
    }
    Ok(out)
}
