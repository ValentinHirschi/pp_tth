//! Match generated graph denominators under a unimodular change of both loop momenta.
use super::{Sector, pentagon::PentagonRoute};
use serde::Deserialize;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};

type Momentum = [i32; 6];
#[derive(Debug, Deserialize)]
pub struct Edge {
    edge: usize,
    pdg: i64,
    loops: [i16; 2],
    shift: [i16; 4],
    external: bool,
}
#[derive(Debug, Deserialize)]
pub struct Graph {
    pub id: String,
    pub name: String,
    pub closed_quark_flavours: Vec<i64>,
    #[serde(default)]
    pub closed_quark_edges: Vec<Vec<usize>>,
    pub edges: Vec<Edge>,
}
impl Edge {
    fn momentum(&self) -> Momentum {
        [
            self.loops[0],
            self.loops[1],
            self.shift[0],
            self.shift[1],
            self.shift[2],
            self.shift[3],
        ]
        .map(i32::from)
    }
}
fn add(a: Momentum, b: Momentum) -> Momentum {
    std::array::from_fn(|i| a[i] + b[i])
}
fn neg(a: Momentum) -> Momentum {
    a.map(|x| -x)
}
fn diff(a: Momentum, b: Momentum) -> Momentum {
    add(a, neg(b))
}
fn choose_edges(
    lines: &[(usize, i64, Momentum)],
    desired: &[(u8, i64, Momentum)],
    trace: Option<&[usize]>,
    quark_slots: &[u8],
) -> Option<(Vec<Value>, BTreeSet<usize>)> {
    let mut used = BTreeSet::new();
    let mut mapped = vec![];
    for &(slot, pdg, v) in desired {
        let &(id, _, m) = lines.iter().find(|(id, n, w)| {
            !used.contains(id)
                && *n == pdg
                && (*w == v || *w == neg(v))
                && (!quark_slots.contains(&slot) || trace.is_none_or(|edges| edges.contains(id)))
        })?;
        used.insert(id);
        mapped.push(json!({"canonical_slot":slot,"edge_id":id,"absolute_pdg":pdg,"canonical_momentum":v,"native_momentum":m,"canonical_equals_native_times":if m==v{1}else{-1}}));
    }
    Some((mapped, used))
}

#[derive(Clone, Copy)]
enum Geometry {
    Reduction(Sector),
    LightSelfEnergy,
    PentagonBubble(PentagonRoute),
}
impl Geometry {
    fn name(self) -> &'static str {
        match self {
            Self::Reduction(s) => s.name(),
            Self::LightSelfEnergy => "light-current-self-energy",
            Self::PentagonBubble(route) => route.name(),
        }
    }
}
fn match_graph(sector: Geometry, channel: &str, graph: &Graph) -> Option<Value> {
    let &[closed] = graph.closed_quark_flavours.as_slice() else {
        return None;
    };
    let closed = closed.abs();
    match sector {
        Geometry::Reduction(Sector::Kite { massive: true }) if closed != 6 => return None,
        Geometry::Reduction(Sector::Kite { massive: false } | Sector::BubbleInsertion)
        | Geometry::LightSelfEnergy
        | Geometry::PentagonBubble(_)
            if !(1..=5).contains(&closed) =>
        {
            return None;
        }
        _ => {}
    }
    let lines: Vec<_> = graph
        .edges
        .iter()
        .filter(|e| !e.external && e.loops != [0, 0])
        .map(|e| (e.edge, e.pdg.abs(), e.momentum()))
        .collect();
    let (q, second): (Momentum, i64) = match sector {
        Geometry::Reduction(Sector::BubbleInsertion) => ([0, 0, 1, 1, 0, -1], 21),
        Geometry::PentagonBubble(_) => ([0; 6], 21),
        Geometry::Reduction(Sector::Kite { .. }) | Geometry::LightSelfEnergy => {
            ([0, 0, 1, 1, 0, 0], closed)
        }
    };
    for &(eid, pdg, ka) in &lines {
        if pdg != closed {
            continue;
        }
        for &(other, species, la) in &lines {
            if eid == other || species != second {
                continue;
            }
            for k in [ka, neg(ka)] {
                for l in [la, neg(la)] {
                    let det = k[0] * l[1] - k[1] * l[0];
                    if det.abs() != 1 {
                        continue;
                    }
                    let desired = match sector {
                        Geometry::Reduction(Sector::BubbleInsertion) => vec![
                            (0, closed, k),
                            (1, closed, diff(k, l)),
                            (2, 21, l),
                            (2, 21, l),
                            (3, 6, diff(l, q)),
                        ],
                        Geometry::Reduction(Sector::Kite { .. }) => vec![
                            (0, closed, k),
                            (1, closed, add(k, q)),
                            (2, closed, l),
                            (3, closed, add(l, q)),
                            (4, 21, diff(k, l)),
                        ],
                        Geometry::PentagonBubble(route) => {
                            let mut lines = vec![
                                (0, closed, k),
                                (1, closed, diff(k, l)),
                                (2, 21, l),
                                (2, 21, l),
                            ];
                            for (idx, ([a, b, c, d], pdg)) in route.lines().into_iter().enumerate()
                            {
                                lines.push((
                                    3 + idx as u8,
                                    pdg,
                                    add(l, [0, 0, a.into(), b.into(), c.into(), d.into()]),
                                ));
                            }
                            lines
                        }
                        Geometry::LightSelfEnergy => vec![
                            (0, closed, k),
                            (0, closed, k),
                            (1, closed, add(k, q)),
                            (2, closed, l),
                            (4, 21, diff(k, l)),
                        ],
                    };
                    let quark_slots: &[u8] = match sector {
                        Geometry::Reduction(Sector::BubbleInsertion)
                        | Geometry::PentagonBubble(_) => &[0, 1],
                        Geometry::Reduction(Sector::Kite { .. }) => &[0, 1, 2, 3],
                        Geometry::LightSelfEnergy => &[0, 1, 2],
                    };
                    let trace_edges = graph.closed_quark_edges.first().map(Vec::as_slice);
                    if let Some((mapped, used)) =
                        choose_edges(&lines, &desired, trace_edges, quark_slots)
                    {
                        let omitted:Vec<_>=lines.iter().filter(|(i,_,_)|!used.contains(i)).map(|(i,n,p)|json!({"edge_id":i,"absolute_pdg":n,"native_momentum":p})).collect();
                        return Some(
                            json!({"channel":channel,"native_graph":graph.name,"native_id":graph.id,"closed_quark_flavours":graph.closed_quark_flavours,"closed_trace_edge_ids":trace_edges,
                        "canonical_loop_basis_in_native_coordinates":[k,l],"external_q":(!matches!(sector,Geometry::PentagonBubble(_))).then_some(q),"loop_determinant":det,
                        "edges":mapped,"pinched_loop_edges":omitted,"complete_loop_dependent_denominators":omitted.is_empty()}),
                        );
                    }
                }
            }
        }
    }
    None
}

#[derive(Deserialize)]
struct RoutedLine {
    edge: usize,
    pdg: i64,
    coeff: [i16; 6],
}
#[derive(Deserialize)]
struct Fermion {
    pdg: i64,
    edges: Vec<usize>,
    external: Vec<usize>,
}
#[derive(Deserialize)]
struct RoutedGraph {
    id: String,
    name: String,
    fermions: Vec<Fermion>,
    edges: Vec<RoutedLine>,
}
impl From<RoutedGraph> for Graph {
    fn from(r: RoutedGraph) -> Self {
        let closed: Vec<_> = r
            .fermions
            .into_iter()
            .filter(|f| f.external.is_empty())
            .collect();
        Self {
            id: r.id,
            name: r.name,
            closed_quark_flavours: closed.iter().map(|f| f.pdg).collect(),
            closed_quark_edges: closed.into_iter().map(|f| f.edges).collect(),
            edges: r
                .edges
                .into_iter()
                .map(|e| {
                    let [k, l, a, b, c, d] = e.coeff;
                    Edge {
                        edge: e.edge,
                        pdg: e.pdg,
                        loops: [k, l],
                        shift: [a, b, c, d],
                        external: false,
                    }
                })
                .collect(),
        }
    }
}

/// Read either native per-graph JSONL records or a complete routed-channel
/// inventory. A leading Symbolica banner in JSONL is skipped.
pub fn inventory_report(inputs: &[String]) -> Result<Value, String> {
    let mut matches = BTreeMap::<String, Vec<Value>>::new();
    let mut graphs = BTreeSet::new();
    let mut record = |channel: &str, g: Graph| {
        if !graphs.insert((channel.to_string(), g.id.clone())) {
            return;
        }
        for geom in [
            Geometry::Reduction(Sector::BubbleInsertion),
            Geometry::Reduction(Sector::Kite { massive: false }),
            Geometry::LightSelfEnergy,
            Geometry::PentagonBubble(PentagonRoute::Gg),
            Geometry::PentagonBubble(PentagonRoute::Quark),
            Geometry::PentagonBubble(PentagonRoute::QuarkCrossed),
            Geometry::Reduction(Sector::Kite { massive: true }),
        ] {
            if let Some(m) = match_graph(geom, channel, &g) {
                matches.entry(geom.name().to_string()).or_default().push(m);
            }
        }
    };
    for input in inputs {
        let mut documents = Vec::new();
        if let Ok(document) = serde_json::from_str::<Value>(input) {
            documents.push(document);
        } else {
            for line in input.lines().filter(|l| l.trim_start().starts_with('{')) {
                documents.push(serde_json::from_str(line).map_err(|e| e.to_string())?);
            }
        }
        for v in documents {
            let channel = v["channel"].as_str().ok_or("missing graph channel")?;
            let channel = if channel == "qq" { "qqbar" } else { channel };
            if let Some(routes) = v.get("routes") {
                let list: Vec<RoutedGraph> =
                    serde_json::from_value(routes.clone()).map_err(|e| e.to_string())?;
                for g in list {
                    record(channel, g.into());
                }
            } else {
                let body = v
                    .get("graph")
                    .or_else(|| v.get("native_graph"))
                    .ok_or("missing native graph")?;
                let g: Graph = serde_json::from_value(body.clone()).map_err(|e| e.to_string())?;
                record(channel, g);
            }
        }
    }
    for rows in matches.values_mut() {
        rows.sort_by_key(|m| {
            (
                m["pinched_loop_edges"].as_array().unwrap().len(),
                m["channel"].as_str().unwrap().to_owned(),
                m["native_id"].as_str().unwrap().to_owned(),
            )
        });
    }
    Ok(
        json!({"schema":"pp-tth-two-loop-nf-graph-bindings-v1","momentum_coordinates":["k_native","l_native","p1","p2","pt","ptbar"],"checked_unique_graphs":graphs.len(),"matches":matches}),
    )
}
