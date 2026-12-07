//! Two-loop process selection and closed-quark flavour provenance. One power
//! of n_l counts one closed light-quark component, regardless of how often it
//! emits or absorbs a gluon. The external down quark never supplies n_l.
use crate::families::{Channel, generate_qcd};
use feynkit_generator::{GenerationFilter, GenerationOptions, GenerationResult, NumeratorGrouping};
use feynkit_graph::FeynmanDiagram;
use feynkit_model::Model;
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};

/// One representative down flavour. Both light+top and light+light traces
/// remain available for classifying the linear and quadratic coefficients.
pub fn generate_one_light(channel: Channel, model: Arc<Model>) -> Result<GenerationResult, String> {
    generate_flavours(channel, model, 1)
}

pub fn generate_flavours(
    channel: Channel,
    model: Arc<Model>,
    n_light: usize,
) -> Result<GenerationResult, String> {
    if !(1..=5).contains(&n_light) {
        return Err("choose between one and five active light flavours".into());
    }
    let options = GenerationOptions::default()
        .with_graph_filter(GenerationFilter::FermionLoopCountRange((1, 2)));
    generate_qcd(channel, 2, model, &[1, 2, 3, 4, 5][..n_light], options)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum FullGrouping {
    Labelled,
    ExternalSymmetry,
    ScalarGrouping,
}

/// Ordinary two-loop QCD graphs with native amputation filters and no closed
/// line-count restriction. Use RoutedGraph::external_insertions to audit the
/// residual external-leg graphs that survive the generator's filters.
/// ScalarGrouping adds HEPKit's sampled numerator comparison to external
/// symmetrization. Only Labelled keeps every assignment at fixed beam labels.
pub fn generate_full_gg(
    model: Arc<Model>,
    n_light: usize,
    grouping: FullGrouping,
) -> Result<GenerationResult, String> {
    if !(1..=5).contains(&n_light) {
        return Err("choose between one and five active light flavours".into());
    }
    let mut options = GenerationOptions::default();
    if grouping != FullGrouping::Labelled {
        options = options
            .symmetrize_initial(true)
            .symmetrize_final(true)
            .symmetrize_left_right(true)
            .symmetrize_external_fermions(true);
    }
    if grouping == FullGrouping::ScalarGrouping {
        options = options.numerator_grouping(NumeratorGrouping::UpToScalar(Default::default()));
    }
    generate_qcd(Channel::Gg, 2, model, &[1, 2, 3, 4, 5][..n_light], options)
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct FermionComponent {
    pub pdg: i64,
    pub edges: Vec<usize>,
    /// Empty for a closed trace; actual external momentum labels for an open line.
    pub external: Vec<usize>,
}

pub fn fermion_components(g: &FeynmanDiagram) -> Result<Vec<FermionComponent>, String> {
    components(g, false)
}

/// Closed gluon-ghost traces; ghosts do not contribute to n_l.
pub fn ghost_components(g: &FeynmanDiagram) -> Result<Vec<FermionComponent>, String> {
    components(g, true)
}

fn components(g: &FeynmanDiagram, ghosts: bool) -> Result<Vec<FermionComponent>, String> {
    let mut networks: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let mut fermions = BTreeMap::new();
    for (edge, ends, data) in g.edges() {
        let particle = g
            .model()
            .particle_by_id(data.particle)
            .map_err(|e| e.to_string())?;
        let species = particle.pdg_code.abs();
        if !(if ghosts {
            species == 9000005
        } else {
            (1..=6).contains(&species)
        }) {
            continue;
        }
        let nodes = [ends.source.map(|p| p.0), ends.target.map(|p| p.0)];
        for v in nodes.into_iter().flatten() {
            networks.entry(v).or_default().push(edge.0);
        }
        fermions.insert(
            edge.0,
            (
                particle.pdg_code.abs(),
                nodes,
                data.external.as_ref().map(|e| e.index),
            ),
        );
    }
    if networks.values().any(|edges| edges.len() != 2) {
        return Err("QCD vertex does not continue a single fermion line".into());
    }
    let mut unseen = fermions.keys().copied().collect::<BTreeSet<_>>();
    let mut out = Vec::new();
    while let Some(&start) = unseen.first() {
        let pdg = fermions[&start].0;
        let mut pending = vec![start];
        let mut edges = Vec::new();
        let mut external = Vec::new();
        while let Some(id) = pending.pop() {
            if !unseen.remove(&id) {
                continue;
            }
            let (flavour, nodes, leg) = fermions[&id];
            if flavour != pdg {
                return Err("flavour-changing QCD fermion component".into());
            }
            if let Some(i) = leg {
                external.push(i)
            }
            for v in nodes.into_iter().flatten() {
                pending.extend(&networks[&v]);
            }
            edges.push(id);
        }
        external.sort_unstable();
        if !matches!(external.len(), 0 | 2) {
            return Err("fermion component does not close or end on two external legs".into());
        }
        edges.sort_unstable();
        out.push(FermionComponent {
            pdg,
            edges,
            external,
        });
    }
    Ok(out)
}

pub fn light_cycles(g: &FeynmanDiagram) -> Result<Vec<FermionComponent>, String> {
    Ok(fermion_components(g)?
        .into_iter()
        .filter(|c| c.external.is_empty() && c.pdg <= 5)
        .collect())
}
