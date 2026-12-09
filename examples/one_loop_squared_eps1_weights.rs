//! Native IBP master weights at depth 5 for the archived 500 GeV event (`one_loop_squared/eps1_500gev`).
//!
//! Dumps the native one-loop IBP master weights of the archived 500 GeV event with a
//! deeper Laurent depth than the released projector (which caps the amplitude at eps^2):
//! weight rows c_j^(p)[helicity][colour] for every ordered master j and every power p up to
//! LAST_WEIGHT (default 5, i.e. an amplitude through eps^3 when masters start at eps^-2),
//! together with the Born colour amplitudes and the internal mass insertion per helicity.
//! Everything else (scale series, master values, renormalization, colour/helicity contraction)
//! is done in Python so that the projection can be checked against the released fixtures.
//!
//! Same construction as pp_tth::virtual_amplitude::VirtualProcess::project_inner
//! (generate_diagrams -> route_diagram -> SectorCatalog -> DiagramProjector::at -> MasterProjection::add),
//! without the `last <= 2` guard of the public API. The code is the campaign exporter
//! `weights-500` (built against pp_tth 806e96a, whose src/ and examples/support are unchanged here)
//! with only this header and the `#[path]` of full_comparison.rs changed; its output keeps the
//! campaign schema tag so regenerated files compare equal to the fixtures (except `seconds`).
//!
//! usage: cargo run --release --offline --example one_loop_squared_eps1_weights -- OUT_DIR [LAST_WEIGHT] [GRAPH_SUBSET_FILE]
//!   GRAPH_SUBSET_FILE: optional JSON {"gg": [names...], "qqbar": [names...]} restricting the graphs.
//!   See one_loop_squared/eps1_500gev/regen_weights.sh.
use pp_tth::{
    amplitude::{GgBorn, QqBorn},
    contraction::{DiagramProjector, MasterProjection},
    families::{Channel, Inventory, generate_diagrams, route_diagram, tt_h_model},
    master_bank::{BankPoint, SectorCatalog},
};
use serde_json::{Value, json};
use std::{collections::BTreeMap, fs, path::PathBuf, time::Instant};

#[allow(dead_code)]
#[path = "support/full_comparison.rs"]
mod full_comparison;

fn c(z: &pp_tth::amplitude::C64) -> Value {
    json!([z.re, z.im])
}

fn main() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() || args.len() > 3 {
        return Err("usage: weights-500 OUT_DIR [LAST_WEIGHT] [GRAPH_SUBSET_FILE]".into());
    }
    let out = PathBuf::from(&args[0]);
    fs::create_dir_all(&out).map_err(|e| e.to_string())?;
    let last_weight: i32 = args.get(1).map(|s| s.parse().unwrap()).unwrap_or(5);
    let subset: Option<BTreeMap<String, Vec<String>>> = match args.get(2) {
        Some(f) => Some(serde_json::from_str(&fs::read_to_string(f).map_err(|e| e.to_string())?).map_err(|e| e.to_string())?),
        None => None,
    };
    let (_, point, decimal_at) = full_comparison::physical_events_with_charts()?
        .into_iter()
        .find(|(n, _, _)| n == "archived")
        .ok_or("missing archived event")?;
    let at = BankPoint::from_point(&point).map_err(|e| e.to_string())?;
    eprintln!("binary64 chart equals exact-decimal chart: {}", at == decimal_at);
    for ch in [Channel::Qqbar, Channel::Gg] {
        let name = match ch {
            Channel::Gg => "gg",
            Channel::Qqbar => "qqbar",
        };
        let t0 = Instant::now();
        let diagrams = generate_diagrams(ch, 1, tt_h_model()?)?.diagrams;
        let routes = diagrams.iter().map(route_diagram).collect::<Result<Vec<_>, _>>()?;
        let catalog = SectorCatalog::new(&Inventory::from_graphs(&routes));
        let programs = diagrams
            .iter()
            .map(|g| DiagramProjector::new(g, ch).map_err(|e| format!("{} preparation: {e}", g.name())))
            .collect::<Result<Vec<_>, _>>()?;
        let compile = t0.elapsed().as_secs_f64();
        let t1 = Instant::now();
        let mut weights = MasterProjection::new(&catalog, &point, last_weight)?;
        let mut used = vec![];
        for (g, p) in diagrams.iter().zip(&programs) {
            let gname = g.name().to_string();
            if let Some(s) = &subset {
                if !s.get(name).is_some_and(|v| v.contains(&gname)) {
                    continue;
                }
            }
            let targets = p.at(&point).map_err(|e| format!("{gname} numerator: {e}"))?;
            weights.add(&targets).map_err(|e| format!("{gname} reduction: {e}"))?;
            used.push(gname);
        }
        let reduce = t1.elapsed().as_secs_f64();
        let masters = weights.masters.clone();
        let mut rows = vec![];
        for j in 0..masters.len() {
            for p in -6..=last_weight {
                if let Some(r) = weights.row(p, j) {
                    let vals: Vec<Vec<Value>> = r.iter().map(|h| h.iter().map(c).collect()).collect();
                    let abs: Vec<Vec<f64>> = weights
                        .weight_term_sum(p, j)
                        .map(|a| a.iter().map(|h| h.to_vec()).collect())
                        .unwrap_or_default();
                    rows.push(json!({"column": j, "power": p, "value": vals, "abs_term_sum": abs}));
                }
            }
        }
        let born: Value = match ch {
            Channel::Qqbar => {
                let b = QqBorn::from_point(&point)?;
                json!(b.helicities.iter().map(|h| json!({"helicities": h.helicities,
                    "amplitudes": [c(&h.amplitude)], "internal_mass_insertion": [c(&h.internal_mass_insertion)]})).collect::<Vec<_>>())
            }
            Channel::Gg => {
                let b = GgBorn::from_point(&point)?;
                json!(b.helicities.iter().map(|h| json!({"helicities": h.helicities,
                    "amplitudes": [c(&h.amplitudes[0]), c(&h.amplitudes[1])],
                    "internal_mass_insertion": [c(&h.internal_mass_insertion[0]), c(&h.internal_mass_insertion[1])]})).collect::<Vec<_>>())
            }
        };
        let doc = json!({
            "schema": "private.one-loop-square-500-positive.weights/1",
            "channel": name, "point": "archived", "last_weight_power": last_weight,
            "first_weight_power": weights.first_weight_power(),
            "momenta": point.momenta(), "top_mass": point.top_mass(), "higgs_mass": point.higgs_mass(),
            "chart_coordinates": at.coordinates.iter().map(|r| r.to_string()).collect::<Vec<_>>(),
            "chart_h": at.higgs_mass_squared.to_string(),
            "masters": masters, "graphs_total": diagrams.len(), "graphs_used": used,
            "all_graph_names": diagrams.iter().map(|g| g.name().to_string()).collect::<Vec<_>>(),
            // closed massless-quark loop: every loop-momentum edge is a light quark (|pdg| in 1..=5)
            "light_loop_graphs": routes.iter().zip(&diagrams).filter(|(r, _)| {
                let l: Vec<_> = r.edges.iter().filter(|e| e.slot.is_some()).collect();
                !l.is_empty() && l.iter().all(|e| (1..=5).contains(&e.pdg.unsigned_abs()))
            }).map(|(_, g)| g.name().to_string()).collect::<Vec<_>>(),
            "loop_pdgs": routes.iter().map(|r| r.edges.iter().filter(|e| e.slot.is_some()).map(|e| e.pdg).collect::<Vec<_>>()).collect::<Vec<_>>(),
            "largest_numerator_check": weights.largest_numerator_check,
            "unique_targets": weights.unique_target_count(),
            "rows": rows, "born": born,
            "seconds": {"compile": compile, "numerators_and_reduction": reduce},
        });
        let suffix = if subset.is_some() { "_subset" } else { "" };
        fs::write(out.join(format!("weights_{name}_L{last_weight}{suffix}.json")), serde_json::to_string(&doc).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
        eprintln!("{name}: {} masters, {} rows, compile {compile:.1}s, reduce {reduce:.1}s", masters.len(), doc["rows"].as_array().unwrap().len());
    }
    Ok(())
}
