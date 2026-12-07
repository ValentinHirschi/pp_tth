//! Replay the pinned native generator. Optionally retain all native edge maps.
//! cargo run --release --example family_inventory -- both --verify-routings --output families.json
use feynkit_graph::EdgeId;
use pp_tth::families::{Channel, Inventory, generate_diagrams, route_diagram, tt_h_model};
use serde_json::{Map, Value, json};
use std::time::Instant;

fn main() -> Result<(), String> {
    let mut selection = "both".to_string();
    let mut routes = false;
    let mut verify = false;
    let mut output = None;
    let mut args = std::env::args().skip(1);
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "gg" | "qqbar" | "both" => selection = arg,
            "--routes" => routes = true,
            "--verify-routings" => verify = true,
            "--output" => output = Some(args.next().ok_or("--output requires a path")?),
            _ => return Err("usage: family_inventory [both|gg|qqbar] [--routes] [--verify-routings] [--output PATH]".into()),
        }
    }
    let model = tt_h_model()?;
    let mut data = Map::new();
    let mut inventories = Vec::new();
    for (name, channel) in [("gg", Channel::Gg), ("qqbar", Channel::Qqbar)] {
        if selection != "both" && selection != name {
            continue;
        }
        let start = Instant::now();
        let gen_result = generate_diagrams(channel, 1, model.clone())?;
        if !gen_result.report.completed {
            return Err(format!("{name} generation did not complete"));
        }
        eprintln!(
            "{name}: {} labelled diagrams generated in {:.3} s",
            gen_result.diagrams.len(),
            start.elapsed().as_secs_f64()
        );
        let start = Instant::now();
        let graphs = gen_result
            .diagrams
            .iter()
            .map(route_diagram)
            .collect::<Result<Vec<_>, _>>()?;
        let inventory = Inventory::from_graphs(&graphs);
        eprintln!(
            "{name}: {} underlying routed families in {:.3} s",
            inventory.diagram_families.len(),
            start.elapsed().as_secs_f64()
        );
        let mut row = json!({ "generation": gen_result.report, "inventory": inventory });
        if verify {
            let mut count = 0;
            for (diagram, route) in gen_result.diagrams.iter().zip(&graphs) {
                for edge in route.edges.iter().filter(|e| e.slot.is_some()) {
                    let alternate = diagram
                        .clone()
                        .with_loop_momentum_edges(&[EdgeId(edge.edge)])
                        .map_err(|e| e.to_string())?;
                    let rerouted = route_diagram(&alternate)?;
                    if route.family != rerouted.family {
                        return Err(format!(
                            "{} changes family with loop chord {}",
                            diagram.name(),
                            edge.edge
                        ));
                    }
                    count += 1;
                }
            }
            row["verified_native_chords"] = json!(count);
        }
        if routes {
            row["routes"] = json!(graphs);
        }
        inventories.push(inventory);
        data.insert(name.into(), row);
    }
    if let [gg, qq] = inventories.as_slice() {
        data.insert("shared".into(), json!(gg.shared(qq)));
    }
    let doc = json!({
        "loop_denominator": "(K+r)^2-m^2+i0",
        "shift_basis": ["p1","p2","pt","ptbar"],
        "higgs_momentum": "p1+p2-pt-ptbar",
        "interval_basis": ["mt^2","mH^2","s12","t13","t14","t23","t24"],
        "hepkit_revision": "cd79757a5285b44dbe29feed37040a731ace795e",
        "channels": Value::Object(data),
    });
    let serialized = serde_json::to_string(&doc).map_err(|e| e.to_string())?;
    if let Some(path) = output {
        std::fs::write(path, format!("{serialized}\n")).map_err(|e| e.to_string())?;
    } else {
        println!("{serialized}");
    }
    Ok(())
}
