#[path = "contract_graph/kite.rs"]
mod kite;
#[path = "contract_graph/kite_checks.rs"]
mod kite_checks;
#[path = "contract_graph/scalar_requests.rs"]
mod scalar_requests;
#[path = "contract_graph/triangle_reversal.rs"]
mod triangle_reversal;
#[path = "contract_graph/two_loop.rs"]
mod two_loop;
#[path = "contract_graph/ward.rs"]
mod ward;
use pp_tth::amplitude::{
    C64, ExternalStates, GgBorn, QqBorn, gg_colour_components, qqbar_colour_components,
};
use pp_tth::contraction::{
    ColourHelicities, DiagramProjector, GraphContraction, HelicityTargets, MasterProjection,
    MissingTableRows, PointReductionTable,
};
use pp_tth::families::{Channel, generate_diagrams, route_diagram, tt_h_model};
use pp_tth::kinematics::PhaseSpacePoint;
use pp_tth::master_bank::{BankPoint, SectorCatalog};
use serde_json::json;
use std::time::Instant;

fn physical_point(id: usize) -> Result<PhaseSpacePoint, String> {
    let file: serde_json::Value =
        serde_json::from_str(include_str!("../benchmarks/one-loop-probes.json"))
            .map_err(|e| e.to_string())?;
    let rows = &file["ttH_MadLoop"]["runs"][id]["momenta_E_px_py_pz_GeV"];
    let p = std::array::from_fn(|i| {
        std::array::from_fn(|j| rows[i][j].as_str().unwrap().parse::<f64>().unwrap())
    });
    PhaseSpacePoint::new(p, 173.3, 125.).map_err(|e| e.to_string())
}

fn point_identity(p: &PhaseSpacePoint) -> serde_json::Value {
    json!({"external_momenta_GeV":p.momenta(),"top_mass_GeV":p.top_mass(),"higgs_mass_GeV":p.higgs_mass()})
}

fn norm(z: C64) -> f64 {
    z.re.hypot(z.im)
}
fn comparison(a: &ColourHelicities, b: &ColourHelicities, f: C64) -> f64 {
    let scale = b.iter().flatten().copied().map(norm).fold(1e-100, f64::max);
    a.iter()
        .flatten()
        .zip(b.iter().flatten())
        .map(|(a, b)| norm(*a - *b * f) / scale)
        .fold(0., f64::max)
}

fn main() -> Result<(), String> {
    let mode = std::env::args().nth(1).unwrap_or_else(|| "tree".into());
    let archived_index = std::env::var("PP_TTH_POINT_INDEX")
        .ok()
        .map(|v| v.parse::<usize>().map_err(|e| e.to_string()))
        .transpose()?
        .unwrap_or(0);
    if archived_index >= 5 {
        return Err("PP_TTH_POINT_INDEX must be one of the five archived events (0..4)".into());
    }
    let p = if mode.starts_with("paper-") {
        use pp_tth::{kinematics::Orientation, master_bank::PublishedBoundary};
        let at = PublishedBoundary::point();
        let mt = PublishedBoundary::top_mass_squared().to_f64().sqrt();
        let mh = mt * at.higgs_mass_squared.to_f64().sqrt();
        PhaseSpacePoint::from_invariants(
            at.coordinates.each_ref().map(|x| x.to_f64()),
            mt,
            mh,
            Orientation::Negative,
        )
        .map_err(|e| e.to_string())?
    } else {
        physical_point(archived_index)?
    };
    if mode == "gg-born-colours" {
        let born = GgBorn::from_point(&p)?;
        let rows = born.helicities.map(|h| {
            json!({"helicities": h.helicities, "ordered": h.amplitudes, "colour_sum": h.colour_sum})
        });
        println!("{}", json!({"point": point_identity(&p), "helicities": rows}));
        return Ok(());
    }
    if mode == "two-loop-triangle-reversal" {
        return triangle_reversal::check(&p, &std::env::args().skip(2).collect::<Vec<_>>());
    }
    if mode == "two-loop-scalar-requests" {
        let a = std::env::args().skip(2).collect::<Vec<_>>();
        let [graph, weights, spec] = a.as_slice() else {
            return Err(
                "expected native graph JSONL, Cartesian weight JSONL, and scalar chart JSON".into(),
            );
        };
        return scalar_requests::run(&p, graph, weights, spec);
    }
    if mode == "two-loop-kite-project" {
        let args = std::env::args().skip(2).collect::<Vec<_>>();
        let [graph, weights, directory] = args.as_slice() else {
            return Err(
                "expected native graph JSONL, Cartesian weight JSONL and output directory".into(),
            );
        };
        return kite::project(&p, graph, weights, directory);
    }
    if mode == "two-loop-kite-integrate" {
        let args = std::env::args().skip(2).collect::<Vec<_>>();
        let [directory, table, selection] = args.as_slice() else {
            return Err(
                "expected signed-weight directory, modular reduction and graph ID or full".into(),
            );
        };
        return kite::integrate(&p, directory, table, selection);
    }
    if mode == "point-chart" {
        let point = BankPoint::from_point(&p).map_err(|e| e.to_string())?;
        println!(
            "{}",
            json!({"chart":["h","s","t13","t14","t23","t24"],"coordinates":std::iter::once(point.higgs_mass_squared).chain(point.coordinates).map(|v|v.to_string()).collect::<Vec<_>>()})
        );
        return Ok(());
    }
    let model = tt_h_model()?;
    if matches!(
        mode.as_str(),
        "two-loop-kite-evaluate" | "two-loop-kite-longitudinal"
    ) {
        return kite::evaluate(
            &p,
            model,
            &std::env::args().skip(2).collect::<Vec<_>>(),
            mode == "two-loop-kite-longitudinal",
        );
    }
    if mode == "two-loop-gg-self-energy-graphs" {
        let directory = std::env::args().nth(2).ok_or("expected output directory")?;
        let kind = match std::env::args().nth(3).as_deref() {
            None | Some("proper") => pp_tth::contraction::kite::SelfEnergyKind::Proper,
            Some("chain") => pp_tth::contraction::kite::SelfEnergyKind::Iterated,
            _ => return Err("expected proper or chain for the self-energy subset".into()),
        };
        return kite::generate(&p, model, &directory, kind);
    }
    if mode == "two-loop-scalar-native-check" {
        let args = std::env::args().skip(2).collect::<Vec<_>>();
        let [graph, converted] = args.as_slice() else {
            return Err("expected native HEPKit DOT and scalar chart report with controls".into());
        };
        return scalar_requests::check_native(&p, model, graph, converted);
    }
    if matches!(
        mode.as_str(),
        "two-loop-qq" | "two-loop-gg" | "two-loop-gg-no-closed-quark"
    ) {
        let channel = if mode == "two-loop-qq" {
            Channel::Qqbar
        } else {
            Channel::Gg
        };
        let selection = std::env::args().nth(2).unwrap_or_else(|| {
            if mode == "two-loop-gg-no-closed-quark" {
                "short".into()
            } else {
                "both".into()
            }
        });
        let budget = std::env::args()
            .nth(3)
            .map(|s| s.parse::<usize>().map_err(|e| e.to_string()))
            .transpose()?
            .unwrap_or(10000);
        return two_loop::run(
            channel,
            model,
            &p,
            &selection,
            budget,
            mode == "two-loop-gg-no-closed-quark",
        );
    }
    for channel in [Channel::Qqbar, Channel::Gg] {
        if matches!(mode.as_str(), "ward-gg" | "paper-ward-gg") {
            if channel == Channel::Gg {
                let control = (!mode.starts_with("paper-")).then_some(
                    ["archived", "nearby2", "sqrt490", "sqrt750", "sqrt1200"][archived_index],
                );
                ward::check(
                    &p,
                    model.clone(),
                    std::env::args().nth(2).as_deref(),
                    control,
                )?;
            }
            continue;
        }
        if mode == "sample-plans" {
            let graphs = generate_diagrams(channel, 1, model.clone())?;
            let unit = PhaseSpacePoint::new(
                p.momenta().map(|r| r.map(|x| x / p.top_mass())),
                1.,
                p.higgs_mass() / p.top_mass(),
            )
            .map_err(|e| e.to_string())?;
            let mut largest = 0_f64;
            let mut count = 0;
            let mut unequal = 0;
            let mut direct_s = 0.;
            let mut planned_s = 0.;
            let colours = if channel == Channel::Gg { 3 } else { 2 };
            for g in &graphs.diagrams {
                for d in [5, 6, 7] {
                    let graph = GraphContraction::new(g, channel, d)?;
                    let plan = graph.prepare(&unit)?;
                    for sample in [
                        [0.37, -0.12, 0.73, -0.51, 0.61, 0.23, -0.19],
                        [-1.02, 0.43, -0.27, 0.95, 0.77, -0.13, 0.42],
                    ] {
                        let k = &sample[..d];
                        let t = Instant::now();
                        let direct = graph.evaluate(&unit, k)?;
                        direct_s += t.elapsed().as_secs_f64();
                        let t = Instant::now();
                        let sampled = plan.evaluate(k)?;
                        planned_s += t.elapsed().as_secs_f64();
                        let scale = direct
                            .iter()
                            .flatten()
                            .copied()
                            .map(norm)
                            .fold(f64::MIN_POSITIVE, f64::max);
                        for h in 0..16 {
                            for c in 0..colours {
                                let (u, v) = (direct[h][c], sampled[h][c]);
                                largest = largest.max(norm(u - v) / scale);
                                unequal += usize::from(u != v);
                                count += 1;
                            }
                        }
                    }
                }
            }
            println!(
                "{}",
                json!({"channel":channel,"graphs":graphs.diagrams.len(),"dimensions":[5,6,7],"independent_loop_vectors":2,"physical_components":count,"numerically_unequal_components":unequal,"worst_scaled_difference":largest,"direct_seconds":direct_s,"prepared_seconds":planned_s})
            );
            if largest > 1e-12 {
                return Err(
                    "fixed-colour reuse disagrees with independent component contractions".into(),
                );
            }
            continue;
        }
        if matches!(mode.as_str(), "paper-qq" | "paper-gg") {
            if (channel == Channel::Gg) != (mode == "paper-gg") {
                continue;
            }
            let select = std::env::args().nth(2);
            let graphs = generate_diagrams(channel, 1, model.clone())?;
            for g in &graphs.diagrams {
                let r = route_diagram(g)?;
                if select.as_ref().is_some_and(|v| *v != r.name) {
                    continue;
                }
                let t = Instant::now();
                let w = HelicityTargets::from_diagram(g, channel, &p)?;
                println!(
                    "{}",
                    json!({"channel":channel,"graph":r.name,"rank":w.check.rank,"target_holdout":w.check.largest_scaled_error,"cartesian_holdout":w.check.largest_cartesian_error,"chart_condition":w.check.condition,"seconds":t.elapsed().as_secs_f64()})
                );
            }
            continue;
        }
        if matches!(mode.as_str(), "table-qq" | "table-gg") {
            if (channel == Channel::Gg) != (mode == "table-gg") {
                continue;
            }
            let input = std::env::args()
                .nth(2)
                .ok_or("table validation requires an input path")?;
            let scope = std::env::args().nth(3).unwrap_or_else(|| "full".into());
            let policy = match std::env::args().nth(4).as_deref() {
                Some("strict") => MissingTableRows::Error,
                Some("partial") | None => MissingTableRows::ExactReduction,
                _ => return Err("choose strict or partial table coverage".into()),
            };
            let reading = Instant::now();
            let table = PointReductionTable::open(input)?;
            let table_read_s = reading.elapsed().as_secs_f64();
            let graphs = generate_diagrams(channel, 1, model.clone())?;
            let mut selected = Vec::new();
            for g in &graphs.diagrams {
                let r = route_diagram(g)?;
                let cycle: Vec<_> = r.edges.iter().filter(|e| e.slot.is_some()).collect();
                let light = cycle.len() == 2 && cycle.iter().all(|e| e.pdg.abs() == 1);
                if scope == "full" || (scope == "light" && light) {
                    selected.push((g, r.family));
                }
            }
            if selected.is_empty() {
                return Err("empty graph selection".into());
            }
            let catalog = SectorCatalog::from_families(selected.iter().map(|(_, f)| f.clone()));
            let mut exact = MasterProjection::new(&catalog, &p, 4)?;
            let mut modular = MasterProjection::with_master_order(&catalog, &p, &exact.masters, 4)?
                .with_table(&table, policy)?;
            let start = Instant::now();
            let mut exact_s = 0.;
            let mut modular_s = 0.;
            for (g, _) in &selected {
                let weights = HelicityTargets::from_diagram(g, channel, &p)?;
                let t = Instant::now();
                modular.add(&weights)?;
                modular_s += t.elapsed().as_secs_f64();
                let t = Instant::now();
                exact.add(&weights)?;
                exact_s += t.elapsed().as_secs_f64();
            }
            let first = exact
                .first_weight_power()
                .into_iter()
                .chain(modular.first_weight_power())
                .min()
                .unwrap_or(4);
            let mut max_diff = 0_f64;
            let mut compared = 0;
            let zero = [[C64::default(); 3]; 16];
            for order in first..=4 {
                for m in 0..exact.masters.len() {
                    let a = exact.row(order, m).unwrap_or(&zero);
                    let b = modular.row(order, m).unwrap_or(&zero);
                    for (u, v) in a.iter().flatten().zip(b.iter().flatten()) {
                        max_diff = max_diff.max(norm(*u - *v) / (1. + norm(*u)));
                        compared += 1;
                    }
                }
            }
            if modular.table_target_count() == 0 || max_diff > 1e-12 {
                return Err(format!(
                    "table covers {} used targets; max weight diff {max_diff}",
                    modular.table_target_count()
                ));
            }
            let verified = modular.verify_table()?;
            println!(
                "{}",
                json!({"channel":channel,"point_index":archived_index,"table_read_s":table_read_s,"scope":scope,"graphs":selected.len(),"ordered_masters":exact.masters.len(),"reconstructed_targets_used":modular.table_target_count(),"fallback_targets":modular.exact_target_count(),"local_master_maps":modular.table_local_master_count(),"exact_rational_rows_verified":verified,"complex_weights_compared":compared,"physical_complex_weights_compared":if channel==Channel::Qqbar{compared/3*2}else{compared},"largest_scaled_difference":max_diff,"exact_reduction_s":exact_s,"modular_reduction_s":modular_s,"elapsed_s":start.elapsed().as_secs_f64()})
            );
            continue;
        }
        if matches!(mode.as_str(), "manifest-qq" | "manifest-gg") {
            if (channel == Channel::Gg) != (mode == "manifest-gg") {
                continue;
            }
            use pp_tth::numerator::Coordinate;
            use std::collections::{BTreeMap, BTreeSet};
            let graphs = generate_diagrams(channel, 1, model.clone())?;
            let mut inputs = BTreeMap::new();
            for g in &graphs.diagrams {
                let w = HelicityTargets::from_diagram(g, channel, &p)?;
                let coords = w.coordinates.map(|c| match c {
                    Coordinate::Propagator(i) => i as i16,
                    Coordinate::Isp(i) => -1 - i as i16,
                });
                inputs
                    .entry((w.family, coords))
                    .or_insert_with(BTreeSet::new)
                    .extend(w.terms.into_keys());
            }
            let b = BankPoint::from_point(&p).map_err(|e| e.to_string())?;
            let families=inputs.into_iter().map(|((family,coordinates),targets)| json!({"family":family,"coordinates":coordinates.map(|i|if i>=0{json!({"propagator":i})}else{json!({"isp":-1-i})}),"targets":targets})).collect::<Vec<_>>();
            let manifest = json!({"channel":channel, "point":{"id":format!("one-loop-probes-{archived_index}"),"chart":["h","s","t13","t14","t23","t24"],
                "coordinates":std::iter::once(b.higgs_mass_squared).chain(b.coordinates).map(|v|v.to_string()).collect::<Vec<_>>()}, "families":families});
            let output = std::env::args()
                .nth(2)
                .ok_or("target manifest requires a JSON output filename")?;
            std::fs::write(
                output,
                serde_json::to_vec(&manifest).map_err(|e| e.to_string())?,
            )
            .map_err(|e| e.to_string())?;
            continue;
        }
        if matches!(mode.as_str(), "reused-qq" | "reused-gg") {
            if (channel == Channel::Gg) != (mode == "reused-gg") {
                continue;
            }
            let start = Instant::now();
            let graphs = generate_diagrams(channel, 1, model.clone())?;
            let generation_s = start.elapsed().as_secs_f64();
            let points = (0..5).map(physical_point).collect::<Result<Vec<_>, _>>()?;
            let mut times = [0.; 5];
            let mut errors = [0_f64; 5];
            let mut training = [0; 5];
            let mut holdout = [0; 5];
            let mut compile_s = 0.;
            for diagram in &graphs.diagrams {
                let start = Instant::now();
                let projector = DiagramProjector::new(diagram, channel)?;
                compile_s += start.elapsed().as_secs_f64();
                for (i, p) in points.iter().enumerate() {
                    let start = Instant::now();
                    let w = projector.at(p)?;
                    times[i] += start.elapsed().as_secs_f64();
                    errors[i] = errors[i].max(w.check.largest_scaled_error);
                    training[i] += 2 * w.check.training_points_per_dimension;
                    holdout[i] += w.check.held_out_points;
                }
            }
            println!(
                "{}",
                json!({"channel":channel,"graphs":graphs.diagrams.len(),"point_indices":[0,1,2,3,4],
                "graph_generation_s":generation_s,"reusable_network_compilation_s":compile_s,"point_projection_s":times,
                "training_sites":training,"holdouts":holdout,"largest_numerator_residual":errors})
            );
            continue;
        }
        if matches!(mode.as_str(), "matrix-qq" | "matrix-gg") {
            if (channel == Channel::Gg) != (mode == "matrix-gg") {
                continue;
            }
            let start = Instant::now();
            let graphs = generate_diagrams(channel, 1, model.clone())?;
            let generation_s = start.elapsed().as_secs_f64();
            let start = Instant::now();
            let families = graphs
                .diagrams
                .iter()
                .map(|g| route_diagram(g).map(|r| r.family))
                .collect::<Result<Vec<_>, _>>()?;
            let catalog = SectorCatalog::from_families(families);
            let projections = graphs
                .diagrams
                .iter()
                .map(|g| DiagramProjector::new(g, channel))
                .collect::<Result<Vec<_>, _>>()?;
            let preparation_s = start.elapsed().as_secs_f64();
            let point_count = std::env::args()
                .nth(2)
                .as_deref()
                .unwrap_or("2")
                .parse::<usize>()
                .map_err(|e| e.to_string())?;
            if !(1..=5).contains(&point_count) {
                return Err("matrix point count must be between 1 and 5".into());
            }
            for point_id in 0..point_count {
                let point = physical_point(point_id)?;
                let start = Instant::now();
                let mut bank = MasterProjection::new(&catalog, &point, 4)?;
                let ibp_setup_s = start.elapsed().as_secs_f64();
                let mut projection_s = 0.;
                let mut reduction_s = 0.;
                let mut samples = 0;
                let mut heldout = 0;
                for graph in &projections {
                    let start = Instant::now();
                    let weights = graph.at(&point)?;
                    projection_s += start.elapsed().as_secs_f64();
                    samples += 2 * weights.check.training_points_per_dimension;
                    heldout += weights.check.held_out_points;
                    let start = Instant::now();
                    bank.add(&weights)?;
                    reduction_s += start.elapsed().as_secs_f64();
                }
                println!(
                    "{}",
                    json!({"point_index":point_id,"channel":channel,"diagrams":bank.graphs,"masters":bank.masters.len(),
                    "generation_seconds":generation_s,"offline_networks_and_catalog_seconds":preparation_s,"ibp_setup_seconds":ibp_setup_s,
                    "point_helicity_target_seconds":projection_s,"point_ibp_and_master_weight_seconds":reduction_s,
                    "D5_D6_training_sites":samples,"D7_validation_sites":heldout,"worst_numerator_residual":bank.largest_numerator_check,
                    "unique_targets":bank.unique_target_count(),"lowest_weight_power":bank.first_weight_power(),"last_weight_power":4,
                    "column_valuations":bank.masters.iter().enumerate().map(|(i,key)| {
                        let power=bank.first_power_for_master(i);
                        let largest=power.and_then(|n|bank.row(n,i)).map(|v|v.iter().flatten().copied().map(norm).fold(0.0,f64::max));
                        let absolute=power.and_then(|n|bank.weight_term_sum(n,i)).map(|v|v.iter().flatten().copied().fold(0.0,f64::max));
                        let finite=bank.row(0,i).map(|v|v.iter().flatten().copied().map(norm).fold(0.0,f64::max));
                        json!({"column":i, "sector":key, "first_power":power, "largest_leading_coefficient":largest,"largest_leading_absolute_term_sum":absolute,"largest_finite_coefficient":finite})
                    }).collect::<Vec<_>>()})
                );
            }
            continue;
        }
        if (mode == "weights-qq" || mode == "light-master") && channel != Channel::Qqbar {
            continue;
        }
        if mode == "weights-gg" && channel != Channel::Gg {
            continue;
        }
        if mode == "light-master" {
            let graphs = generate_diagrams(channel, 1, model.clone())?;
            let mut light = vec![];
            for g in &graphs.diagrams {
                let r = route_diagram(g)?;
                let cycle: Vec<_> = r.edges.iter().filter(|e| e.slot.is_some()).collect();
                if cycle.len() == 2 && cycle.iter().all(|e| e.pdg.abs() == 1) {
                    light.push((g, r.family));
                }
            }
            let catalog = SectorCatalog::from_families(light.iter().map(|(_, f)| f.clone()));
            let mut master = MasterProjection::new(&catalog, &p, 4)?;
            let start = Instant::now();
            for (g, _) in &light {
                master.add(&HelicityTargets::from_diagram(g, channel, &p)?)?;
            }
            if light.len() != 2 || master.masters.len() != 1 {
                return Err("unexpected light-quark sector or reference basis".into());
            }
            let born = QqBorn::from_point(&p)?
                .helicities
                .map(|v| [v.amplitude * p.top_mass(), C64::default(), C64::default()]);
            // The raw coefficient is −T_F times the transverse-loop weight,
            // owing to the measured native tree phase −i and loop measure i.
            let coefficients = [2. / 3., -2. / 9., -4. / 27., -8. / 81., -16. / 243.];
            let mut checks = vec![];
            for (order, c) in coefficients.into_iter().enumerate() {
                let row = master
                    .row(order as i32, 0)
                    .ok_or_else(|| format!("missing coefficient at ε^{order}"))?;
                checks.push(json!({"epsilon_power":order,"scaled_difference":comparison(row,&born,C64::new(c,0.))}));
            }
            println!(
                "{}",
                json!({"channel":channel,"graphs":master.graphs,"masters":master.masters.len(),
                "scalar_targets":master.unique_target_count(),"lowest_weight_power":master.first_weight_power(),"elapsed_s":start.elapsed().as_secs_f64(),
                "largest_numerator_holdout_error":master.largest_numerator_check,"checks":checks})
            );
            continue;
        }
        if mode == "tree" {
            let graphs = generate_diagrams(channel, 0, model.clone())?;
            let mut sum = [[C64::default(); 3]; 16];
            let mut ward = [[[C64::default(); 3]; 16]; 2];
            let mut colour_residual = 0.0_f64;
            let wave = ExternalStates::from_point(channel, &p)?;
            let start = Instant::now();
            for g in &graphs.diagrams {
                let kernel = GraphContraction::new(g, channel, 4)?;
                let m = kernel.evaluate(&p, &[0.; 4])?;
                let colours = match channel {
                    Channel::Gg => [1, 3, 1, 2],
                    Channel::Qqbar => [1, 1, 1, 1],
                };
                let basis = match channel {
                    Channel::Gg => gg_colour_components(colours)?,
                    Channel::Qqbar => {
                        let [a, b] = qqbar_colour_components(colours)?;
                        [a, b, C64::default()]
                    }
                };
                let fixed = kernel.at_colour(&p, &[0.; 4], colours)?;
                for h in 0..16 {
                    for c in 0..3 {
                        sum[h][c] += m[h][c];
                    }
                    let reconstructed = (0..3)
                        .map(|c| m[h][c] * basis[c])
                        .fold(C64::default(), |a, b| a + b);
                    colour_residual = colour_residual.max(norm(fixed[h] - reconstructed));
                }
                if channel == Channel::Gg {
                    for leg in 0..2 {
                        let mut states = [wave.beam1, wave.beam2, wave.top_bar, wave.antitop];
                        let momentum =
                            p.momenta()[leg].map(|v| C64::new(v / p.momenta()[leg][0], 0.));
                        states[leg] = [momentum; 2];
                        let w = kernel.evaluate_with_states(&p, &[0.; 4], &states)?;
                        for h in 0..16 {
                            for a in 0..3 {
                                ward[leg][h][a] += w[h][a];
                            }
                        }
                    }
                }
            }
            let analytic = match channel {
                Channel::Qqbar => QqBorn::from_point(&p)?
                    .helicities
                    .map(|h| [h.amplitude, C64::default(), C64::default()]),
                Channel::Gg => GgBorn::from_point(&p)?
                    .helicities
                    .map(|h| [h.amplitudes[0], h.amplitudes[1], C64::default()]),
            };
            let i = C64::new(0., 1.);
            let amplitude_scale = analytic
                .iter()
                .flatten()
                .copied()
                .map(norm)
                .fold(0., f64::max);
            let ward = ward.map(|v| {
                v.iter().flatten().copied().map(norm).fold(0., f64::max) / amplitude_scale
            });
            let difference = comparison(&sum, &analytic, -i);
            if difference > 1e-10
                || colour_residual / amplitude_scale > 1e-10
                || ward.iter().any(|&v| v > 1e-10)
            {
                return Err(format!("failed tree check for {channel:?}"));
            }
            println!(
                "{}",
                json!({"channel":channel,"graphs":graphs.diagrams.len(),"helicities":16,
                "seconds":start.elapsed().as_secs_f64(),"native":sum[5],"analytic":analytic[5],
                "tree_phase":"-i","scaled_tree_residual":difference,"per_graph_fixed_colour_residual":colour_residual/amplitude_scale,
                "gluon_ward_residuals":(channel==Channel::Gg).then_some(ward)})
            );
        } else if matches!(
            mode.as_str(),
            "loop" | "all" | "weights" | "weights-all" | "weights-qq" | "weights-gg"
        ) {
            let graphs = generate_diagrams(channel, 1, model.clone())?;
            let mut used_vertex = false;
            for g in &graphs.diagrams {
                let r = route_diagram(g)?;
                let cycle: Vec<_> = r
                    .edges
                    .iter()
                    .filter(|e| e.slot.is_some())
                    .map(|e| e.pdg.abs())
                    .collect();
                let vertex = channel == Channel::Qqbar
                    && !used_vertex
                    && cycle.len() == 3
                    && cycle.iter().filter(|&&v| v == 6).count() == 2;
                if !matches!(
                    mode.as_str(),
                    "all" | "weights-all" | "weights-qq" | "weights-gg"
                ) && !vertex
                    && !((channel == Channel::Qqbar && r.name == "D10")
                        || (channel == Channel::Gg && r.name == "D099"))
                {
                    continue;
                }
                used_vertex |= vertex;
                let start = Instant::now();
                if mode.starts_with("weights") {
                    let weights = HelicityTargets::from_diagram(g, channel, &p)?;
                    println!(
                        "{}",
                        json!({"channel":channel,"graph":r.name,"id":r.id,"cycle":cycle,
                        "total_seconds":start.elapsed().as_secs_f64(),"tensor_rank":weights.check.rank,
                        "samples_D5":weights.check.training_points_per_dimension,"samples_D6":weights.check.training_points_per_dimension,
                        "D7_holdout":weights.check.held_out_points,"D7_worst_scaled_error":weights.check.largest_scaled_error,
                        "scalar_targets":weights.terms.len()})
                    );
                    continue;
                }
                let mut at = vec![];
                let mut metrics = vec![];
                for d in [5, 6, 7] {
                    let plan_start = Instant::now();
                    let program = GraphContraction::new(g, channel, d)?;
                    let plan_s = plan_start.elapsed().as_secs_f64();
                    let mut k = vec![0.; d];
                    k[..5].copy_from_slice(&[43., -19., 8., 23., 7.]);
                    let eval_start = Instant::now();
                    let m = program.evaluate(&p, &k)?;
                    let eval_s = eval_start.elapsed().as_secs_f64();
                    let colours = match channel {
                        Channel::Qqbar => [1, 1, 1, 1],
                        Channel::Gg => [1, 3, 1, 2],
                    };
                    let fixed = program.at_colour(&p, &k, colours)?;
                    let colour = match channel {
                        Channel::Qqbar => {
                            let [x, y] = qqbar_colour_components(colours)?;
                            [x, y, C64::default()]
                        }
                        Channel::Gg => gg_colour_components(colours)?,
                    };
                    let max = m.iter().flatten().copied().map(norm).fold(1e-100, f64::max);
                    let err = m
                        .iter()
                        .zip(fixed)
                        .map(|(row, v)| {
                            norm(
                                (0..3)
                                    .map(|i| row[i] * colour[i])
                                    .fold(C64::default(), |a, b| a + b)
                                    - v,
                            ) / max
                        })
                        .fold(0., f64::max);
                    metrics.push(json!({"D":d,"plan_seconds":plan_s,"evaluation_seconds":eval_s,"unused_colour_residual":err}));
                    at.push(m);
                }
                let pred = std::array::from_fn(|h| {
                    std::array::from_fn(|c| at[1][h][c] * 2. - at[0][h][c])
                });
                println!(
                    "{}",
                    json!({"channel":channel,"graph":r.name,"id":r.id,"cycle":cycle,
                    "total_seconds":start.elapsed().as_secs_f64(),"metrics":metrics,"linear_D_holdout_relative":comparison(&pred,&at[2],C64::new(1.,0.)),
                    "fixed_canonical_K":[43.,-19.,8.,23.,7.],"D5_h5":at[0][5]})
                );
            }
        } else {
            return Err("choose tree, loop, all, weights, or weights-all".into());
        }
    }
    Ok(())
}
