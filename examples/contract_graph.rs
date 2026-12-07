use pp_tth::amplitude::{
    C64, ExternalStates, GgBorn, QqBorn, gg_colour_components, qqbar_colour_components,
};
use pp_tth::contraction::{
    ColourHelicities, DiagramProjector, GraphContraction, HelicityTargets, MasterProjection,
};
use pp_tth::families::{Channel, generate_diagrams, route_diagram, tt_h_model};
use pp_tth::kinematics::PhaseSpacePoint;
use pp_tth::master_bank::SectorCatalog;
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
    let p = physical_point(0)?;
    let model = tt_h_model()?;
    for channel in [Channel::Qqbar, Channel::Gg] {
        if matches!(mode.as_str(),"reused-qq"|"reused-gg"){
            if (channel==Channel::Gg)!=(mode=="reused-gg"){continue;}
            let start=Instant::now();
            let graphs=generate_diagrams(channel,1,model.clone())?;
            let generation_s=start.elapsed().as_secs_f64();
            let points=(0..5).map(physical_point).collect::<Result<Vec<_>,_>>()?;
            let mut times=[0.;5];let mut errors=[0_f64;5];let mut training=[0;5];let mut holdout=[0;5];let mut compile_s=0.;
            for diagram in &graphs.diagrams{
                let start=Instant::now();let projector=DiagramProjector::new(diagram,channel)?;
                compile_s+=start.elapsed().as_secs_f64();
                for (i,p) in points.iter().enumerate(){
                    let start=Instant::now();let w=projector.at(p)?;times[i]+=start.elapsed().as_secs_f64();
                    errors[i]=errors[i].max(w.check.largest_scaled_error);training[i]+=2*w.check.training_points_per_dimension;holdout[i]+=w.check.held_out_points;
                }
            }
            println!("{}",json!({"channel":channel,"graphs":graphs.diagrams.len(),"point_indices":[0,1,2,3,4],
                "graph_generation_s":generation_s,"reusable_network_compilation_s":compile_s,"point_projection_s":times,
                "training_sites":training,"holdouts":holdout,"largest_numerator_residual":errors}));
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
            for point_id in 0..=1 {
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
                    "unique_targets":bank.unique_target_count(),"lowest_weight_power":bank.first_weight_power(),"last_weight_power":4})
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
