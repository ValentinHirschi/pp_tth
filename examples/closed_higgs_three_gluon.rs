//! Native closed-top Hggg box, its one-loop Ward completion, and light
//! vacuum and proper-vertex insertions on the same generated parents.
//! cargo run --release --example closed_higgs_three_gluon -- [physical|ward|controls|all]
//!     [published scalar directory] [native two-loop inventory.json]
#[path = "closed_higgs_three_gluon/box_current.rs"]
mod box_current;
#[path = "closed_higgs_three_gluon/coefficients.rs"]
mod coefficients;
#[path = "closed_higgs_three_gluon/collier_check.rs"]
mod collier_check;
#[path = "closed_higgs_three_gluon/controls.rs"]
mod controls;
#[allow(dead_code)]
#[path = "support/full_comparison.rs"]
mod full_comparison;
#[path = "closed_higgs_three_gluon/graphs.rs"]
mod graphs;
#[path = "closed_higgs_three_gluon/light_triangle.rs"]
mod light_triangle;
#[path = "closed_higgs_three_gluon/masked.rs"]
mod masked;
#[path = "support/massless_bubble.rs"]
mod massless_bubble;
#[allow(dead_code)]
#[path = "support/ordered_scalar_bank.rs"]
mod ordered_scalar_bank;
#[path = "closed_higgs_three_gluon/public.rs"]
mod public;
#[path = "closed_higgs_three_gluon/sewing.rs"]
mod sewing;

use coefficients::{
    Amplitude, add, bubbles, empty, interference, max_norm, max_octet, norm, octet, product, series,
};
use graphs::{Bridge, Class, Parents};
use pp_tth::{
    amplitude::{C64, GgBorn},
    families::ScalarSector,
    kinematics::PhaseSpacePoint,
    master_bank::PublishedBoundary,
    renormalization::{PoleOperator, TopCoupling, UvCounterterms},
};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{array, path::Path, time::Instant};
use symbolica_amflow::LaurentExpansion;

struct Inputs {
    point: PhaseSpacePoint,
    born: GgBorn,
    keys: Vec<ScalarSector>,
    source: Vec<LaurentExpansion>,
    source_variations: Vec<Vec<LaurentExpansion>>,
    source_hashes: Value,
    independent: Vec<LaurentExpansion>,
    virtualities: [f64; 4],
}

fn frozen_keys() -> Result<Vec<ScalarSector>, String> {
    let manifest: Value = serde_json::from_str(include_str!("../benchmarks/master-bank-keys.json"))
        .map_err(|e| e.to_string())?;

    serde_json::from_value(manifest["gg"].clone()).map_err(|e| e.to_string())
}

impl Inputs {
    fn new(directory: &Path) -> Result<Self, String> {
        let (at, point) = full_comparison::published_event()?;
        let born = GgBorn::from_point(&point)?;
        let keys = frozen_keys()?;
        let source = PublishedBoundary::load(directory, &keys, 2).map_err(|e| e.to_string())?;
        if source.point.coordinates != at.coordinates
            || source.point.higgs_mass_squared != at.higgs_mass_squared
        {
            return Err("published scalar source and external momenta differ".into());
        }
        let independent = ordered_scalar_bank::OrderedBank::load(Path::new("benchmarks/oracle"))?
            .series("authors", "gg", &keys)?;
        let virtualities = sewing::virtualities(&born);
        let [_, _, r1, r2] = virtualities;
        if virtualities[0] <= 4. || virtualities[1] <= 4. || r1 >= 0. || r2 >= 0. {
            return Err(format!("unexpected physical sheet {virtualities:?}"));
        }
        let source_variations = (0..8)
            .map(|i| source.leave_one_out_series(i).map_err(|e| e.to_string()))
            .collect::<Result<_, _>>()?;
        let mut source_hashes = serde_json::Map::new();
        for file in ["config", "calc.wl", "results"] {
            let contents = std::fs::read(directory.join(file)).map_err(|e| e.to_string())?;
            source_hashes.insert(
                file.into(),
                json!(format!("{:x}", Sha256::digest(contents))),
            );
        }
        Ok(Self {
            point,
            born,
            keys,
            source: source.ordered,
            source_variations,
            source_hashes: Value::Object(source_hashes),
            independent,
            virtualities,
        })
    }
}

fn spin_series(data: &Inputs, values: &Amplitude) -> Value {
    let ratios = values.map(|row| interference(&data.born, &row));
    let a: Vec<_> = data
        .born
        .helicities
        .iter()
        .enumerate()
        .map(|(i, h)| {
            json!({"helicity":h.helicities,"commutator_coefficient":values.map(|row| octet(row[i])),
        "signed_born_interference":ratios.map(|r|r[i])})
        })
        .collect();
    json!({"spin_sum":ratios.map(|r|r[16]),"helicities":a})
}

fn madloop(
    point: &str,
    born: &GgBorn,
    finite: &pp_tth::contraction::ColourHelicities,
    mixed_pole: Option<&pp_tth::contraction::ColourHelicities>,
) -> Result<Value, String> {
    let full = interference(born, finite);
    let mixed = mixed_pole.map(|rows| interference(born, rows));
    let light_pole = -0.5 / (12. * std::f64::consts::PI.powi(2));
    let csv = include_str!("../benchmarks/oracle/two_loop_gg/closed_higgs_colours.csv");
    let headers: Vec<_> = csv
        .lines()
        .next()
        .ok_or("empty closed-Higgs control")?
        .split(',')
        .collect();
    let col = |name: &str| {
        headers
            .iter()
            .position(|&s| s == name)
            .ok_or_else(|| format!("missing {name}"))
    };
    let (r, i) = (
        col("finite_closed_antisymmetric_re")?,
        col("finite_closed_antisymmetric_im")?,
    );
    let mut served = [false; 17];
    let count = if mixed.is_some() { 2 } else { 1 };
    let mut absolute = vec![0_f64; count];
    let mut relative = vec![0_f64; count];
    let mut records = Vec::new();
    for line in csv.lines().skip(1) {
        let fields: Vec<_> = line.split(',').collect();
        if fields[0] != point {
            continue;
        }
        let h = if fields[1] == "sum" {
            16
        } else {
            born.helicities
                .iter()
                .position(|x| {
                    x.helicities
                        .map(|v| if v < 0 { '-' } else { '+' })
                        .iter()
                        .collect::<String>()
                        == fields[1]
                })
                .ok_or("unknown MadLoop helicity")?
        };
        if served[h] {
            return Err("duplicate MadLoop helicity".into());
        }
        served[h] = true;
        let parse = |index: usize| fields[index].parse::<f64>().map_err(|e| e.to_string());
        let want = C64::new(parse(r)?, parse(i)?);
        let mut delta = vec![full[h] - want];
        if let Some(m) = &mixed {
            delta.push(m[h] - want * light_pole);
        }
        let reference = [want, want * light_pole];
        for n in 0..count {
            absolute[n] = absolute[n].max(norm(delta[n]));
            relative[n] = relative[n].max(norm(delta[n]) / norm(reference[n]).max(1e-24));
        }
        records.push(json!({"helicity":fields[1],"madloop_one_loop_finite":want,"native_one_loop_minus_madloop":delta[0],"two_loop_pole_minus_universal_madloop":delta.get(1)}));
    }
    if !served.into_iter().all(|x| x) || relative.iter().any(|r| *r > 1e-6) {
        return Err(format!(
            "signed one-loop MadLoop or universal mixed pole discrepancy: {absolute:?}/{relative:?}"
        ));
    }
    Ok(
        json!({"matched_helicities_and_sum":17,"max_absolute_one_two_loop":absolute,"max_relative_one_two_loop":relative,"rows":records}),
    )
}

fn run(parents: &Parents, data: &Inputs, ward: Option<usize>) -> Result<Value, String> {
    let start = Instant::now();
    let light = bubbles(data.virtualities)?;
    let sewing = sewing::Sewing::new(&data.born, ward, Some("authors"))?;
    let mut all = empty();
    let mut hard_from_finite = empty()[0];
    let mut dressed = empty();
    let mut light_triangles = empty();
    let mut dressed_by_bridge = array::from_fn::<_, 4, _>(|_| empty());
    let mut records = Vec::new();
    let mut largest_piece = [0_f64; 5];
    let mut all_independent = empty();
    let mut varied: Vec<_> = if ward.is_none() {
        (0..data.source_variations.len()).map(|_| empty()).collect()
    } else {
        Vec::new()
    };
    for (class, programs) in parents.groups() {
        let graph_start = Instant::now();
        let projection = parents.project(*class, &data.point, &data.keys, 3, ward)?;
        let a = series(&projection, &data.source, data.point.top_mass(), 1)?;
        let b = series(&projection, &data.independent, data.point.top_mass(), 0)?;
        let scalar_error_by_order: Vec<_> = a
            .scalar_abs_error
            .iter()
            .map(|row| row.iter().flatten().copied().fold(0., f64::max))
            .collect();
        let roundoff_by_order: Vec<_> = a
            .numerator_roundoff_sensitivity
            .iter()
            .map(|row| row.iter().flatten().copied().fold(0., f64::max))
            .collect();
        let values: Amplitude = a
            .coefficients
            .try_into()
            .map_err(|_| "wrong one-loop window")?;
        let direct_hard = sewing.hard_parent(*class, &values[3], &light)?;
        for (sum, z) in hard_from_finite
            .iter_mut()
            .flatten()
            .zip(direct_hard.iter().flatten())
        {
            *sum += *z;
        }
        for (o, (l, r)) in values.iter().zip(&b.coefficients).enumerate() {
            for h in 0..16 {
                for c in 0..3 {
                    all_independent[o][h][c] += r[h][c];
                    let error = norm(l[h][c] - r[h][c]);
                    if error > 5e-10 * (1. + norm(l[h][c])) {
                        return Err(format!(
                            "ancillary/OneLOop discrepancy {class:?}, ε^{}, helicity {h}, colour {c}: {error:e}",
                            o as i32 - 3
                        ));
                    }
                }
            }
        }
        let scalar_difference = b
            .coefficients
            .iter()
            .zip(&values)
            .flat_map(|(l, r)| {
                l.iter()
                    .flatten()
                    .zip(r.iter().flatten())
                    .map(|(x, y)| norm(*x - *y))
            })
            .fold(0., f64::max);
        let other_colour = values
            .iter()
            .flat_map(|rows| rows.iter())
            .map(|v| norm((v[0] + v[1]) * 0.5).max(norm(v[2])))
            .fold(0., f64::max);
        let heavy_on_shell_ward = matches!(
            (class, ward),
            (
                Class::Triangle(Bridge::R1) | Class::Compton(Bridge::R1),
                Some(0)
            ) | (
                Class::Triangle(Bridge::R2) | Class::Compton(Bridge::R2),
                Some(1)
            )
        );
        let finite_scale = if heavy_on_shell_ward {
            // All coefficients of this Ward projection vanish. Its own
            // epsilon^0/epsilon^1 cannot normalize its numerical residuals.
            // Use the same graphs, event and physical external polarizations.
            let physical = parents.project(*class, &data.point, &data.keys, 3, None)?;
            let real = series(&physical, &data.source, data.point.top_mass(), 1)?;
            let scale = max_norm(&real.coefficients[3]).max(max_norm(&real.coefficients[4]));
            if scale == 0. || values.iter().map(max_norm).fold(0., f64::max) > 2e-7 * scale {
                return Err(format!(
                    "unresolved Hgg transversality for {class:?}, physical scale {scale:e}"
                ));
            }
            scale
        } else {
            max_norm(&values[3]).max(max_norm(&values[4])).max(1e-12)
        };
        if !matches!(class, Class::Compton(_)) && other_colour > 5e-9 * finite_scale {
            return Err(format!(
                "unexpected colour outside the commutator in {class:?}, absolute {other_colour:e}"
            ));
        }
        let leading = values[..3].iter().map(max_norm).fold(0., f64::max);
        if leading > 5e-8 * finite_scale {
            return Err(format!(
                "unexpected pole in massive parent {class:?}, {leading:e} vs scale {finite_scale:e}"
            ));
        }
        let holdout = projection.numerator_accuracy(1e-8)?;
        if !holdout.meets_requested_tolerance {
            return Err(format!(
                "native numerator holdout failed in {class:?}: {holdout:?}"
            ));
        }
        let mut mixed = empty();
        for bridge in class.bubbles() {
            let term = product(&values, &light[bridge.index()]);
            add(&mut mixed, &term);
            add(&mut dressed_by_bridge[bridge.index()], &term);
        }
        add(&mut all, &values);
        add(&mut dressed, &mixed);
        for (i, rows) in values.iter().enumerate() {
            largest_piece[i] = largest_piece[i].max(max_octet(rows));
        }
        let columns: Vec<_> = data
            .keys
            .iter()
            .enumerate()
            .filter_map(|(i, key)| {
                projection.first_power_for_master(i).map(
                    |first| json!({"column":i,"lines":key.masses.len(),"first_weight_power":first}),
                )
            })
            .collect();
        let mut record = json!({"class":format!("{class:?}"),"parents":programs.iter().map(|v|&v.0).collect::<Vec<_>>(),
            "master_columns":columns,"unique_targets":projection.unique_target_count(),
            "numerator_holdout":holdout,"ancillary_vs_independent_through_finite_max_abs":scalar_difference,
            "other_colour_max_abs_all_orders":other_colour,"max_abs_one_loop_poles":leading,
            "physical_scale_for_null_Ward":heavy_on_shell_ward.then_some(finite_scale),
            "max_propagated_massive_scalar_abs_error":scalar_error_by_order,
            "max_numerator_roundoff_sensitivity":roundoff_by_order,
            "largest_one_loop_commutator_per_order":values.map(|v|max_octet(&v)),"seconds":graph_start.elapsed().as_secs_f64()});
        if let Class::Triangle(bridge) = class {
            let (vertex, diagnostics) = sewing.evaluate(*bridge, &values)?;
            record["light_triangle_diagnostics"] = diagnostics;
            if ward.is_none() {
                record["light_triangle_dressed"] = spin_series(data, &vertex);
            }
            add(&mut light_triangles, &vertex);
        }
        for (out, source) in varied.iter_mut().zip(&data.source_variations) {
            let raw = series(&projection, source, data.point.top_mass(), 1)?;
            let values: Amplitude = raw
                .coefficients
                .try_into()
                .map_err(|_| "wrong coherent variation Laurent window")?;
            for b in class.bubbles() {
                add(out, &product(&values, &light[b.index()]));
            }
            if let Class::Triangle(b) = class {
                add(out, &sewing.evaluate(*b, &values)?.0);
            }
        }
        if ward.is_none() {
            if *class == Class::Box {
                record["six_box_madloop"] =
                    box_current::compare("authors", &data.born, &values[1..4])?;
                record["proper_Hggg_transverse_vector_eps_0_1"] = json!([
                    box_current::transverse(&data.born, &values[3])?,
                    box_current::transverse(&data.born, &values[4])?
                ]);
            }
            record["one_loop"] = spin_series(data, &values);
            record["bubble_dressed"] = spin_series(data, &mixed);
        }
        records.push(record);
    }
    let ward_test: Vec<_> = [3, 4]
        .iter()
        .map(|&i| max_octet(&all[i]) / largest_piece[i].max(1e-30))
        .collect();
    if ward.is_some() && ward_test.iter().any(|r| *r > 2e-7 || !r.is_finite()) {
        return Err(format!(
            "one-loop Ward identity for beam {ward:?} failed: {ward_test:?}"
        ));
    }
    let mut complete = dressed;
    add(&mut complete, &light_triangles);
    // This H-on-closed-top amplitude first occurs at y_Htt g_s^4.
    // Its one-loop coupling counterterm is twice the light-flavour part
    // for y_Htt g_s^2 Born. Light on-shell external residues are scaleless,
    // and no one-loop light mass or Yukawa counterterm exists here.
    let mt = data.point.top_mass();
    let uv = |flavours| {
        UvCounterterms::new(
            pp_tth::families::Channel::Gg,
            mt,
            mt * mt,
            flavours,
            TopCoupling::Decoupled,
        )
    };
    let (one, zero) = (uv(1)?, uv(0)?);
    let counterterm = 2. * (one.born[1] - zero.born[1]);
    let mut renormalized = complete;
    let unit = [C64::new(1., 0.), C64::new(-1., 0.)];
    let ir = |flavours| PoleOperator::new(&data.point, mt * mt, flavours).map(|op| op.gg(unit));
    let (ir_one, ir_zero) = (ir(1)?, ir(0)?);
    let infrared = octet(array::from_fn(|c| ir_one.single[c] - ir_zero.single[c]));
    let mut hard = complete;
    for n in 0..5 {
        for h in 0..16 {
            for c in 0..3 {
                renormalized[n][h][c] += all[n][h][c] * counterterm;
                hard[n][h][c] = renormalized[n][h][c] - all[n][h][c] * infrared;
            }
        }
    }
    let mixed_ward: [f64; 2] = array::from_fn(|i| {
        max_octet(&complete[3 + i])
            / max_octet(&light_triangles[3 + i])
                .max(max_octet(&dressed[3 + i]))
                .max(1e-30)
    });
    if ward.is_some() && mixed_ward.iter().any(|r| *r > 2e-7 || !r.is_finite()) {
        return Err(format!(
            "38-graph mixed Ward identity for beam {ward:?} failed: {mixed_ward:?}; bubble and triangle values {:?}/{:?}",
            dressed.map(|v| max_octet(&v)),
            light_triangles.map(|v| max_octet(&v))
        ));
    }
    let diff = all_independent[..4]
        .iter()
        .zip(&all[..4])
        .flat_map(|(l, r)| {
            l.iter()
                .flatten()
                .zip(r.iter().flatten())
                .map(|(x, y)| norm(*x - *y))
        })
        .fold(0., f64::max);
    let mut out = json!({"ward_beam":ward.map(|i|i+1),"groups":records,"seconds":start.elapsed().as_secs_f64(),
        "one_loop_max_abs_commutator":all.map(|v|max_octet(&v)),
        "full_one_loop_over_largest_class_epsilon_0_1":ward_test,
        "full_one_loop_independent_scalar_max_abs_through_finite":diff,
        "bubble_sum_max_abs_commutator":dressed.map(|v|max_octet(&v)),
        "light_triangle_max_abs_commutator":light_triangles.map(|v|max_octet(&v)),
        "complete_two_loop_max_abs_commutator":complete.map(|v|max_octet(&v)),
        "complete_two_loop_over_largest_of_bubbles_or_triangles_eps_m1_0":mixed_ward});
    if ward.is_none() {
        out["one_loop_sum"] = spin_series(data, &all);
        out["all_bubbles"] = spin_series(data, &dressed);
        out["all_light_triangles"] = spin_series(data, &light_triangles);
        out["complete_mixed_commutator"] = spin_series(data, &complete);
        out["renormalized_mixed_commutator"] = spin_series(data, &renormalized);
        out["msbar_counterterm_residue_per_light_flavour"] = json!(counterterm);
        out["minimal_ir_subtracted_mixed_commutator"] = spin_series(data, &hard);
        let hard_difference = hard_from_finite
            .iter()
            .zip(&hard[4])
            .map(|(x, y)| norm(octet(*x) - octet(*y)))
            .fold(0., f64::max);
        let hard_scale = max_octet(&hard_from_finite).max(1e-30);
        if hard_difference > 2e-7 * hard_scale {
            return Err(format!(
                "finite-only vs full Laurent hard discrepancy {hard_difference:e}/{hard_scale:e}"
            ));
        }
        out["hard_finite_without_positive_massive_orders_max_abs_difference"] =
            json!(hard_difference);
        out["minimal_ir_residue_per_light_flavour"] = json!(infrared);
        let ir_test = max_octet(&hard[3]) / max_octet(&renormalized[3]).max(1e-30);
        if ir_test > 2e-7 {
            return Err(format!(
                "unresolved pole after minimal IR subtraction {ir_test:e}"
            ));
        }
        out["hard_pole_residual_over_renormalized_pole"] = json!(ir_test);
        let response:Vec<_>=varied.iter().enumerate().map(|(i,var)| {
            let shifts:Vec<_>=[3,4].into_iter().map(|n| {
                let x=interference(&data.born,&complete[n]);
                let y=interference(&data.born,&var[n]);
                let by_helicity:Vec<_>=x.iter().zip(y).map(|(x,y)|norm(*x-y)).collect();
                json!({"max_abs":by_helicity.iter().copied().fold(0.,f64::max),"spin_sum_abs":by_helicity[16]})
            }).collect();
            json!({"omitted_regulator":i,"shift_per_order_m1_0":shifts})
        }).collect();
        out["coherent_scalar_leave_one_regulator_out"] = json!(response);
        out["madloop_and_universal_single_pole"] =
            madloop("authors", &data.born, &all[3], Some(&complete[3]))?;
        out["bubbles_by_bridge"]=json!([Bridge::K,Bridge::S,Bridge::R1,Bridge::R2].map(|b|
            json!({"bridge":format!("{b:?}"),"spin_sum":dressed_by_bridge[b.index()].map(|row|interference(&data.born,&row)[16])})));
    }
    Ok(out)
}

fn main() -> Result<(), String> {
    let arguments: Vec<_> = std::env::args().skip(1).collect();
    let mode = arguments.first().map_or("all", String::as_str);
    if mode == "masked" {
        let file = Path::new(arguments.get(1).map_or(
            "benchmarks/oracle/two_loop_gg/closed_higgs_classes.csv",
            String::as_str,
        ));
        println!("{}", masked::verify(file)?);
        return Ok(());
    }
    if mode == "tensor" {
        println!("{}", collier_check::arbitrary_currents()?);
        return Ok(());
    }
    let directory = Path::new(
        arguments
            .get(1)
            .map_or("checks/authors-amf-point", String::as_str),
    );
    let inventory = Path::new(
        arguments
            .get(2)
            .map_or("checks/two-loop-gg.json", String::as_str),
    );
    let choices = match mode {
        "physical" => vec![None],
        "ward" => vec![Some(0), Some(1)],
        "all" => vec![None, Some(0), Some(1)],
        "controls" | "public" => vec![],
        _ => return Err("expected physical, ward, controls, public, tensor or all".into()),
    };
    let start = Instant::now();
    let parents = Parents::native()?;
    if mode == "public" {
        let contour = Path::new(arguments.get(1).map_or(
            "benchmarks/closed-higgs-positive-masters.csv",
            String::as_str,
        ));
        println!("{}", public::verify(&parents, &frozen_keys()?, contour)?);
        return Ok(());
    }
    if mode == "controls" {
        println!("{}", controls::physical(&parents, &frozen_keys()?)?);
        return Ok(());
    }
    let incidence = graphs::two_loop_classes(inventory)?;
    let data = Inputs::new(directory)?;
    let preparation = start.elapsed().as_secs_f64();
    let mut results = Vec::new();
    for w in choices {
        let result = run(&parents, &data, w)?;
        match w {
            None => eprintln!(
                "Physical 38-graph signed spin sum at epsilon^0: {}, minimal hard {}",
                result["complete_mixed_commutator"]["spin_sum"][4],
                result["minimal_ir_subtracted_mixed_commutator"]["spin_sum"][4]
            ),
            Some(b) => eprintln!(
                "Beam {} mixed Ward residuals at epsilon^-1 and epsilon^0: {}",
                b + 1,
                result["complete_two_loop_over_largest_of_bubbles_or_triangles_eps_m1_0"]
            ),
        }
        results.push(result);
    }
    println!(
        "{}",
        json!({"point":"authors","orientation":"negative","mu_gev":data.point.top_mass(),
        "invariants_in_top_units":data.point.invariants(),"bridge_virtualities_over_mt2_K_s_r1_r2":data.virtualities,
        "one_loop_powers":[-3,-2,-1,0,1],"two_loop_powers":[-4,-3,-2,-1,0],"born_spin_colour_sum":data.born.spin_colour_sum,
        "normalization":"g_s=1, y_t/sqrt(2)=1; raw HEPKit one-loop scale -exp(gamma_E*eps)/(16*pi^2*mt); per massless flavour, Tr(TaTb)=delta_ab/2",
        "colour":"A_-=(A_ab-A_ba)/2 multiplying [T^a,T^b]; signed interference 2 <Born|commutator A_->; four-dimensional physical external helicities",
        "scalar_sources":"82 ordered raw Buccioni et al. finite-regulator scalar measurements; independent OneLOop/COLLIER through finite",
        "massive_scalar_ancillary_sha256":data.source_hashes,
        "independent_general_light_tensor":collier_check::arbitrary_currents()?,
        "native_two_loop_incidence":incidence,"one_loop_preparation_seconds":preparation,"measurements":results})
    );
    Ok(())
}
