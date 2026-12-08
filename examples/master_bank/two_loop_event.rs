//! Native, fixed-label D0409 daughters at the actual supplied event.
#[path = "daughter_roots.rs"]
mod daughter_roots;
#[path = "t2_daughter.rs"]
mod t2_daughter;
use pp_tth::{
    kinematics::{Orientation, PhaseSpacePoint},
    master_bank::{
        BankPoint,
        two_loop_transport::{self as de, CanonicalMasterRay, Coordinates},
    },
};
use serde_json::{Value, json};
use std::{path::Path, time::Instant};
use symbolica::prelude::*;
use symbolica_amflow::{
    ComplexFloat, Error, FlowOptions, Precision, RunContext, algebraic::KernelSolution,
};

fn data(path: &Path) -> Result<Value, String> {
    serde_json::from_reader(std::fs::File::open(path).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())
}

fn q(s: &str) -> Result<Rational, String> {
    rug::Rational::parse(s)
        .map(rug::Rational::from)
        .map(Rational::from)
        .map_err(|e| e.to_string())
}

pub fn transverse_daughter(table: &Value) -> Result<Value, String> {
    t2_daughter::from_crossed_event(table)
}

pub fn simple_roots(table: &Value) -> Result<Value, String> {
    const LABELS: [&str; 6] = ["sqrtC1", "sqrtG1", "sqrtG2", "sqrtG3", "sqrtG4", "sqrtG5"];
    let origins = table["sources"]
        .as_array()
        .filter(|a| a.len() == 2)
        .ok_or("two independently checked source routes required")?;
    for source in origins {
        let labels = source["root_labels"]
            .as_array()
            .ok_or("missing transported roots")?;
        if source["all_physical_destination_sheets_checked"] != true
            || LABELS
                .iter()
                .any(|s| !labels.iter().any(|l| l.as_str() == Some(s)))
        {
            return Err("the source report does not verify the requested endpoint sheets".into());
        }
    }
    let x = table["top_crossed_paper_chart"]
        .as_array()
        .ok_or("missing crossed T1 coordinates")?
        .iter()
        .map(|v| {
            v.as_str()
                .ok_or("expected rational coordinates".to_string())?
                .parse::<rug::Rational>()
                .map_err(|e| e.to_string())
        })
        .collect::<Result<Vec<_>, _>>()?;
    let [a, b, c, s, d, m, h]: [rug::Rational; 7] = x
        .try_into()
        .map_err(|_| "seven paper coordinates required")?;
    let four_m: rug::Rational = m.clone() * 4;
    let radicands = [
        h.clone() * (h.clone() - &four_m),
        a.clone().square() - four_m.clone() * &h,
        b.clone().square() - four_m.clone() * &h,
        (h.clone() + &b - &s).square() - four_m.clone() * &s,
        (h.clone() + &a - &s).square() - four_m * &s,
        (h.clone() + &c - &d).square() - h.clone() * 4 * (m + &c),
    ];
    let roots=LABELS.into_iter().zip(radicands).map(|(name,v)| {
        let positive=v>=0;
        let r=rug::Float::with_val(300,v.clone().abs()).sqrt().to_string();
        json!({"root":name,"radicand":v.to_string(),"re":if positive{&r}else{"0"},"im":if positive{"0"}else{&r},"physical_sheet":"principal"})
    }).collect::<Vec<_>>();
    Ok(
        json!({"top_crossed_paper_chart":table["top_crossed_paper_chart"],"source_endpoints_checked":2,"working_bits":300,"roots":roots}),
    )
}

pub fn check_analytic(table: &Value) -> Result<Value, String> {
    const BITS: u32 = 336;
    let x = &table["top_crossed_paper_chart"];
    let parseq = |v: &Value| {
        v.as_str()
            .ok_or("expected rational paper invariant".to_string())?
            .parse::<rug::Rational>()
            .map_err(|e| e.to_string())
    };
    let mt = parseq(&x[5])?;
    let s = parseq(&x[3])?;
    if mt <= 0 || s <= 0 {
        return Err("the two gamma controls require a real physical endpoint".into());
    }
    let rows = table["canonical"]
        .as_array()
        .ok_or("missing published canonical rows")?;
    let gamma = daughter_roots::gamma_controls(&mt, &s, BITS);
    let number = |v: &Value| {
        rug::Float::parse(v.as_str().ok_or("expected decimal value".to_string())?)
            .map(|x| rug::Float::with_val(BITS, x))
            .map_err(|e| e.to_string())
    };
    let mut checks = Vec::new();
    let t2 = table["native_routing_witness"]["parent"] == "T2";
    let indices = if t2 { [4, 1] } else { [1, 4] };
    for (i, expected) in indices.into_iter().zip(gamma) {
        let weights = rows
            .iter()
            .find(|r| r["published_row"] == i)
            .and_then(|r| r["coefficients"].as_array())
            .filter(|r| r.len() == 5)
            .ok_or("missing gamma-control row")?;
        let mut max_error = 0f64;
        let mut max_ratio = 0f64;
        for (w, (cell, want)) in weights.iter().zip(expected).enumerate() {
            if cell["weight"] != w {
                return Err("wrong weight in gamma-control row".into());
            }
            let actual = rug::Complex::with_val(BITS, (number(&cell["re"])?, number(&cell["im"])?));
            let residual = (actual - &want).abs().real().clone();
            let bound = number(&cell["absolute_error"])? + rug::Float::with_val(BITS, 1e-80);
            if residual > bound {
                return Err(format!(
                    "canonical row {i} at weight {w} differs from the separate gamma integration by {residual}; bound {bound}"
                ));
            }
            max_ratio = max_ratio.max(residual.to_f64() / bound.to_f64());
            max_error = max_error.max(residual.to_f64() / want.abs().real().to_f64().max(1.));
        }
        checks.push(json!({"published_row":i,"weights":[0,1,2,3,4],"max_scaled_difference":max_error,"max_difference_over_combined_allowance":max_ratio}));
    }
    let mut report = json!({"description":"independent gamma expansion after integrating the massless subloop and the outer beta integral; raw d-dimensional measure","working_bits":BITS,"rows":checks});
    report[if t2 { "T2_4" } else { "T1_1" }] =
        json!("(mt²)^(-2ε) Γ(1+ε) Γ(1+2ε) Γ(1−ε)^2 Γ(1−4ε)/(Γ(1−2ε) Γ(1−3ε))");
    report[if t2 { "T2_1" } else { "T1_4" }] = json!("−1/2 (−s−i0)^(-2ε) Γ(1+2ε) Γ(1−ε)^3/Γ(1−3ε)");
    Ok(report)
}

fn sample(
    dir: &Path,
    end: &Coordinates,
    origin: usize,
    selection: &str,
) -> Result<(Vec<usize>, KernelSolution, Value), String> {
    let (family, _, _) = de::selection(selection).map_err(|e| e.to_string())?;
    let (start, file) = if origin == 0 {
        (de::amflow_anchor(), dir.join(family).join("boundaries.m"))
    } else {
        (
            de::benchmark_points(dir).map_err(|e| e.to_string())?[origin - 1].clone(),
            dir.join(family).join(format!("benchmarks/s{origin}.m")),
        )
    };
    let p = Precision::decimal(105).map_err(|e| e.to_string())?;
    let source = de::measured_values(&file, p).map_err(|e| e.to_string())?;
    let positive = |x: &Coordinates| &x[6] > &(&x[5] * &Rational::from(4));
    let height = if positive(&start) != positive(end) {
        Rational::from((1, 8))
    } else {
        Rational::from(0)
    };
    let (ray, representation) = match CanonicalMasterRay::prepare_with_prescription(
        dir,
        selection,
        &start,
        end,
        height.clone(),
    ) {
        Ok(x) => (
            x,
            match selection {
                "T2" => "complete 19-master canonical T2 system",
                "T1-127" => {
                    "canonical derivative closure of every published T1 basis row with support contained in sector 127"
                }
                _ => "canonical derivative closure of published rows 78,79,85,86",
            },
        ),
        Err(Error::Unsupported(_)) if family == "T1" => (
            CanonicalMasterRay::prepare_with_prescription(dir, "T1", &start, end, height.clone())
                .map_err(|e| e.to_string())?,
            "full auxiliary T1 system",
        ),
        Err(e) => return Err(e.to_string()),
    };
    let timer = Instant::now();
    let options = FlowOptions {
        digits: 13,
        guard_digits: 11,
        workers: 1,
        ..Default::default()
    };
    let solution = ray
        .evaluate(Rational::from(1), &source, &options, &RunContext::default())
        .map_err(|e| format!("s{origin}: {e}"))?;
    let seconds = timer.elapsed().as_secs_f64();
    if solution.germ.as_ref() != Some(ray.physical_destination_germ()) {
        return Err(format!(
            "transport from s{origin} did not reach the physical destination root sheets: {:?} vs {:?}",
            solution.germ,
            ray.physical_destination_germ()
        ));
    }
    let info = json!({"source":format!("s{origin}"),"source_file":file.strip_prefix(dir).unwrap().display().to_string(),"source_digits":source.verified_digits,"source_coordinates":start.map(|x|x.to_string()),
        "positive_threshold_height":height.to_string(),"equation":representation,"rank":ray.master_rows.len(),"root_labels":ray.square_roots,"all_physical_destination_sheets_checked":true,
        "preparation_seconds":ray.preparation.as_secs_f64(),"transport_seconds":seconds,"accepted_charts":solution.diagnostics.steps,"verified_digits":solution.verified_digits});
    eprintln!(
        "{selection} daughters from s{origin}: {} masters, {:.3}s preparation, {seconds:.3}s transport",
        ray.master_rows.len(),
        ray.preparation.as_secs_f64()
    );
    Ok((ray.master_rows, solution, info))
}

/// Carry the native retained edges through the exact seven-line embedding.
/// Signed numerator placements can remove another line besides a corner pinch.
fn nonplanar_sectors(
    dir: &Path,
    native: &Value,
    witness: &Value,
    rows: &[usize],
) -> Result<Value, String> {
    let slots = native["edges_in_native_slot_order"]
        .as_array()
        .filter(|s| s.len() == 8)
        .ok_or("missing eight native propagator slots")?;
    let edges = witness["edges"]
        .as_array()
        .filter(|s| s.len() == 7)
        .ok_or("missing seven mapped paper propagators")?;
    let sectors = de::t1_propagator_sectors(dir).map_err(|e| e.to_string())?;
    let mut records = Vec::new();
    for (mask, expected) in [
        (223u8, 127u8),
        (215, 95),
        (222, 126),
        (214, 94),
        (221, 119),
        (159, 125),
        (95, 123),
    ] {
        let mut paper = 0u8;
        for (i, slot) in slots
            .iter()
            .enumerate()
            .filter(|(i, _)| mask & (1 << i) != 0)
        {
            let edge = slot[0].as_u64().ok_or("missing native edge ID")?;
            let rho = edges
                .iter()
                .find(|e| e["edge"] == edge)
                .and_then(|e| e["rho"].as_u64())
                .filter(|r| (1..=8).contains(r))
                .ok_or_else(|| format!("native edge {edge} in slot {i} has no paper propagator"))?;
            let bit = 1u8 << (rho - 1);
            if paper & bit != 0 {
                return Err("repeated mapped paper line".into());
            }
            paper |= bit;
        }
        if paper != expected {
            return Err(format!(
                "native mask {mask} mapped to paper mask {paper}, expected {expected}"
            ));
        }
        let support = sectors
            .iter()
            .enumerate()
            .filter_map(|(i, &s)| (s & !paper == 0).then_some(i + 1))
            .collect::<Vec<_>>();
        if support.iter().any(|r| rows.binary_search(r).is_err()) {
            return Err(format!(
                "the numerical closure missed a submaster of paper mask {paper}"
            ));
        }
        let own = sectors
            .iter()
            .enumerate()
            .filter_map(|(i, &s)| (s == paper).then_some(i + 1))
            .collect::<Vec<_>>();
        records.push(json!({"native_mask":mask,"paper_mask":paper,"masters_in_top_sector":own,"complete_literal_subsector_rows":support}));
    }
    Ok(json!(records))
}

pub fn run(
    dir: &Path,
    event_path: &Path,
    routing_path: &Path,
    selection: &str,
) -> Result<Value, String> {
    let event = data(event_path)?;
    let chart = json!(["h", "s", "t13", "t14", "t23", "t24"]);
    let nonplanar = selection == "d0937-daughters";
    let t2 = selection == "d0409-t2";
    let (name, graph_id, selector, expected_native, expected_paper, source) = if nonplanar {
        let graph_id = "9c3ea7907140e0a1bf78134d2919657a";
        if event["native_id"] != graph_id {
            return Err("expected the native D0937 physical projection fixture".into());
        }
        (
            "D0937",
            graph_id,
            "T1-127",
            223,
            127,
            json!({"chart":chart,"coordinates":event["mt2_normalized_chart_h_s_t13_t14_t23_t24"]}),
        )
    } else {
        let graph_id = "03d24d5e579365973675dfdb14728450";
        if event["native_graph"]["name"] != "D0409" || event["native_graph"]["id"] != graph_id {
            return Err(
                "the requested source does not identify the routed native D0409 graph".into(),
            );
        }
        (
            "D0409",
            graph_id,
            if t2 { "T2" } else { "T1-95-215" },
            if t2 { 235 } else { 253 },
            if t2 { 63 } else { 223 },
            event["physical_point"].clone(),
        )
    };
    if source["chart"] != chart {
        return Err("expected the ordered native invariant chart".into());
    }
    let coords = source["coordinates"]
        .as_array()
        .ok_or("missing coordinates")?
        .iter()
        .map(|v| q(v.as_str().ok_or("invalid rational")?))
        .collect::<Result<Vec<_>, String>>()?;
    let [h, s, t13, t14, t23, t24]: [Rational; 6] =
        coords.try_into().map_err(|_| "six invariants required")?;
    let native = BankPoint {
        coordinates: [
            s.clone(),
            t13.clone(),
            t14.clone(),
            t23.clone(),
            t24.clone(),
        ],
        higgs_mass_squared: h.clone(),
    };
    let crossed = BankPoint {
        coordinates: [s, t14, t13, t24, t23],
        higgs_mass_squared: h,
    };
    for pt in [&native, &crossed] {
        PhaseSpacePoint::from_invariants(
            pt.coordinates.clone().map(|r| r.to_f64()),
            1.,
            pt.higgs_mass_squared.to_f64().sqrt(),
            Orientation::Negative,
        )
        .map_err(|e| e.to_string())?;
    }
    let end = de::from_bank_point(&crossed, &Rational::from(1)).map_err(|e| e.to_string())?;
    let restored = de::to_bank_point(&end).map_err(|e| e.to_string())?;
    if restored.coordinates != crossed.coordinates
        || restored.higgs_mass_squared != crossed.higgs_mass_squared
    {
        return Err("exact crossed chart round trip failed".into());
    }
    let routings = data(routing_path)?;
    let found = routings["eight_line_fixed_label_families"]
        .as_array()
        .ok_or("missing graph families")?
        .iter()
        .find(|g| {
            g["graphs"]
                .as_array()
                .is_some_and(|gs| gs.iter().any(|x| x["name"] == name && x["id"] == graph_id))
        })
        .ok_or("missing fixed-label native routing for the requested graph")?;
    let graph = found["graphs"]
        .as_array()
        .unwrap()
        .iter()
        .find(|x| x["id"] == graph_id)
        .unwrap();
    let witness = if t2 {
        &graph["signed_witness"]
    } else {
        &found["representative_signed_witnesses"]["T1_7_lines"]
    };
    if witness["native_mask"] != expected_native
        || witness["paper_mask"] != expected_paper
        || witness["top_exchange"] != true
        || witness["beam_exchange"] != false
    {
        return Err("native fixed-label routing does not match the requested crossed event".into());
    }
    if t2 {
        t2_daughter::verify_routing(graph, witness)?;
    }
    let (rows, first, first_info) = sample(dir, &end, 4, selector)?;
    let (rows2, second, second_info) = sample(dir, &end, 0, selector)?;
    if rows != rows2 {
        return Err("independent transports changed the master ordering".into());
    }
    let p = Precision::decimal(105).map_err(|e| e.to_string())?;
    let mut records = Vec::new();
    let mut worst = 0f64;
    let mut ratio = 0f64;
    let mut errors = first.errors.clone();
    for (i, &row) in rows.iter().enumerate() {
        let mut weights = Vec::new();
        for w in 0..5 {
            let z = &first.coefficients[w][i];
            let alt = &second.coefficients[w][i];
            let diff = p.norm(&p.sub(z, alt));
            let bound = first.errors[w][i].clone() + &second.errors[w][i];
            if diff > bound {
                return Err(format!(
                    "physical {selector} row {row} weight {w}: source-to-source difference {diff} exceeds {bound}"
                ));
            }
            worst = worst.max(diff.to_f64() / p.norm(z).to_f64().max(1.));
            if !bound.is_zero() {
                ratio = ratio.max(diff.to_f64() / bound.to_f64());
            }
            let envelope = diff.clone() + &second.errors[w][i];
            if envelope > errors[w][i] {
                errors[w][i] = envelope;
            }
            weights.push(json!({"weight":w,"re":z.re.to_string(),"im":z.im.to_string(),"absolute_error":errors[w][i].to_string(),"primary_error":first.errors[w][i].to_string(),"alternate_re":alt.re.to_string(),"alternate_im":alt.im.to_string(),"alternate_error":second.errors[w][i].to_string(),"source_difference":diff.to_string()}));
        }
        records.push(json!({"published_row":row,"coefficients":weights}));
    }
    let mut table = json!({"graph":name,"graph_stable_id":graph_id,"native_event":source,"native_paper_chart":de::from_bank_point(&native,&Rational::from(1)).map_err(|e|e.to_string())?.map(|x|x.to_string()),
        "top_crossed_paper_chart":end.clone().map(|x|x.to_string()),"ordering":["v12","v23","v34","v45","v15","mt²","q²"],"native_routing_witness":witness,"mass_shell_and_chart_checked":true,
        "measure":"d^Dk/(i pi^(D/2)) per loop, D=4-2epsilon; mt²=mu²=1, without exp(EulerGamma*epsilon). mu11=k_perp.k_perp with the published metric.",
        "sources":[first_info,second_info],"max_scaled_source_difference":worst,"max_difference_over_combined_errors":ratio,"checked_complex_entries":rows.len()*5,
        "canonical":records});
    if t2 {
        return t2_daughter::finish(dir, &end, &rows, table);
    }
    let mut targets = Vec::new();
    let native_rationals = source["coordinates"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| {
            rug::Rational::parse(x.as_str().unwrap())
                .map(rug::Rational::from)
                .map_err(|e| e.to_string())
        })
        .collect::<Result<Vec<_>, _>>()?;
    let arithmetic = daughter_roots::radicands(
        &native_rationals
            .try_into()
            .map_err(|_| "six native invariants required")?,
    );
    let mut definitions = vec![
        (78, 95, "sqrtC2", 3, 2, "all unit scalar"),
        (79, 95, "sqrtD5", 3, 0, "mu11 numerator, rho5 squared"),
    ];
    if nonplanar {
        definitions.extend([
            (80, 126, "sqrtR2", 4, 0, "all unit scalar"),
            (81, 126, "sqrtD5", 3, 0, "mu11 numerator, rho5 squared"),
        ]);
    } else {
        definitions.extend([
            (85, 215, "sqrtR3", 4, 0, "all unit scalar"),
            (86, 215, "sqrtD5", 3, 0, "mu11 numerator, rho5 squared"),
        ]);
    }
    for (row, sector, root_name, eps, geom, what) in definitions {
        let i = rows
            .binary_search(&row)
            .map_err(|_| "missing matched six-line canonical row")?;
        let factor = de::ordinary_root(dir, root_name, &end, p).map_err(|e| e.to_string())?;
        let radicand = match root_name {
            "sqrtC2" => &arithmetic[0],
            "sqrtD5" => &arithmetic[1],
            "sqrtR3" => &arithmetic[2],
            "sqrtR2" => &arithmetic[3],
            _ => return Err("unknown native scalar prefactor".into()),
        };
        let wanted = p.rational(&Rational::from(radicand.clone()));
        let mismatch = p.norm(&p.sub(&p.mul(&factor, &factor), &wanted));
        if mismatch.to_f64() > 1e-85 * p.norm(&wanted).to_f64().max(1.) {
            return Err(format!(
                "independent native Gram/Cayley disagrees for {root_name}"
            ));
        }
        let magnitude = p.norm(&factor);
        if magnitude.is_zero() {
            return Err(format!("physical prefactor {root_name} vanishes"));
        }
        let mut raw = Vec::new();
        let mut a: ComplexFloat = p.i(0);
        let mut e = p.real(0);
        let rounding = p.powi(&p.i(2), 8 - i64::from(p.bits)).re;
        for w in 0..5 {
            a = p.add(&first.coefficients[w][i], &p.scale(&a, geom, 1));
            e = errors[w][i].clone() + e * p.real(geom);
            let z = p.div(&a, &factor);
            let err = (e.clone() / &magnitude) + (p.norm(&z) + p.real(1)) * &rounding;
            raw.push(json!({"epsilon":w as i32-eps,"re":z.re.to_string(),"im":z.im.to_string(),"absolute_error":err.to_string()}));
        }
        targets.push(json!({"paper_sector_mask":sector,"master":row,"integral":what,"canonical_epsilon_power":eps,"canonical_factor_one_minus_two_epsilon":geom==2,"physical_square_root":root_name,"independent_native_radicand":radicand.to_string(),"root_re":factor.re.to_string(),"root_im":factor.im.to_string(),"raw_integral_laurent":raw}));
    }
    table["six_line_targets"] = json!(targets);
    table["independent_exact_subtopologies"] = check_analytic(&table)?;
    if nonplanar {
        table["matched_native_daughters"] = nonplanar_sectors(dir, graph, witness, &rows)?;
    }
    Ok(table)
}
