//! Full planar two-loop ttH master bank (T1 111, T2 19, ZT2 19) at one
//! arbitrary physical paper chart, transported natively with the 2024
//! Febres Cordero et al. canonical/auxiliary differential equations.
//!
//! usage: full_planar_physical_bank ANC FAMILY ROUTE CHART [LATER_ZT2] [DIGITS GUARD WORKERS REPEATS]
//!   FAMILY  T1 | T2 | ZT2
//!   ROUTE   s4 | s1 | s0-via-s1 | s0-direct | s2  (published source of the boundary)
//!   CHART   seven comma-separated rationals v12,v23,v34,v45,v15,mt²,q² (any common scale)
//!   LATER_ZT2  arXiv:2611.12661 numeric/ZT2.m, used ONLY to import missing ZT2[19] at s4,
//!              or "-" for none.
//! Prints one JSON report with every coefficient, error and timing.
use pp_tth::master_bank::two_loop_transport::{
    CanonicalMasterRay, CanonicalValues, amflow_anchor, benchmark_points, from_bank_point,
    measured_values, ordinary_root, selection, to_bank_point,
};
use serde_json::{Value, json};
use std::{path::Path, time::Instant};
use symbolica::prelude::*;
use symbolica_amflow::{FlowOptions, Precision, RunContext};

fn q(s: &str) -> Result<Rational, String> {
    rug::Rational::parse(s.trim())
        .map(rug::Rational::from)
        .map(Rational::from)
        .map_err(|e| format!("{s}: {e}"))
}

fn physical_check(x: &[Rational; 7]) -> Result<(), String> {
    let event = to_bank_point(x).map_err(|e| e.to_string())?;
    if from_bank_point(&event, &x[5]).map_err(|e| e.to_string())? != *x {
        return Err("exact momentum-label round trip failed".into());
    }
    pp_tth::kinematics::PhaseSpacePoint::from_invariants(
        event.coordinates.map(|v| v.to_f64()),
        x[5].to_f64().sqrt(),
        x[6].to_f64().sqrt(),
        pp_tth::kinematics::Orientation::Negative,
    )
    .map_err(|e| e.to_string())?;
    Ok(())
}

fn main() {
    if let Err(e) = run() {
        eprintln!("error: {e}");
        std::process::exit(1);
    }
}

fn run() -> Result<(), String> {
    let total = Instant::now();
    let a: Vec<String> = std::env::args().skip(1).collect();
    if !(4..=9).contains(&a.len()) {
        return Err(
            "usage: ANC FAMILY ROUTE CHART [LATER_ZT2|-] [DIGITS GUARD WORKERS REPEATS]".into(),
        );
    }
    let dir = Path::new(&a[0]);
    let family = a[1].as_str();
    let route = a[2].as_str();
    let chart: Vec<Rational> = a[3].split(',').map(q).collect::<Result<_, _>>()?;
    let end: [Rational; 7] = chart
        .try_into()
        .map_err(|_| "seven chart entries required")?;
    let later = a.get(4).filter(|s| s.as_str() != "-").map(Path::new);
    let num = |i: usize, d: u32| -> Result<u32, String> {
        a.get(i)
            .map(|s| s.parse::<u32>().map_err(|e| e.to_string()))
            .unwrap_or(Ok(d))
    };
    let digits = num(5, 12)?;
    let guard = num(6, 10)?;
    let workers = num(7, 1)? as usize;
    let repeats = num(8, 1)?;
    if digits == 0 || workers == 0 || repeats == 0 {
        return Err("digits, workers and repeats must be positive".into());
    }
    let p = Precision::decimal(105).map_err(|e| e.to_string())?;
    let t_event = Instant::now();
    let (folder, rank, _) = selection(family).map_err(|e| e.to_string())?;
    physical_check(&end)?;
    let points = benchmark_points(dir).map_err(|e| e.to_string())?;
    let event_seconds = t_event.elapsed().as_secs_f64();

    // Boundary import.
    let t_boundary = Instant::now();
    let (origin, file): (Option<usize>, String) = match route {
        "s0-via-s1" | "s0-direct" => (None, "boundaries.m".into()),
        "s1" => (Some(1), "benchmarks/s1.m".into()),
        "s2" => (Some(2), "benchmarks/s2.m".into()),
        "s4" => (Some(4), "benchmarks/s4.m".into()),
        _ => return Err(format!("unknown route {route}")),
    };
    let start = match origin {
        None => amflow_anchor(),
        Some(k) => points[k - 1].clone(),
    };
    physical_check(&start)?;
    let mut source =
        measured_values(&dir.join(folder).join(&file), p).map_err(|e| e.to_string())?;
    let mut lineage = json!({"boundary_file": format!("2312.08131v2/anc/{folder}/{file}"),
        "boundary_kind": if origin.is_none() {"original AMFlow boundary (2024 ancillary)"} else {"published DiffExp benchmark table (2024 ancillary)"},
        "boundary_verified_digits": source.verified_digits});
    if source.coefficients.iter().any(|r| r.len() != rank) {
        // Only ZT2 s4 omits master 19 in the 2024 release.
        let later = later.ok_or("boundary table omits rows; supply the later ZT2 release")?;
        if !(folder == "ZT2"
            && origin == Some(4)
            && source.coefficients.iter().all(|r| r.len() == 18))
        {
            return Err("later-release import is restricted to ZT2[19] at s4".into());
        }
        let l = measured_values(later, p).map_err(|e| e.to_string())?;
        if l.coefficients.len() != 5 || l.coefficients.iter().any(|r| r.len() != rank) {
            return Err("later ZT2 reference must have five weights of 19 rows".into());
        }
        let mut worst = 0f64;
        for w in 0..5 {
            for i in 0..18 {
                let d = p.norm(&p.sub(&source.coefficients[w][i], &l.coefficients[w][i]));
                let b = source.errors[w][i].clone() + &l.errors[w][i];
                if d > b {
                    return Err(format!(
                        "2024/2026 s4 ZT2 releases disagree at row {} weight {w}",
                        i + 1
                    ));
                }
                worst = worst.max(d.to_f64() / b.to_f64().max(1e-300));
            }
            source.coefficients[w].push(l.coefficients[w][18].clone());
            source.errors[w].push(l.errors[w][18].clone());
        }
        source.verified_digits = source.verified_digits.min(l.verified_digits);
        lineage["later_release_import"] = json!({"file":"2611.12661v1/ancillary/numeric/ZT2.m","rows":[19],"weights":[0,1,2,3,4],
            "overlap_rows_checked":"1-18 x 5 weights","max_overlap_difference_over_combined_error":worst,
            "later_release_verified_digits": l.verified_digits});
    }
    let boundary_seconds = t_boundary.elapsed().as_secs_f64();
    let options = FlowOptions {
        digits,
        guard_digits: guard,
        workers,
        ..Default::default()
    };
    let positive = |x: &[Rational; 7]| x[6] > &x[5] * &Rational::from(4);

    let mut legs = Vec::new();
    let mut leg_start = start.clone();
    let mut carried_germ = None;
    let mut carried_roots: Option<Vec<String>> = None;
    if route == "s0-via-s1" {
        let s1 = points[0].clone();
        let ray = CanonicalMasterRay::prepare_with_prescription(
            dir,
            family,
            &start,
            &s1,
            Rational::from((1, 8)),
        )
        .map_err(|e| e.to_string())?;
        let t = Instant::now();
        let r = ray
            .evaluate(Rational::from(1), &source, &options, &RunContext::default())
            .map_err(|e| format!("s0→s1: {e}"))?;
        legs.push(json!({"leg":"s0→s1","threshold_height":"1/8","preparation_seconds":ray.preparation.as_secs_f64(),
            "transport_seconds":t.elapsed().as_secs_f64(),"charts":r.diagnostics.steps,"verified_digits":r.verified_digits,
            "waypoints":ray.parameter_waypoints().into_iter().map(|x|x.to_canonical_string()).collect::<Vec<_>>()}));
        carried_germ = r.germ;
        carried_roots = Some(ray.square_roots.clone());
        source = CanonicalValues {
            coefficients: r.coefficients,
            errors: r.errors,
            verified_digits: r.verified_digits,
        };
        leg_start = s1;
    }
    let height = if positive(&leg_start) != positive(&end) {
        Rational::from((1, 8))
    } else {
        Rational::from(0)
    };
    let ray = CanonicalMasterRay::prepare_with_prescription(
        dir,
        family,
        &leg_start,
        &end,
        height.clone(),
    )
    .map_err(|e| e.to_string())?;
    if let Some(roots) = &carried_roots {
        if roots != &ray.square_roots {
            return Err("legs disagree on the labelled radical basis at s1".into());
        }
        let arrived = carried_germ.as_ref().ok_or("no radical sheets at s1")?;
        for (sym, sheet) in &ray.source_germ().sheets {
            if arrived.sheets.get(sym) != Some(sheet) {
                return Err(format!(
                    "radical {sym} arrived at s1 on {:?}, expected {sheet:?}",
                    arrived.sheets.get(sym)
                ));
            }
        }
    }
    let mut times = Vec::new();
    let mut sol = None;
    for _ in 0..repeats {
        let t = Instant::now();
        let r = ray
            .evaluate(Rational::from(1), &source, &options, &RunContext::default())
            .map_err(|e| format!("final leg: {e}"))?;
        times.push(t.elapsed().as_secs_f64());
        if r.germ.as_ref() != Some(ray.physical_destination_germ()) {
            return Err("final leg did not arrive on the physical destination sheets".into());
        }
        if let Some(prev) = &sol {
            let prev: &symbolica_amflow::algebraic::KernelSolution = prev;
            for w in 0..5 {
                for i in 0..ray.master_rows.len() {
                    if prev.coefficients[w][i].to_string() != r.coefficients[w][i].to_string() {
                        return Err(
                            "repeated in-process transport is not bitwise reproducible".into()
                        );
                    }
                }
            }
        }
        sol = Some(r);
    }
    let sol = sol.unwrap();
    let sheets: Vec<Value> = ray
        .physical_destination_germ()
        .sheets
        .iter()
        .map(|(s, v)| json!([s.to_string(), format!("{v:?}")]))
        .collect();
    let mut ordinary = serde_json::Map::new();
    for name in [
        "sqrtG1", "sqrtG2", "sqrtG3", "sqrtG4", "sqrtG5", "sqrtD5", "sqrtC1", "sqrtC2", "sqrtR1",
    ] {
        if let Ok(z) = ordinary_root(dir, name, &end, p) {
            ordinary.insert(name.into(), json!([z.re.to_string(), z.im.to_string()]));
        }
    }
    legs.push(json!({"leg":format!("{}→event", if route=="s0-via-s1" {"s1"} else if route=="s0-direct" {"s0"} else {route}),
        "threshold_height":height.to_string(),"preparation_seconds":ray.preparation.as_secs_f64(),
        "transport_seconds_each_repeat":times,"charts":sol.diagnostics.steps,"verified_digits":sol.verified_digits,
        "waypoints":ray.parameter_waypoints().into_iter().map(|x|x.to_canonical_string()).collect::<Vec<_>>()}));
    let rows = &ray.master_rows;
    let mut masters = Vec::new();
    for (i, &r) in rows.iter().enumerate() {
        let c: Vec<Value> = (0..5).map(|w| {
            let z = &sol.coefficients[w][i];
            json!({"weight":w,"re":z.re.to_string(),"im":z.im.to_string(),"abs_error":sol.errors[w][i].to_string()})
        }).collect();
        masters.push(json!({"row":r,"coefficients":c}));
    }
    let report = json!({
        "family":family,"route":route,"rank":rows.len(),"expected_rank":rank,"rows":rows,
        "chart_v12_v23_v34_v45_v15_mt2_q2":end.clone().map(|r|r.to_string()),
        "source_chart":start.map(|r|r.to_string()),
        "lineage":lineage,
        "options":{"digits":digits,"guard_digits":guard,"workers":workers,"repeats":repeats,"working_decimal_precision":105},
        "registered_roots":ray.square_roots,"destination_root_sheets":sheets,"ordinary_roots_at_event":ordinary,
        "all_destination_sheets_verified":true,
        "seconds":{"event_preparation":event_seconds,"boundary_import":boundary_seconds,"legs":legs,"total":total.elapsed().as_secs_f64()},
        "verified_digits":sol.verified_digits,
        "masters":masters,
        "convention":"raw canonical masters, authors' ordering and loop measure d^Dk/(i pi^(D/2)) per loop, all input squared invariants in units of fixed mu^2 (mt^2/mu^2=1 for the three released events), no exp(eps gamma_E)"
    });
    println!(
        "{}",
        serde_json::to_string_pretty(&report).map_err(|e| e.to_string())?
    );
    Ok(())
}
