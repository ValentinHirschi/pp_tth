//! Reproduce the modular IBP lane comparison on two exact rational physical points.
use pp_tth_reduction::{
    ibp::*,
    parametric::{ParametricProbe, Projection},
    triangle_de::{PHYSICAL_MASS_RATIO, TRIANGLE_BASIS, TriangleConnection},
};
use rustred::algebra::reconstruct::{rational_image, reconstruction_primes};
use serde_json::{Value, json};
use std::time::Instant;
use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
use symbolica::prelude::Rational;

struct Event {
    name: &'static str,
    coordinates: Vec<Rational>,
}

fn published_events() -> Vec<Event> {
    // x23=-2p2.pt and x14=-2p1.ptbar. x35,x45 are (pt,H),(ptbar,H) recoil masses squared minus mt².
    let q = |n, d| Rational::from((n, d));
    [
        (
            "paper1",
            [q(778, 21), q(-119, 16), q(232, 17), q(111, 43), q(-184, 25)],
        ),
        (
            "paper2",
            [q(509, 20), q(-187, 15), q(156, 23), q(97, 29), q(-300, 29)],
        ),
    ]
    .into_iter()
    .map(|(name, [s, z23, z35, z45, z14])| {
        let x13 = &s - &z45 + &z23;
        let x24 = &s - &z35 + &z14;
        Event {
            name,
            coordinates: vec![s, x13, -z14, -z23, x24],
        }
    })
    .collect()
}

fn coordinates<const N: usize>(event: &Event, d: Rational) -> Vec<Rational> {
    let [s, x13, x14, x23, x24] = <&[Rational; 5]>::try_from(event.coordinates.as_slice()).unwrap();
    match N {
        2 => vec![d, s.clone()],
        3 => vec![d, Rational::from(1) - x13, Rational::from(1) - x24],
        4 => vec![d, s.clone(), s - x13 - x14, s - x23 - x24],
        5 => vec![
            d,
            s.clone(),
            x13.clone(),
            x14.clone(),
            x23.clone(),
            x24.clone(),
        ],
        _ => unreachable!(),
    }
}
fn residues(prime: u64, point: &[Rational]) -> Result<Vec<u64>, String> {
    let f = Zp64::new(prime);
    point
        .iter()
        .map(|v| {
            rational_image(v, &f)
                .map(|x| f.from_element(&x))
                .ok_or("rational input denominator vanishes".into())
        })
        .collect()
}
fn timing(mut data: Vec<f64>) -> Value {
    data.sort_by(f64::total_cmp);
    let mid = data.len() / 2;
    let median = if data.len() % 2 == 0 {
        (data[mid - 1] + data[mid]) / 2.
    } else {
        data[mid]
    };
    json!({"samples":data.len(),"min_ms":data[0]*1000.,"median_ms":median*1000.,"max_ms":data[data.len()-1]*1000.})
}
fn powers<const N: usize>(rows: &[[i16; N]]) -> Vec<Vec<i16>> {
    rows.iter().map(|r| r.to_vec()).collect()
}

fn measure<const N: usize>(
    label: &str,
    full: Laporta<N>,
    rules: ParametricProbe<N>,
) -> Result<Value, String> {
    let cut = full.maximal_cut()?;
    let mut full_times = vec![];
    let mut cut_times = vec![];
    let mut param_times = vec![];
    let mut param_full_times = vec![];
    let mut examples = vec![];
    let mut rule_stats = None;
    let mut full_rule_stats = None;
    for event in published_events() {
        for prime in reconstruction_primes(2) {
            for (rep, d) in [(7, 2), (13, 5), (17, 3)].into_iter().enumerate() {
                let rational = coordinates::<N>(&event, Rational::from(d));
                let point = residues(prime, &rational)?;
                let start = Instant::now();
                let tab = full.table(prime, &point)?;
                full_times.push(start.elapsed().as_secs_f64());
                let start = Instant::now();
                let cuttab = cut.table(prime, &point)?;
                cut_times.push(start.elapsed().as_secs_f64());
                let start = Instant::now();
                let (ptab, stats) =
                    rules.table(prime, &point, &full.targets, &[[1; N]], Projection::Top)?;
                param_times.push(start.elapsed().as_secs_f64());
                rule_stats = Some(stats);
                let t = full
                    .masters
                    .iter()
                    .position(|m| *m == [1; N])
                    .ok_or("top master missing")?;
                let expected: Vec<_> = tab.values.iter().map(|r| vec![r[t]]).collect();
                if cuttab.values != expected || ptab != expected {
                    return Err(format!(
                        "cut or index-rule mismatch in {label} at {} {prime} {point:?}",
                        event.name
                    ));
                }
                {
                    let start = Instant::now();
                    let (all, stats) = rules.table(
                        prime,
                        &point,
                        &full.targets,
                        &full.masters,
                        Projection::Full,
                    )?;
                    param_full_times.push(start.elapsed().as_secs_f64());
                    full_rule_stats = Some(stats);
                    if all != tab.values {
                        return Err(format!("full index-rule mismatch in {label}"));
                    }
                }
                if rep == 0 {
                    let reference = full.rational_table(prime, &rational, true)?;
                    if reference.values != tab.values {
                        return Err("independent pivots disagree".into());
                    }
                    examples.push(json!({"event":event.name,"prime":prime,"rational_coordinates":rational.iter().map(ToString::to_string).collect::<Vec<_>>(),"coordinate_residues":point,"all_master_coefficients":tab.values}));
                }
            }
        }
    }
    Ok(
        json!({"family":label,"target_order":powers(&full.targets),"master_order":powers(&full.masters),"full_laporta":{"setup":full.stats,"probe":timing(full_times)},"maximal_cut_laporta":{"setup":cut.stats,"probe":timing(cut_times)},"parametric_index_rules":{"setup_seconds":rules.build_seconds,"top_projection":{"rows":rule_stats,"probe":timing(param_times)},"full_projection":full_rule_stats.map(|stats|json!({"rows":stats,"probe":timing(param_full_times)}))},"all_named_comparisons_passed":true,"examples":examples}),
    )
}

fn main() -> Result<(), String> {
    let p = BubbleProbe::new()?;
    let r = p.index_rules()?;
    let bubble = measure("massless_s_channel_bubble", p.0, r)?;
    let p = TriangleProbe::new()?;
    let r = p.index_rules()?;
    let tri = measure("gg_D099_pinch_023", p.0, r)?;
    let p = BoxProbe::new()?;
    let r = p.index_rules()?;
    let bx = measure("gg_D099_pinch_1234", p.0, r)?;
    let p = PentagonProbe::new()?;
    let r = p.index_rules()?;
    let pent = measure("gg_D099", p.0, r)?;
    let de = TriangleConnection::new(PHYSICAL_MASS_RATIO)?;
    let prime = reconstruction_primes(1)[0];
    let point = [5, prime - 3, prime - 7];
    let coefficients = de.sample(prime, &point)?;
    let document = json!({"schema":1,"profile":if cfg!(debug_assertions){"debug assertions enabled"}else{"debug assertions disabled"},"mass_squared_ratio":"12/23","top_mass_squared":1,"physical_points_source":"../benchmarks/oracle/published.csv, paper1 and paper2","gg_graph":{"id":"e45e8e7ec872053898337745462053ed","family":"D099","native_edges_in_propagator_order":[9,8,7,5,6],"native_loop":"-k+p1-pt"},"chart":"s=2p1.p2, xij=2pi.pj in mt² units; a=(pt-p1)², b=(p2-ptbar)² in the triangle; a=2p1.pH, b=2p2.pH in the box","comparison":"12 full and top projections per family, using two rational physical events, two primes and three generic rational dimensions. Four fresh-pivot cross-checks per family.","families":[bubble,tri,bx,pent],"physical_ratio_triangle_de_probe":{"ratio":"1562500/3003289","basis":TRIANGLE_BASIS,"prime":prime,"coordinates_d_a_b":point,"ordered_labels":TriangleConnection::labels(),"coefficients":coefficients,"laporta":de.laporta.stats}});
    let text = serde_json::to_string_pretty(&document).map_err(|e| e.to_string())?;
    if let Some(path) = std::env::args_os().nth(1) {
        std::fs::write(path, format!("{text}\n")).map_err(|e| e.to_string())?;
    } else {
        println!("{text}");
    }
    Ok(())
}
