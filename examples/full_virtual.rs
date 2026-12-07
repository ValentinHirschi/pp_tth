//! Run a complete native channel at the archived and a nearby physical point.
//! Usage: full_virtual qqbar|gg CACHE [last_epsilon_power] [source_digits]

use pp_tth::families::Channel;
use pp_tth::kinematics::PhaseSpacePoint;
use pp_tth::master_bank::{BankPoint, PhysicalConnection};
use pp_tth::virtual_amplitude::{FullVirtual, VirtualProcess};
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::{array, collections::BTreeMap, f64::consts::PI, path::Path, time::Instant};
use symbolica_amflow::{FlowOptions, RunContext};

#[derive(Deserialize)]
struct ProbeFile {
    #[serde(rename = "ttH_MadLoop")]
    source: ReferencePoints,
}
#[derive(Deserialize)]
struct ReferencePoints {
    runs: Vec<ReferencePoint>,
}
#[derive(Deserialize)]
struct ReferencePoint {
    id: String,
    #[serde(rename = "momenta_E_px_py_pz_GeV")]
    momenta: [[String; 4]; 5],
}

#[derive(Default, Serialize)]
struct Comparison {
    complex_coefficients: usize,
    maximum_absolute: f64,
    maximum_over_born: f64,
    worst: String,
}

fn compare(value: &FullVirtual, channel: &str, name: &str) -> Result<Comparison, String> {
    let text = include_str!("../benchmarks/oracle/full_laurent.csv");
    let mut lines = text.lines();
    let columns: BTreeMap<_, _> = lines
        .next()
        .unwrap()
        .split(',')
        .enumerate()
        .map(|(i, s)| (s, i))
        .collect();
    let mut summary = Comparison::default();
    let mut seen = 0;
    for line in lines {
        let data: Vec<_> = line.split(',').collect();
        if data[columns["channel"]] != channel || data[columns["point"]] != name {
            continue;
        }
        seen += 1;
        let h = data[columns["helicity"]];
        let (born, bare, ren) = if h == "sum" {
            (
                value.born,
                &value.bare_interference,
                &value.renormalized_interference,
            )
        } else {
            let row = value
                .helicities
                .iter()
                .find(|r| {
                    r.helicities
                        .iter()
                        .map(|x| if *x > 0 { '+' } else { '-' })
                        .eq(h.chars())
                })
                .ok_or_else(|| format!("missing computed helicity {h}"))?;
            (
                row.born,
                &row.bare_interference,
                &row.renormalized_interference,
            )
        };
        for (scheme, actual) in [("bare", bare), ("ren", ren)] {
            for (j, &eps) in value
                .epsilon_powers
                .iter()
                .enumerate()
                .filter(|(_, e)| **e <= 0)
            {
                let expected = |part: &str| -> Result<f64, String> {
                    let read = |pow: &str| -> Result<f64, String> {
                        let key = format!("full_{scheme}_{part}_eps_{pow}");
                        data[columns[key.as_str()]]
                            .parse::<f64>()
                            .map_err(|e| e.to_string())
                    };
                    match eps {
                        -2 => read("m2"),
                        -1 => read("m1"),
                        // Convert the MadLoop prefactor into the e^(γ_E ε) MS-bar convention.
                        0 => Ok(read("0")? - (PI * PI / 12.) * read("m2")?),
                        _ => unreachable!(),
                    }
                };
                let delta = (actual[j].re - expected("re")?).hypot(actual[j].im - expected("im")?);
                if !delta.is_finite() {
                    return Err(format!("non-finite comparison of {name}/{h}"));
                }
                summary.complex_coefficients += 1;
                summary.maximum_absolute = summary.maximum_absolute.max(delta);
                // Exact helicity zeros use an absolute scale tied to the full spin sum.
                let scaled = delta / born.max(value.born * 1e-12);
                if scaled > summary.maximum_over_born {
                    summary.maximum_over_born = scaled;
                    summary.worst = format!("{h}/{scheme}/epsilon^{eps}");
                }
            }
        }
    }
    if seen != 17 {
        return Err(format!("incomplete independent event {name}"));
    }
    Ok(summary)
}

fn main() -> Result<(), String> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if !(2..=4).contains(&args.len()) {
        return Err("expected qqbar|gg CACHE [last epsilon power] [source digits]".into());
    }
    let channel = match args[0].as_str() {
        "gg" => Channel::Gg,
        "qqbar" => Channel::Qqbar,
        _ => return Err("unknown channel".into()),
    };
    let last = args
        .get(2)
        .map_or(Ok(0), |s| s.parse::<i32>())
        .map_err(|e| e.to_string())?;
    let digits = args
        .get(3)
        .map_or(Ok(12), |s| s.parse::<u32>())
        .map_err(|e| e.to_string())?;
    let fixture: ProbeFile =
        serde_json::from_str(include_str!("../benchmarks/one-loop-probes.json"))
            .map_err(|e| e.to_string())?;
    let points = fixture
        .source
        .runs
        .iter()
        .take(2)
        .map(|r| {
            let p = r
                .momenta
                .clone()
                .map(|v| v.map(|x| x.parse::<f64>().expect("decimal fixture")));
            PhaseSpacePoint::new(p, 173.3, 125.).map_err(|e| e.to_string())
        })
        .collect::<Result<Vec<_>, _>>()?;
    let start = Instant::now();
    let process = VirtualProcess::new(channel)?;
    let preparation = start.elapsed().as_secs_f64();
    eprintln!("Compiled channel numerator programs in {preparation:.3}s");
    let mut projections = Vec::new();
    let mut required = last;
    for point in &points {
        let weights = process.project_at(point, last)?;
        required = required.max(weights.highest_master_power_needed());
        eprintln!(
            "Projected {} master columns, master depth {required}",
            weights.master_order().len()
        );
        projections.push(weights);
    }
    let anchor = BankPoint::from_point(&points[0]).map_err(|e| e.to_string())?;
    let nearby = BankPoint::from_point(&points[1]).map_err(|e| e.to_string())?;
    let direction = array::from_fn(|i| &nearby.coordinates[i] - &anchor.coordinates[i]);
    let source = FlowOptions {
        digits,
        workers: 1,
        ..Default::default()
    };
    let warm = FlowOptions {
        digits: digits.saturating_sub(3).max(1),
        guard_digits: 6,
        workers: 1,
        ..Default::default()
    };
    let ctx = RunContext::default();
    let t = Instant::now();
    let connection = PhysicalConnection::new(&process.catalog, anchor, vec![direction])
        .map_err(|e| e.to_string())?;
    let connection_seconds = t.elapsed().as_secs_f64();
    let group_sizes = connection
        .source_plan
        .groups
        .iter()
        .map(|g| g.targets.len())
        .collect::<Vec<_>>();
    eprintln!(
        "Physical connection built in {connection_seconds:.3}s, AMF group sizes {group_sizes:?}"
    );
    let t = Instant::now();
    let (bank, hit) = connection
        .prepare_cached(Path::new(&args[1]), required, &source, &ctx)
        .map_err(|e| e.to_string())?;
    let boundary_seconds = t.elapsed().as_secs_f64();
    let mut results = vec![];
    let mut worst = 0f64;
    for (i, weights) in projections.iter().enumerate() {
        let value = weights.evaluate(&bank, 1., &warm, &ctx)?;
        let name = &fixture.source.runs[i].id;
        let comparison = compare(&value, &args[0], name)?;
        worst = worst.max(comparison.maximum_over_born);
        results.push(json!({"point":name,"madloop_comparison":comparison,"result":value}));
    }
    println!("{}",serde_json::to_string(&json!({"compiled_program_seconds":preparation,"physical_connection_seconds":connection_seconds,
        "boundary_seconds":boundary_seconds,"boundary_cache_hit":hit,"source_digits":digits,"amf_group_sizes":group_sizes,"points":results})).map_err(|e|e.to_string())?);
    if worst > 1e-7 {
        return Err(format!(
            "full native Born-scaled MadLoop discrepancy {worst:e} exceeds 1e-7"
        ));
    }
    Ok(())
}
