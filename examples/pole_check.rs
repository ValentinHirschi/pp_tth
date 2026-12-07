//! Check both complex infrared poles and the bare-to-renormalized UV addition.
//! The independent MadLoop reference includes 16 spin configurations and an
//! independent spin sum at each of five ttH momenta per channel.

#[path = "pole_check/published.rs"]
mod published;

use pp_tth::amplitude::C64;
use pp_tth::families::Channel;
use pp_tth::kinematics::PhaseSpacePoint;
use pp_tth::renormalization::born_and_poles;
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::{collections::BTreeMap, time::Instant};

#[derive(Deserialize)]
struct ProbeFile {
    #[serde(rename = "ttH_MadLoop")]
    source: Probes,
}
#[derive(Deserialize)]
struct Probes {
    runs: Vec<Probe>,
}
#[derive(Deserialize)]
struct Probe {
    id: String,
    #[serde(rename = "momenta_E_px_py_pz_GeV")]
    momenta: [[String; 4]; 5],
}

#[derive(Serialize, Default)]
struct ErrorMetric {
    max_absolute: f64,
    max_over_born: f64,
    max_relative_nonzero: f64,
}

impl ErrorMetric {
    fn record(&mut self, predicted: C64, expected: C64, born: f64) -> Result<(), String> {
        let error = (predicted - expected).norm_squared().sqrt();
        let reference = expected.norm_squared().sqrt();
        if !error.is_finite() || !reference.is_finite() || !born.is_finite() || born < 0. {
            return Err("invalid reference or predicted coefficient".into());
        }
        self.max_absolute = self.max_absolute.max(error);
        if born > 0. {
            self.max_over_born = self.max_over_born.max(error / born);
        } else if error != 0. {
            return Err("nonzero coefficient for a forbidden helicity".into());
        }
        if reference > 1e-10 * born {
            self.max_relative_nonzero = self.max_relative_nonzero.max(error / reference);
        }
        Ok(())
    }
}

fn main() -> Result<(), String> {
    let data: ProbeFile = serde_json::from_str(include_str!("../benchmarks/one-loop-probes.json"))
        .map_err(|e| e.to_string())?;
    let table = include_str!("../benchmarks/oracle/full_laurent.csv");
    let mut lines = table.lines();
    let header = lines
        .next()
        .ok_or("missing CSV header")?
        .split(',')
        .collect::<Vec<_>>();
    let mut predictions = BTreeMap::new();
    let mut runtimes = BTreeMap::new();
    let mut warm_times = BTreeMap::new();
    for row in data.source.runs {
        let momenta = row
            .momenta
            .map(|p| p.map(|x| x.parse::<f64>().expect("numeric fixture")));
        let point = PhaseSpacePoint::new(momenta, 173.3, 125.).map_err(|e| e.to_string())?;
        for (name, channel) in [("qqbar", Channel::Qqbar), ("gg", Channel::Gg)] {
            let start = Instant::now();
            let result = born_and_poles(channel, &point, 1., 5)?;
            let wall = start.elapsed().as_secs_f64();
            // Time the normal Rust entry point. The already validated input
            // and JSON serialization are outside this timer.
            let samples = warm_times.entry(name).or_insert_with(Vec::new);
            for _ in 0..32 {
                let start = Instant::now();
                std::hint::black_box(born_and_poles(
                    channel,
                    std::hint::black_box(&point),
                    1.,
                    5,
                )?);
                samples.push(start.elapsed().as_secs_f64());
            }
            let mut rows: BTreeMap<String, _> = result
                .helicities
                .into_iter()
                .map(|row| {
                    let label = row
                        .helicities
                        .map(|v| if v < 0 { '-' } else { '+' })
                        .into_iter()
                        .collect();
                    (label, row.interference)
                })
                .collect();
            rows.insert("sum".into(), result.sum);
            runtimes.entry(name).or_insert_with(Vec::new).push(wall);
            predictions.insert((name, row.id.clone()), rows);
        }
    }
    let mut counts = BTreeMap::new();
    let mut metrics = BTreeMap::<&str, BTreeMap<&str, ErrorMetric>>::new();
    for line in lines {
        let values = line.split(',').collect::<Vec<_>>();
        let [channel, point, helicity, ..] = values.as_slice() else {
            return Err("invalid fixture row".into());
        };
        let predicted = predictions
            .get_mut(&(*channel, point.to_string()))
            .and_then(|p| p.remove(*helicity))
            .ok_or("duplicate or unmatched oracle row")?;
        let at = |key: &str| -> Result<f64, String> {
            let i = header
                .iter()
                .position(|x| *x == key)
                .ok_or_else(|| format!("missing column {key}"))?;
            values[i].parse::<f64>().map_err(|e| e.to_string())
        };
        let coeff = |stage: &str, power: &str| -> Result<C64, String> {
            Ok(C64::new(
                at(&format!("full_{stage}_re_eps_{power}"))?,
                at(&format!("full_{stage}_im_eps_{power}"))?,
            ))
        };
        let born = at("born")?;
        let report = metrics.entry(channel).or_default();
        report.entry("born").or_default().record(
            C64::new(predicted.born, 0.),
            C64::new(born, 0.),
            born,
        )?;
        for (i, (power, ir_key, uv_key)) in [
            ("m2", "ir_double", "uv_double"),
            ("m1", "ir_single", "uv_single"),
            ("0", "", "uv_finite"),
        ]
        .into_iter()
        .enumerate()
        {
            let ren = coeff("ren", power)?;
            if i < 2 {
                report
                    .entry(ir_key)
                    .or_default()
                    .record(predicted.ir_poles[i], ren, born)?;
            }
            report.entry(uv_key).or_default().record(
                predicted.uv_counterterm[i],
                ren - coeff("bare", power)?,
                born,
            )?;
        }
        *counts.entry(*channel).or_insert(0) += 1;
    }
    if predictions.values().any(|v| !v.is_empty()) {
        return Err("missing oracle rows".into());
    }
    let failed = metrics
        .values()
        .flat_map(|channels| channels.values())
        .any(|m| m.max_over_born > 1e-8);
    let warm: BTreeMap<_, _> = warm_times
        .into_iter()
        .map(|(name, mut times)| {
            times.sort_by(f64::total_cmp);
            let n = times.len();
            (
                name,
                json!({"calls":n, "median_seconds":(times[n/2-1]+times[n/2])/2.,
            "p95_seconds":times[(95*n).div_ceil(100)-1], "max_seconds":times[n-1]}),
            )
        })
        .collect();
    let result = json!({
        "normalization":"unit gs, unit Htt, HV, five light flavours, decoupled top, OS mass and Yukawa, mu=1 GeV; complex 2<B|V>, no incoming average",
        "comparison":"complex absolute errors; coefficient-relative entries require |reference| > 1e-10 Born",
        "rows": counts, "errors": metrics, "tree_and_operator_seconds_per_point": runtimes,
        "warm_tree_and_operator":warm, "debug_assertions":cfg!(debug_assertions),
        "published_gluon_point": published::gluon()?,
        "published_quark_points": published::quark()?,
    });
    println!("{}", serde_json::to_string_pretty(&result).unwrap());
    if failed {
        return Err("complex pole or UV difference exceeds 1e-8 Born".into());
    }
    Ok(())
}
