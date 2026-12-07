//! Validate the physical q q̄ and gg light-quark amplitudes against MadLoop and
//! arXiv:2402.03301 Tables 1–2. Only the validation harness reads these data.
//! Run `SYMBOLICA_HIDE_BANNER=1 cargo run --release --example amplitude_probe`.
//! Pass `--born` for the fast tree and analytic finite gg check, or
//! `--boundary-cache=DIRECTORY` to reuse the verified x=16 boundary.
use std::{array, collections::BTreeMap, error::Error, f64::consts::PI, fs, time::Instant};

use pp_tth::{
    amplitude::{GgBorn, GgLightQuarkProjection, LightQuarkLoop, LightQuarkProjection, QqBorn},
    kinematics::PhaseSpacePoint,
    transport::{BubbleRoute, MasslessBubble},
};
use serde::Deserialize;
use serde_json::{Value, json};
use symbolica::{domains::float::Complex, prelude::Rational};
use symbolica_amflow::{FlowOptions, RunContext};

type Result<T> = std::result::Result<T, Box<dyn Error>>;
type Row = BTreeMap<String, String>;
const EULER: f64 = 0.577_215_664_901_532_9;

struct Event {
    name: String,
    point: PhaseSpacePoint,
    mu_squared: f64,
    paper: Option<Row>,
}

fn read_csv(name: &str) -> Result<Vec<Row>> {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("benchmarks")
        .join(name);
    let contents = fs::read_to_string(path)?;
    let mut lines = contents.lines();
    let columns = lines
        .next()
        .ok_or("CSV missing header")?
        .split(',')
        .collect::<Vec<_>>();
    lines
        .map(|line| {
            let values = line.split(',').collect::<Vec<_>>();
            if values.len() != columns.len() {
                return Err("invalid CSV field count".into());
            }
            Ok(columns
                .iter()
                .zip(values)
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .collect())
        })
        .collect()
}

// All-incoming invariants in Eq. (4); outgoing momenta here are positive energy.
fn paper_event(row: Row) -> Result<Event> {
    let fraction = |key: &str| -> Result<f64> { Ok(row[key].parse::<rug::Rational>()?.to_f64()) };
    let s = fraction("x12")?;
    let root = s.sqrt();
    let k2: f64 = 12.0 / 23.0;
    let e3 = (s - fraction("x45")?) / (2.0 * root);
    let e4 = (s - fraction("x35")?) / (2.0 * root);
    let z3 = -fraction("x23")? / root - e3;
    let z4 = e4 + fraction("x14")? / root;
    let x3 = (e3 * e3 - 1.0 - z3 * z3).sqrt();
    let tt = (k2 - s - 2.0 + 2.0 * root * (e3 + e4)) / 2.0;
    let x4 = (e3 * e4 - z3 * z4 - tt) / x3;
    let y4 = (e4 * e4 - 1.0 - z4 * z4 - x4 * x4).sqrt();
    let momenta = [
        [root / 2.0, 0.0, 0.0, root / 2.0],
        [root / 2.0, 0.0, 0.0, -root / 2.0],
        [e3, x3, 0.0, z3],
        [e4, x4, y4, z4],
        [root - e3 - e4, -x3 - x4, -y4, -z3 - z4],
    ];
    Ok(Event {
        name: row["point"].clone(),
        point: PhaseSpacePoint::new(momenta, 1.0, k2.sqrt())?,
        mu_squared: s / 4.0,
        paper: Some(row),
    })
}

#[derive(Deserialize)]
struct Input {
    #[serde(rename = "ttH_MadLoop")]
    madloop: MadLoop,
}
#[derive(Deserialize)]
struct MadLoop {
    runs: Vec<MomentumRow>,
}
#[derive(Deserialize)]
struct MomentumRow {
    id: String,
    #[serde(rename = "momenta_E_px_py_pz_GeV")]
    p: [[String; 4]; 5],
}

fn events() -> Result<Vec<Event>> {
    let file = include_str!("../benchmarks/one-loop-probes.json");
    let input: Input = serde_json::from_str(file)?;
    let mut events = Vec::new();
    for row in input.madloop.runs {
        let mut p = [[0.0; 4]; 5];
        for (output, input) in p.iter_mut().flatten().zip(row.p.iter().flatten()) {
            *output = input.parse()?;
        }
        events.push(Event {
            name: row.id,
            point: PhaseSpacePoint::new(p, 173.3, 125.0)?,
            mu_squared: 1.0,
            paper: None,
        });
    }
    for row in read_csv("oracle/published.csv")? {
        events.push(paper_event(row)?);
    }
    Ok(events)
}

fn check(label: &str, got: f64, expected: f64, abs_tol: f64, rel_tol: f64) -> Result<f64> {
    let delta = (got - expected).abs();
    if !got.is_finite() || delta > abs_tol + rel_tol * expected.abs() {
        return Err(format!("{label}: got {got:.16e}, reference {expected:.16e}").into());
    }
    Ok(delta)
}

/// Independent expansion of Γ(ε)Γ(1−ε)²/Γ(2−2ε) with scale and the
/// analytic fermion trace. Tests the real and imaginary parts through ε².
fn analytic_ratio(s: f64, mu2: f64) -> [Complex<f64>; 5] {
    let c = -1.0 / (24.0 * PI * PI);
    let z = Complex::new(5.0 / 3.0 + (mu2 / s).ln(), PI);
    let b2 = 31.0 / 18.0 - PI * PI / 12.0;
    let b3 = (197.0 - 189.0 * 1.202_056_903_159_594_2) / 81.0;
    [
        Complex::default(),
        Complex::new(c, 0.0),
        z * c,
        (z * z / 2.0 + Complex::new(b2, 0.0)) * c,
        (z * z * z / 6.0 + z * b2 + Complex::new(b3, 0.0)) * c,
    ]
}

fn validate_madloop(
    event: &Event,
    born: &QqBorn,
    virt: Option<&LightQuarkLoop>,
    data: &[Row],
) -> Result<Value> {
    let mut count = 0;
    let mut max_rel = 0.0_f64;
    let mut max_abs_zero = 0.0_f64;
    for row in data.iter().filter(|r| r["point"] == event.name) {
        let key = &row["helicity"];
        let (b, v, im) = if key == "sum" {
            (
                born.spin_colour_sum,
                virt.map(|v| v.bare_interference),
                virt.map(|v| v.imaginary_interference[2]),
            )
        } else {
            if key.len() != 4 || !key.bytes().all(|b| matches!(b, b'+' | b'-')) {
                return Err(format!("invalid helicity label {key}").into());
            }
            let i = key.bytes().fold(0, |v, c| 2 * v + usize::from(c == b'+'));
            let b = &born.helicities[i];
            (
                b.colour_sum,
                virt.map(|v| v.helicities[i].bare_interference),
                virt.map(|v| v.helicities[i].imaginary_interference[2]),
            )
        };
        let mut values = vec![("born", b)];
        if let Some(v) = v {
            values.extend([
                ("light_eps_m2", v[0]),
                ("light_eps_m1", v[1]),
                ("light_eps_0", v[2]),
            ]);
            values.push(("light_im_eps_0", im.unwrap()));
        }
        for (col, got) in values {
            let reference: f64 = row[col].parse()?;
            let delta = check(
                &format!("{} {key} {col}", event.name),
                got,
                reference,
                3e-18,
                3e-10,
            )?;
            if reference == 0.0 {
                max_abs_zero = max_abs_zero.max(delta);
            } else {
                max_rel = max_rel.max(delta / reference.abs());
            }
        }
        count += 1;
    }
    if count != 17 {
        return Err(format!(
            "{}: expected 16 helicity rows plus spin sum, got {count}",
            event.name
        )
        .into());
    }
    Ok(
        json!({"madloop_rows":count,"max_relative_nonzero":max_rel,"max_absolute_reference_zero":max_abs_zero}),
    )
}

fn validate_paper(
    event: &Event,
    row: &Row,
    born: &QqBorn,
    virt: Option<&LightQuarkLoop>,
) -> Result<Value> {
    // The paper's and this evaluator's conventions differ by the SU(3) octet
    // norm of 2. The bare loop table extracts αs/(2π), the single real
    // interference and n_l T_F; its scale factor is (4π)^ε.
    let a0 = born.spin_colour_sum / 2.0;
    let a1 = born.cdr_spin_colour_sum_eps / 2.0;
    let mut comparisons = vec![("A0", a0), ("A1", a1)];
    if let Some(v) = virt {
        let shift = (4.0 * PI).ln() - EULER - (event.mu_squared / born.top_mass.powi(2)).ln();
        let exp = [
            1.0,
            shift,
            shift * shift / 2.0,
            shift.powi(3) / 6.0,
            shift.powi(4) / 24.0,
        ];
        let normalization = 16.0 * PI * PI; // divide by T_F=1/2 and by 2 for α_s/(2π)
        let bare: [f64; 5] = array::from_fn(|i| {
            normalization
                * (0..=i)
                    .map(|j| v.bare_ratio[i - j].re * exp[j])
                    .sum::<f64>()
        });
        let cdr = |i: usize| a0 * bare[i] + a1 * bare[i - 1];
        comparisons.extend([
            ("B_l_m1", cdr(1)),
            ("B_l_0", cdr(2)),
            ("B_l_1", cdr(3)),
            (
                "ren_B_l_0",
                normalization * (a0 * v.renormalized_ratio[2].re + a1 * v.renormalized_ratio[1].re),
            ),
        ]);
    }
    let mut result = BTreeMap::new();
    for (key, got) in comparisons {
        let expected = row[key].parse()?;
        let delta = check(
            &format!("{} {key}", event.name),
            got,
            expected,
            4e-11,
            2e-12,
        )?;
        result.insert(key, json!({"computed":got,"delta":delta}));
    }
    Ok(json!(result))
}

fn validate_gg(name: &str, born: &GgBorn, data: &[Row]) -> Result<Value> {
    let mut count = 0;
    let mut max_relative = 0.0_f64;
    for row in data.iter().filter(|r| r["point"] == name) {
        let mut index = 0;
        for key in ["g1", "g2", "top", "antitop"] {
            index = 2 * index
                + match row[key].as_str() {
                    "-1" => 0,
                    "1" => 1,
                    _ => return Err(format!("invalid gg helicity {}", row[key]).into()),
                };
        }
        let expected: f64 = row["born_GeV_minus2"].parse()?;
        let value = born.helicities[index].colour_sum;
        let delta = check(&format!("gg {name} {index}"), value, expected, 2e-18, 3e-10)?;
        max_relative = max_relative.max(delta / expected.abs());
        count += 1;
    }
    if count != 16 {
        return Err(format!("{name}: expected 16 gg helicities, got {count}").into());
    }
    Ok(
        json!({"madloop_helicities":count,"max_relative":max_relative,"spin_colour_sum":born.spin_colour_sum}),
    )
}

fn validate_gg_light(
    name: &str,
    born: &GgBorn,
    values: &[[Complex<f64>; 5]; 16],
    data: &[Row],
) -> Result<Value> {
    let mut count = 0;
    let mut max_rel = 0.0_f64;
    let mut max_abs = 0.0_f64;
    for row in data.iter().filter(|r| r["point"] == name) {
        let sign = &row["helicity"];
        let (v, norm) = if sign == "sum" {
            (
                array::from_fn(|j| values.iter().fold(Complex::default(), |a, h| a + h[j])),
                born.spin_colour_sum,
            )
        } else {
            let i = sign.bytes().fold(0, |i, h| 2 * i + usize::from(h == b'+'));
            (values[i], born.helicities[i].colour_sum)
        };
        for (i, power) in ["m2", "m1", "0"].into_iter().enumerate() {
            for (part, got) in [("re", v[i].re), ("im", v[i].im)] {
                let col = format!("light_bare_{part}_eps_{power}");
                let expected: f64 = row[&col].parse()?;
                let delta = check(
                    &format!("gg {name} {sign} {col}"),
                    got,
                    expected,
                    2e-13 * norm,
                    2e-8,
                )?;
                max_abs = max_abs.max(delta);
                if expected.abs() > 1e-11 * norm {
                    max_rel = max_rel.max(delta / expected.abs());
                }
            }
        }
        count += 1;
    }
    if count != 17 {
        return Err(format!("missing gg light-quark rows for {name}").into());
    }
    Ok(json!({"rows":count,"max_absolute":max_abs,"max_relative_above_1e-11_born":max_rel}))
}

// A separate finite-part check using the UV residue and O(ε) tensor
// coefficient. This remains an oracle in the validation executable.
fn gg_analytic_finite(born: &GgBorn) -> [[Complex<f64>; 5]; 16] {
    array::from_fn(|i| {
        let h = &born.helicities[i];
        let mut result = [Complex::default(); 5];
        result[2] = (h.amplitudes[0] - h.amplitudes[1]).conj()
            * h.light_quark_current
            * (-1.0 / (4.0 * PI * PI));
        result
    })
}

fn main() -> Result<()> {
    let born_only = std::env::args().nth(1).as_deref() == Some("--born");
    let events = events()?;
    let madloop = read_csv("oracle/qqbar_madloop.csv")?;
    let gg_reference = read_csv("madloop-helicities.csv")?;
    let gg_light_reference = read_csv("oracle/gg_light.csv")?;
    let ctx = RunContext::default();
    let options = FlowOptions {
        digits: 16,
        workers: 1,
        ..Default::default()
    };
    let start = Instant::now();
    let prepared = if born_only {
        None
    } else {
        let projection = LightQuarkProjection::prepare()?;
        let gg_projection = GgLightQuarkProjection::prepare()?;
        let opts = FlowOptions {
            digits: 22,
            workers: 1,
            ..Default::default()
        };
        let (bubble, cache_hit) = match std::env::args()
            .skip(1)
            .find_map(|arg| arg.strip_prefix("--boundary-cache=").map(String::from))
        {
            Some(dir) => MasslessBubble::prepare_cached(
                Rational::from(16),
                std::path::Path::new(&dir),
                &opts,
                &ctx,
            )?,
            None => (
                MasslessBubble::prepare(Rational::from(16), &opts, &ctx)?,
                false,
            ),
        };
        eprintln!("AMF boundary cache hit: {cache_hit}");
        Some((projection, gg_projection, bubble, cache_hit))
    };
    let prepare_s = start.elapsed().as_secs_f64();
    let mut rows = Vec::new();
    for event in events {
        let start = Instant::now();
        let born = QqBorn::from_point(&event.point)?;
        let born_s = start.elapsed().as_secs_f64();
        let start = Instant::now();
        let gg = GgBorn::from_point(&event.point)?;
        let gg_born_s = start.elapsed().as_secs_f64();
        let mut flow_s = 0.0;
        let mut gg_project_s = 0.0;
        let mut gg_virt = None;
        let mut project_s = 0.0;
        let mut ratio_abs_delta = 0.0_f64;
        let virt = if let Some((projection, gg_projection, bubble, _)) = &prepared {
            let x = Rational::try_from(event.point.invariants().s12)?;
            let start = Instant::now();
            let values = bubble.evaluate(&x, &BubbleRoute::Real, &options, &ctx)?;
            flow_s = start.elapsed().as_secs_f64();
            let start = Instant::now();
            let result = projection.evaluate(&born, &values, event.mu_squared, 1)?;
            project_s = start.elapsed().as_secs_f64();
            let start = Instant::now();
            let gg_result = gg_projection.evaluate(&gg, &values, event.mu_squared, 1)?;
            gg_project_s = start.elapsed().as_secs_f64();
            // The independently derived analytic ratio is C_gg/C_qq=ε/[2(1−ε)²].
            let q_weight = analytic_ratio(born.s_hat, event.mu_squared);
            for (i, w) in gg_result.bare_weight.iter().enumerate() {
                let expected = (1..=i).fold(Complex::default(), |sum, j| {
                    sum + q_weight[i - j] * (0.5 * j as f64)
                });
                check("gg scalar Re", w.re, expected.re, 2e-14, 1e-12)?;
                check("gg scalar Im", w.im, expected.im, 2e-14, 1e-12)?;
            }
            let uv_pole = gg.spin_colour_sum / (12.0 * PI * PI);
            check(
                "gg renormalized single pole",
                gg_result.renormalized_interference[1].re,
                uv_pole,
                2e-15,
                1e-12,
            )?;
            gg_virt = Some(gg_result);
            for (got, expected) in result
                .bare_ratio
                .iter()
                .zip(analytic_ratio(born.s_hat, event.mu_squared))
            {
                ratio_abs_delta =
                    ratio_abs_delta.max(check("analytic Re", got.re, expected.re, 2e-14, 1e-12)?);
                ratio_abs_delta =
                    ratio_abs_delta.max(check("analytic Im", got.im, expected.im, 2e-14, 1e-12)?);
            }
            let wrong_scale = projection.evaluate(&born, &values, -1.0, 1);
            if wrong_scale.is_ok() {
                return Err("negative μ² was accepted".into());
            }
            for (power, value) in result
                .epsilon_powers
                .into_iter()
                .zip(result.renormalized_ratio)
            {
                if power < 0 {
                    check(
                        "renormalized pole",
                        value.norm_squared().sqrt(),
                        0.0,
                        2e-14,
                        0.0,
                    )?;
                }
            }
            Some(result)
        } else {
            None
        };
        let reference = match &event.paper {
            Some(paper) => validate_paper(&event, paper, &born, virt.as_ref())?,
            None => validate_madloop(&event, &born, virt.as_ref(), &madloop)?,
        };
        let gg_reference = if event.paper.is_none() {
            let direct = gg_analytic_finite(&gg);
            let transported = gg_virt
                .as_ref()
                .map(|v| array::from_fn(|i| v.helicities[i].bare_interference));
            Some(json!({"born":validate_gg(&event.name, &gg, &gg_reference)?,
                "analytic_light_finite":validate_gg_light(&event.name,&gg,&direct,&gg_light_reference)?,
                "transported_light":transported.as_ref().map(|values|validate_gg_light(&event.name,&gg,values,&gg_light_reference)).transpose()?}))
        } else {
            None
        };
        rows.push(json!({"point":event.name,"born":born.spin_colour_sum,"bare_interference":virt.as_ref().map(|v|v.bare_interference),
            "reference":reference,"gg_born_reference":gg_reference,"max_analytic_complex_component_abs_delta":ratio_abs_delta,
            "seconds":{"born":born_s,"gg_born":gg_born_s,"shared_master":flow_s,"qq_all_helicity_projection":project_s,"gg_all_helicity_projection":gg_project_s}}));
    }
    println!(
        "{}",
        serde_json::to_string_pretty(
            &json!({"sector":"qqbar and gg, one closed massless-quark flavour","boundary_cache_hit":prepared.as_ref().map(|v|v.3),
        "epsilon_powers":[-2,-1,0,1,2],"preparation_seconds":prepare_s,"points":rows})
        )?
    );
    Ok(())
}
