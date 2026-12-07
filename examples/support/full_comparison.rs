//! Common MadLoop epsilon conventions, point coordinates and signed-helicity matching.
use pp_tth::{
    kinematics::{Orientation, PhaseSpacePoint},
    master_bank::{BankPoint, PublishedBoundary},
    virtual_amplitude::FullVirtual,
};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    f64::consts::PI,
};
use symbolica::prelude::Rational;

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

pub fn physical_events() -> Result<Vec<(String, PhaseSpacePoint)>, String> {
    Ok(physical_events_with_charts()?
        .into_iter()
        .map(|(n, p, _)| (n, p))
        .collect())
}

/// The scalar oracle used the exact printed decimal momenta and mt=1733/10.
/// The numerator uses the native binary64 phase space built from the same input.
pub fn physical_events_with_charts() -> Result<Vec<(String, PhaseSpacePoint, BankPoint)>, String> {
    let file: ProbeFile =
        serde_json::from_str(include_str!("../../benchmarks/one-loop-probes.json"))
            .map_err(|e| e.to_string())?;
    let mt = Rational::from((1733, 10));
    let h = Rational::from(125) / &mt;
    let exact = |s: &str| -> Result<Rational, String> {
        let (whole, decimal) = s.split_once('.').unwrap_or((s, ""));
        let number = format!("{whole}{decimal}/1{}", "0".repeat(decimal.len()));
        number
            .parse::<rug::Rational>()
            .map(Rational::from)
            .map_err(|e| e.to_string())
    };
    file.source
        .runs
        .into_iter()
        .map(|r| {
            let mut momenta = [[0.; 4]; 5];
            let mut rational = std::array::from_fn::<_, 5, _>(|_| {
                std::array::from_fn::<_, 4, _>(|_| Rational::from(0))
            });
            for (i, v) in r.momenta.iter().enumerate() {
                for (j, s) in v.iter().enumerate() {
                    momenta[i][j] = s.parse::<f64>().map_err(|e| format!("{}: {e}", r.id))?;
                    rational[i][j] = exact(s)? / &mt;
                }
            }
            let two_dot = |i: usize, j: usize| {
                let (a, b) = (&rational[i], &rational[j]);
                (1..4).fold(&a[0] * &b[0], |x, k| x - &a[k] * &b[k]) * Rational::from(2)
            };
            let t = |i, j| Rational::from(1) - two_dot(i, j);
            let at = BankPoint {
                higgs_mass_squared: &h * &h,
                coordinates: [two_dot(0, 1), t(0, 2), t(0, 3), t(1, 2), t(1, 3)],
            };
            let p = PhaseSpacePoint::new(momenta, 173.3, 125.).map_err(|e| e.to_string())?;
            Ok((r.id, p, at))
        })
        .collect()
}

pub fn published_event() -> Result<(BankPoint, PhaseSpacePoint), String> {
    let at = PublishedBoundary::point();
    let mt = PublishedBoundary::top_mass_squared().to_f64().sqrt();
    let mh = mt * at.higgs_mass_squared.to_f64().sqrt();
    let point = PhaseSpacePoint::from_invariants(
        at.coordinates.each_ref().map(|x| x.to_f64()),
        mt,
        mh,
        Orientation::Negative,
    )
    .map_err(|e| e.to_string())?;
    Ok((at, point))
}

#[derive(Default, Serialize)]
pub struct Comparison {
    complex_coefficients: usize,
    maximum_absolute: f64,
    pub maximum_over_born: f64,
    worst: String,
}

pub const MADLOOP: &str = include_str!("../../benchmarks/oracle/full_laurent.csv");
pub const PUBLISHED_MADLOOP: &str = include_str!("../../benchmarks/oracle/literature_madloop.csv");

impl Comparison {
    fn record(&mut self, label: &str, absolute: f64, scaled: f64) {
        self.complex_coefficients += 1;
        self.maximum_absolute = self.maximum_absolute.max(absolute);
        if scaled > self.maximum_over_born {
            self.maximum_over_born = scaled;
            self.worst = label.into();
        }
    }
}

pub fn compare(
    value: &FullVirtual,
    channel: &str,
    name: &str,
    text: &str,
) -> Result<Comparison, String> {
    Ok(compare_detail(value, channel, name, text)?.summary)
}

#[derive(Default, Serialize)]
pub struct ComparisonDetail {
    pub summary: Comparison,
    pub by_scheme_and_power: BTreeMap<String, Comparison>,
    pub maximum_born_difference: f64,
    pub helicities: Vec<Value>,
}

pub fn compare_detail(
    value: &FullVirtual,
    channel: &str,
    name: &str,
    text: &str,
) -> Result<ComparisonDetail, String> {
    compare_detail_at_scale(value, channel, name, text, None)
}

pub fn compare_detail_at_scale(
    value: &FullVirtual,
    channel: &str,
    name: &str,
    text: &str,
    scale: Option<&str>,
) -> Result<ComparisonDetail, String> {
    let mut lines = text.lines();
    let columns: BTreeMap<_, _> = lines
        .next()
        .ok_or("empty MadLoop reference")?
        .split(',')
        .enumerate()
        .map(|(i, s)| (s, i))
        .collect();
    let mut report = ComparisonDetail::default();
    let mut seen = BTreeSet::new();
    for line in lines {
        let data: Vec<_> = line.split(',').collect();
        let read = |key: &str| -> Result<&str, String> {
            let i = columns
                .get(key)
                .ok_or_else(|| format!("missing reference column {key}"))?;
            data.get(*i)
                .copied()
                .ok_or_else(|| format!("missing reference field {key}"))
        };
        if read("channel")? != channel || read("point")? != name {
            continue;
        }
        if let Some(scale) = scale
            && read("scale")? != scale
        {
            continue;
        }
        let h = read("helicity")?;
        if !seen.insert(h) {
            return Err(format!("duplicate MadLoop helicity {name}/{h}"));
        }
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
        let ref_born = read("born")?.parse::<f64>().map_err(|e| e.to_string())?;
        report.maximum_born_difference =
            report.maximum_born_difference.max((born - ref_born).abs());
        let mut residuals = Vec::new();
        for (scheme, actual) in [("bare", bare), ("ren", ren)] {
            for (j, &eps) in value
                .epsilon_powers
                .iter()
                .enumerate()
                .filter(|(_, e)| **e <= 0)
            {
                let expected = |part: &str| -> Result<f64, String> {
                    let get = |power: &str| {
                        read(&format!("full_{scheme}_{part}_eps_{power}"))?
                            .parse::<f64>()
                            .map_err(|e| e.to_string())
                    };
                    match eps {
                        -2 => get("m2"),
                        -1 => get("m1"),
                        0 => Ok(get("0")? - PI * PI / 12. * get("m2")?),
                        _ => Err("unsupported expected MadLoop order".into()),
                    }
                };
                let expected = [expected("re")?, expected("im")?];
                let difference = [actual[j].re - expected[0], actual[j].im - expected[1]];
                let delta = difference[0].hypot(difference[1]);
                if !delta.is_finite() {
                    return Err(format!("nonfinite comparison of {name}/{h}"));
                }
                let scaled = delta / born.max(value.born * 1e-12);
                let key = format!("{scheme}/epsilon^{eps}");
                let label = format!("{h}/{key}");
                report.summary.record(&label, delta, scaled);
                report
                    .by_scheme_and_power
                    .entry(key)
                    .or_default()
                    .record(&label, delta, scaled);
                residuals.push(json!({"scheme":scheme,"epsilon":eps,"reference":expected,"computed":[actual[j].re,actual[j].im],"difference":difference,"absolute_over_born":scaled}));
            }
        }
        report.helicities.push(json!({"helicity":h,"reference_born":ref_born,"computed_born":born,"residuals":residuals}));
    }
    if seen.len() != 17 || !seen.contains("sum") {
        return Err(format!(
            "incomplete independent event {name}/{channel}: {} helicity and sum rows",
            seen.len()
        ));
    }
    Ok(report)
}

#[derive(Deserialize)]
pub struct Publication {
    #[serde(rename = "mu_GeV")]
    pub mu: f64,
    alpha_s: String,
    yt: String,
    #[serde(rename = "renormalized_real_interference_GeV_minus2")]
    pub real: [f64; 5],
}

impl Publication {
    pub fn load() -> Result<Self, String> {
        serde_json::from_str(include_str!(
            "../../benchmarks/renormalization/buccioni-one-loop.json"
        ))
        .map_err(|e| e.to_string())
    }
    fn physical_scale(&self) -> Result<f64, String> {
        let rational = |s: &str| {
            s.parse::<rug::Rational>()
                .map(|q| q.to_f64())
                .map_err(|e| e.to_string())
        };
        Ok((4. * PI * rational(&self.alpha_s)?).powi(3) * rational(&self.yt)?.powi(2) / 256.)
    }

    pub fn uncertainty_budget(&self, result: &FullVirtual) -> Result<Value, String> {
        let scale = self.physical_scale()?;
        let n = result.epsilon_powers.len();
        let mut coefficients = [[0.; 5]; 5];
        for j in 0..n {
            let mut native = [pp_tth::amplitude::C64::default(); 5];
            native[j].re = 1.;
            let converted = pp_tth::renormalization::gluon_publication(
                native,
                0.,
                5,
                result.mu_squared,
                PublishedBoundary::top_mass_squared().to_f64().sqrt(),
            )?;
            for i in j..n {
                coefficients[i][j] = converted[i].re.abs() * scale;
            }
        }
        let propagate = |bounds: &[f64]| {
            coefficients[..n]
                .iter()
                .map(|r| r.iter().zip(bounds).map(|(a, b)| a * b).sum::<f64>())
                .collect::<Vec<_>>()
        };
        Ok(json!({
            "spin_colour_coherent_scalar_abs_GeV_minus2":propagate(&result.master_abs_error),
            "numerator_binary64_epsilon_sensitivity_GeV_minus2":propagate(&result.numerator_roundoff_sensitivity),
            "final_contraction_roundoff_estimate_GeV_minus2":propagate(&result.projection_roundoff_estimate)
        }))
    }

    pub fn compare(&self, result: &FullVirtual) -> Result<([f64; 5], Vec<f64>, Vec<bool>), String> {
        let n = result.epsilon_powers.len();
        let native = std::array::from_fn(|i| {
            result
                .renormalized_interference
                .get(i)
                .copied()
                .unwrap_or_default()
        });
        let scale = self.physical_scale()?;
        let paper = pp_tth::renormalization::gluon_publication(
            native,
            result.born,
            5,
            result.mu_squared,
            PublishedBoundary::top_mass_squared().to_f64().sqrt(),
        )?
        .map(|x| x.re * scale);
        let residuals = paper[..n]
            .iter()
            .zip(&self.real)
            .map(|(x, y)| x - y)
            .collect::<Vec<_>>();
        let tolerances = [5.01e-16, 5.01e-15, 5.01e-16, 5.01e-15, 5.01e-15];
        let in_printed_precision = residuals
            .iter()
            .zip(tolerances)
            .map(|(d, t)| d.abs() <= t)
            .collect::<Vec<_>>();
        Ok((paper, residuals, in_printed_precision))
    }
}
