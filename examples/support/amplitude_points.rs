use pp_tth::kinematics::PhaseSpacePoint;
use serde::Deserialize;
use std::{collections::BTreeMap, error::Error, fs};

pub type Result<T> = std::result::Result<T, Box<dyn Error>>;
pub type Row = BTreeMap<String, String>;

pub struct Event {
    pub name: String,
    pub point: PhaseSpacePoint,
    pub mu_squared: f64,
    pub paper: Option<Row>,
}

pub fn read_csv(name: &str) -> Result<Vec<Row>> {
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

pub fn events() -> Result<Vec<Event>> {
    let file = include_str!("../../benchmarks/one-loop-probes.json");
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

pub fn check(label: &str, got: f64, expected: f64, abs_tol: f64, rel_tol: f64) -> Result<f64> {
    let delta = (got - expected).abs();
    if !got.is_finite() || delta > abs_tol + rel_tol * expected.abs() {
        return Err(format!("{label}: got {got:.16e}, reference {expected:.16e}").into());
    }
    Ok(delta)
}
