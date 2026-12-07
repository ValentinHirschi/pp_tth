use crate::ordered_scalar_bank::OrderedBank;
use pp_tth::{
    kinematics::{Orientation, PhaseSpacePoint},
    master_bank::BankPoint,
};
use serde::Deserialize;
use serde_json::Value;
use std::{
    collections::BTreeSet,
    fs,
    path::{Path, PathBuf},
};
use symbolica::prelude::Rational;

#[derive(Deserialize)]
pub struct Ray {
    pub name: String,
    pub direction: [String; 5],
    pub endpoints: Vec<Endpoint>,
    #[serde(default)]
    raw: Option<PathBuf>,
    #[serde(default)]
    errors: Option<PathBuf>,
    #[serde(default)]
    elementary: Option<PathBuf>,
    #[serde(default)]
    certificate: Option<PathBuf>,
}
#[derive(Deserialize)]
pub struct Endpoint {
    pub point: String,
    pub parameter: String,
}
pub struct Destination {
    pub name: String,
    pub parameter: Rational,
    pub at: BankPoint,
    pub kinematics: PhaseSpacePoint,
}
fn fraction(s: &str) -> Result<Rational, String> {
    s.parse::<rug::Rational>()
        .map(Rational::from)
        .map_err(|e| format!("invalid rational {s}: {e}"))
}
impl Ray {
    pub fn load(selection: &str, controls: &Path) -> Result<(Self, PathBuf), String> {
        if !matches!(selection, "s" | "mixed") {
            let filename = Path::new(selection);
            let s =
                fs::read_to_string(filename).map_err(|e| format!("{}: {e}", filename.display()))?;
            return Ok((
                serde_json::from_str(&s).map_err(|e| e.to_string())?,
                filename.parent().unwrap_or(Path::new(".")).to_owned(),
            ));
        }
        let mixed = selection == "mixed";
        let (stem, prefix, certificate, direction) = if mixed {
            (
                "mixed",
                "authors_mix",
                "authors_mixed_path.json",
                ["1", "1/3", "-1/4", "1/5", "-1/6"],
            )
        } else {
            (
                "physical",
                "authors_s",
                "authors_nearby_path.json",
                ["1", "0", "0", "0", "0"],
            )
        };
        let raw = PathBuf::from(format!("ordered_scalar_authors_{stem}.csv"));
        let errors = PathBuf::from(format!("ordered_scalar_authors_{stem}_errors.csv"));
        let elementary = PathBuf::from(format!("ordered_elementary_authors_{stem}.csv"));
        // Two-argument s-only invocations may supply MadLoop as a standalone CSV.
        let scalar_files = mixed || controls.join(&raw).exists() || controls.join(&errors).exists();
        let ray = Self {
            name: selection.into(),
            direction: direction.map(str::to_owned),
            endpoints: (1..=3)
                .map(|k| Endpoint {
                    point: format!("{prefix}{k}"),
                    parameter: format!("{k}/1000"),
                })
                .collect(),
            raw: scalar_files.then_some(raw),
            errors: scalar_files.then_some(errors),
            elementary: (mixed || controls.join(&elementary).exists()).then_some(elementary),
            certificate: Some(certificate.into()),
        };
        Ok((ray, controls.to_owned()))
    }
    pub fn exact_direction(&self) -> Result<[Rational; 5], String> {
        let v = self
            .direction
            .iter()
            .map(|s| fraction(s))
            .collect::<Result<Vec<_>, _>>()?;
        if v.iter().all(|x| *x == 0) {
            return Err("zero physical ray direction".into());
        }
        v.try_into()
            .map_err(|_| "expected five physical displacements".into())
    }
    pub fn destinations(
        &self,
        anchor: &BankPoint,
        mt: f64,
        mh: f64,
        direction: &[Rational; 5],
    ) -> Result<Vec<Destination>, String> {
        let mut names = BTreeSet::new();
        let mut displacements = BTreeSet::new();
        if self.endpoints.is_empty() {
            return Err("ray needs at least one endpoint".into());
        }
        self.endpoints
            .iter()
            .map(|ep| {
                let z = fraction(&ep.parameter)?;
                if ep.point.is_empty()
                    || !names.insert(ep.point.clone())
                    || !displacements.insert(z.clone())
                {
                    return Err("empty or repeated endpoint identity or parameter".into());
                }
                let at = anchor
                    .displaced(std::slice::from_ref(direction), std::slice::from_ref(&z))
                    .map_err(|e| e.to_string())?;
                let kinematics = PhaseSpacePoint::from_invariants(
                    at.coordinates.each_ref().map(|x| x.to_f64()),
                    mt,
                    mh,
                    Orientation::Negative,
                )
                .map_err(|e| format!("{}: {e}", ep.point))?;
                Ok(Destination {
                    name: ep.point.clone(),
                    parameter: z,
                    at,
                    kinematics,
                })
            })
            .collect()
    }
    pub fn scalar_controls(&self, dir: &Path) -> Result<Option<OrderedBank>, String> {
        match (&self.raw, &self.errors) {
            (None, None) if self.elementary.is_none() => Ok(None),
            (Some(raw), Some(errors)) => OrderedBank::load_paths(
                &dir.join(raw),
                &dir.join(errors),
                self.elementary.as_ref().map(|x| dir.join(x)).as_deref(),
            )
            .map(Some),
            _ => Err("scalar controls require raw and error CSVs".into()),
        }
    }
    pub fn certified_path(
        &self,
        dir: &Path,
        events: &[Destination],
        direction: &[Rational; 5],
    ) -> Result<Value, String> {
        let Some(file) = &self.certificate else {
            return Ok(Value::Null);
        };
        let path = dir.join(file);
        let source = if self.name == "s" && !path.exists() {
            include_str!("../../benchmarks/oracle/authors_nearby_path.json").to_owned()
        } else {
            fs::read_to_string(&path).map_err(|e| format!("{}: {e}", path.display()))?
        };
        let v: Value = serde_json::from_str(&source).map_err(|e| e.to_string())?;
        if let Some(d) = v.get("direction") {
            let values = d
                .as_array()
                .ok_or("certificate direction must be a vector")?;
            let exact = values
                .iter()
                .map(|x| fraction(x.as_str().ok_or("missing rational in certificate")?))
                .collect::<Result<Vec<_>, String>>()?;
            if exact != direction {
                return Err("certificate ray direction differs from selected direction".into());
            }
        }
        if let Some(list) = v.get("events").and_then(Value::as_array) {
            for event in events {
                let entry = list
                    .iter()
                    .find(|e| e["point"].as_str() == Some(&event.name))
                    .ok_or_else(|| format!("no independent momentum for {}", event.name))?;
                if fraction(
                    entry["parameter"]
                        .as_str()
                        .ok_or("missing certificate endpoint parameter")?,
                )? != event.parameter
                {
                    return Err(format!("wrong scalar parameter for {}", event.name));
                }
                if let Some(coordinates) = entry.get("coordinates").and_then(Value::as_array) {
                    let exact = coordinates
                        .iter()
                        .map(|s| {
                            fraction(s.as_str().ok_or("missing exact independent coordinate")?)
                        })
                        .collect::<Result<Vec<_>, String>>()?;
                    if exact != event.at.coordinates {
                        return Err(format!(
                            "independent rational chart differs at {}",
                            event.name
                        ));
                    }
                }
                let ps: [[f64; 4]; 5] =
                    serde_json::from_value(entry["momenta_E_px_py_pz_GeV"].clone())
                        .map_err(|e| e.to_string())?;
                let native = event.kinematics.momenta();
                let scale = native[0][0].abs().max(native[1][0].abs()).max(1.0);
                let residual = native
                    .iter()
                    .flatten()
                    .zip(ps.iter().flatten())
                    .map(|(x, y)| (x - y).abs() / scale)
                    .fold(0.0, f64::max);
                if residual > 1e-11 {
                    return Err(format!(
                        "independent four-momenta disagree at {} by {residual:e} relative to beam energy",
                        event.name
                    ));
                }
            }
        }
        Ok(v)
    }
}
