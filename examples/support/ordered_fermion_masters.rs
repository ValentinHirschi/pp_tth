//! Read the independently published ttH scalar bank at its physical 1 TeV point.
use super::Result;
use pp_tth::{
    families::ScalarSector,
    kinematics::{Orientation, PhaseSpacePoint},
    master_bank::BankPoint,
    two_loop::double_polarization::OrderedFermionMasters,
};
use serde::Deserialize;
use serde_json::Value;
use symbolica::prelude::{Float, Rational};
use symbolica_amflow::{ComplexFloat, Precision};
#[derive(Deserialize)]
struct Entry {
    power: i32,
    re: String,
    im: String,
    absolute_error: String,
}
#[derive(Deserialize)]
struct Master {
    key: ScalarSector,
    coefficients: Vec<Entry>,
}
#[derive(Deserialize)]
struct IndependentBank {
    source: String,
    original_sha256: Value,
    coordinates: Vec<String>,
    h: String,
    #[serde(rename = "mt_squared_GeV2")]
    mt2: String,
    master_rows: Vec<Master>,
}
fn rational(s: &str) -> Result<Rational> {
    Ok(Rational::from(s.parse::<rug::Rational>()?))
}

pub(super) struct PublishedBankSample {
    pub source: String,
    pub hashes: Value,
    pub point: BankPoint,
    pub event: PhaseSpacePoint,
    pub mt2: f64,
    pub order: Vec<ScalarSector>,
    values: Vec<Vec<ComplexFloat>>,
    errors: Vec<Vec<Float>>,
}
impl PublishedBankSample {
    pub fn load(file: &str) -> Result<Self> {
        let data: IndependentBank =
            serde_json::from_reader(std::io::BufReader::new(std::fs::File::open(file)?))?;
        let coordinates = data
            .coordinates
            .iter()
            .map(|s| rational(s))
            .collect::<Result<Vec<_>>>()?
            .try_into()
            .map_err(|_| "five physical coordinates required")?;
        let point = BankPoint {
            coordinates,
            higgs_mass_squared: rational(&data.h)?,
        };
        let mt2 = rational(&data.mt2)?.to_f64();
        let event = PhaseSpacePoint::from_invariants(
            point.coordinates.each_ref().map(|v| v.to_f64()),
            mt2.sqrt(),
            (mt2 * point.higgs_mass_squared.to_f64()).sqrt(),
            Orientation::Negative,
        )?;
        let p = Precision::decimal(70)?;
        let order = data
            .master_rows
            .iter()
            .map(|r| r.key.clone())
            .collect::<Vec<_>>();
        let mut coefficients = Vec::new();
        let mut errors = Vec::new();
        for power in -2..=2 {
            let mut values = Vec::new();
            let mut err = Vec::new();
            for r in &data.master_rows {
                let row = r
                    .coefficients
                    .iter()
                    .find(|c| c.power == power)
                    .ok_or("missing published scalar coefficient")?;
                values.push(p.parse(&row.re, &row.im)?);
                err.push(p.parse(&row.absolute_error, "0")?.re);
            }
            coefficients.push(values);
            errors.push(err);
        }
        Ok(Self {
            source: data.source,
            hashes: data.original_sha256,
            point,
            event,
            mt2,
            order,
            values: coefficients,
            errors,
        })
    }
    pub fn bank(&self) -> OrderedFermionMasters<'_> {
        OrderedFermionMasters {
            point: &self.point,
            order: &self.order,
            coefficients: &self.values,
            absolute_errors: &self.errors,
        }
    }
}
