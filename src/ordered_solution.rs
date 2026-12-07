//! Portable one-loop scalar output in raw dᴰk/(iπᴰ⁄²), using mt²=1 and
//! the Feynman +i0 prescription. Powers and scalar columns are explicit.
use crate::{contraction::MasterValues, families::ScalarSector, master_bank::BankPoint};
use serde::Deserialize;
use std::{
    collections::BTreeSet,
    fs::File,
    io::{BufReader, Read},
    path::Path,
};
use symbolica::prelude::{Float, Rational};
use symbolica_amflow::ComplexFloat;

pub struct OrderedPhysicalSolution {
    pub event: Option<String>,
    pub channel: Option<String>,
    pub point: BankPoint,
    pub masters: Vec<ScalarSector>,
    pub first_power: i32,
    pub last_power: i32,
    pub working_bits: u32,
    pub verified_digits: u32,
    pub accepted_charts: usize,
    pub coefficients: Vec<Vec<ComplexFloat>>,
    pub errors: Vec<Vec<Float>>,
    pub transport_errors: Vec<Vec<Float>>,
}

impl MasterValues for OrderedPhysicalSolution {
    fn coefficients(&self) -> &[Vec<ComplexFloat>] {
        &self.coefficients
    }
    fn errors(&self) -> &[Vec<Float>] {
        &self.errors
    }
    fn verified_digits(&self) -> u32 {
        self.verified_digits
    }
    fn accepted_charts(&self) -> usize {
        self.accepted_charts
    }
}

#[derive(Deserialize)]
struct Chart {
    h: String,
    coordinates: [String; 5],
}
#[derive(Deserialize)]
struct Raw {
    schema: String,
    event: Option<String>,
    channel: Option<String>,
    point: Chart,
    masters: Vec<ScalarSector>,
    first_power: i32,
    last_power: i32,
    working_bits: u32,
    verified_digits: u32,
    accepted_charts: usize,
    values: Vec<Vec<[String; 4]>>,
}

impl OrderedPhysicalSolution {
    pub fn load(path: impl AsRef<Path>) -> Result<Self, String> {
        let f = File::open(path.as_ref())
            .map_err(|e| format!("cannot open {}: {e}", path.as_ref().display()))?;
        Self::read(BufReader::new(f))
    }

    pub fn read(input: impl Read) -> Result<Self, String> {
        let raw: Raw = serde_json::from_reader(input)
            .map_err(|e| format!("invalid ordered physical scalar JSON: {e}"))?;
        if raw.schema != "ttH-ordered-physical-master-solution-v1"
            || raw.first_power != -2
            || raw.last_power < raw.first_power
            || raw.working_bits < 2
            || raw.verified_digits == 0
            || raw.values.len() as i64 != i64::from(raw.last_power) - i64::from(raw.first_power) + 1
            || raw.masters.is_empty()
            || raw.masters.iter().collect::<BTreeSet<_>>().len() != raw.masters.len()
            || raw.values.iter().any(|v| v.len() != raw.masters.len())
        {
            return Err(
                "invalid scalar solution version, dimensions, precision or repeated master".into(),
            );
        }
        let rational = |s: &str| {
            s.parse::<rug::Rational>()
                .map(Rational::from)
                .map_err(|e| e.to_string())
        };
        let [s, t13, t14, t23, t24] = &raw.point.coordinates;
        let point = BankPoint {
            higgs_mass_squared: rational(&raw.point.h)?,
            coordinates: [
                rational(s)?,
                rational(t13)?,
                rational(t14)?,
                rational(t23)?,
                rational(t24)?,
            ],
        };
        let number = |s: &str| -> Result<rug::Float, String> {
            let f = rug::Float::with_val(
                raw.working_bits,
                rug::Float::parse(s).map_err(|e| e.to_string())?,
            );
            if !f.is_finite() {
                return Err("non-finite scalar or uncertainty in ordered solution".into());
            }
            Ok(f)
        };
        let (mut coefficients, mut errors, mut transport_errors) = (
            Vec::with_capacity(raw.values.len()),
            Vec::with_capacity(raw.values.len()),
            Vec::with_capacity(raw.values.len()),
        );
        for row in raw.values {
            let (mut values, mut bounds, mut transported) = (
                Vec::with_capacity(row.len()),
                Vec::with_capacity(row.len()),
                Vec::with_capacity(row.len()),
            );
            for [r, i, e, t] in row {
                let total = number(&e)?;
                let local = number(&t)?;
                if local < 0 || total < local {
                    return Err(
                        "scalar total error must cover its nonnegative transport error".into(),
                    );
                }
                let f = |x| Float::with_val(raw.working_bits, x);
                values.push(ComplexFloat::new(f(number(&r)?), f(number(&i)?)));
                bounds.push(f(total));
                transported.push(f(local));
            }
            coefficients.push(values);
            errors.push(bounds);
            transport_errors.push(transported);
        }
        Ok(Self {
            event: raw.event,
            channel: raw.channel,
            point,
            masters: raw.masters,
            first_power: raw.first_power,
            last_power: raw.last_power,
            working_bits: raw.working_bits,
            verified_digits: raw.verified_digits,
            accepted_charts: raw.accepted_charts,
            coefficients,
            errors,
            transport_errors,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;
    use symbolica::prelude::RealLike;

    #[test]
    fn preserves_ordered_measures_and_rejects_an_impossible_error_budget() {
        let mut file = json!({"schema":"ttH-ordered-physical-master-solution-v1","event":"control","channel":"gg",
           "point":{"h":"1/2","coordinates":["16","-3","-5","-4","-3"]},
           "masters":[{"masses":["top"],"intervals":[]}],"first_power":-2,"last_power":-2,
           "working_bits":120,"verified_digits":16,"accepted_charts":3,
           "values":[[["1.25","-0.5","2e-15","1e-15"]]]});
        let checked = OrderedPhysicalSolution::read(file.to_string().as_bytes()).unwrap();
        assert_eq!(checked.point.higgs_mass_squared, Rational::from((1, 2)));
        assert_eq!(checked.coefficients()[0][0].im.to_f64(), -0.5);
        assert_eq!(checked.errors()[0][0].to_f64(), 2e-15);
        assert_eq!(checked.transport_errors[0][0].to_f64(), 1e-15);
        file["values"][0][0][3] = json!("3e-15");
        assert!(OrderedPhysicalSolution::read(file.to_string().as_bytes()).is_err());
    }
}
