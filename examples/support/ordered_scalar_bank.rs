use pp_tth::families::ScalarSector;
use serde_json::Value;
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, fs, path::Path};
use symbolica::domains::float::RealLike;
use symbolica_amflow::{LaurentExpansion, Precision};

type Row = BTreeMap<String, String>;
type Address = (String, String, usize);

fn csv(path: &Path) -> Result<BTreeMap<Address, Row>, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut lines = text.lines();
    let header: Vec<_> = lines
        .next()
        .ok_or("empty oracle table")?
        .split(',')
        .collect();
    let mut table = BTreeMap::new();
    for (i, line) in lines.enumerate() {
        let fields: Vec<_> = line.split(',').collect();
        if fields.len() != header.len() {
            return Err(format!(
                "{} row {} has incorrect width",
                path.display(),
                i + 2
            ));
        }
        let row: Row = header
            .iter()
            .zip(fields)
            .map(|(k, v)| (k.to_string(), v.to_owned()))
            .collect();
        let key = (
            field(&row, "point")?.into(),
            field(&row, "channel")?.into(),
            field(&row, "column")?
                .parse::<usize>()
                .map_err(|e| e.to_string())?,
        );
        if table.insert(key.clone(), row).is_some() {
            return Err(format!("duplicate scalar {key:?} in {}", path.display()));
        }
    }
    Ok(table)
}
fn field<'a>(r: &'a Row, key: &str) -> Result<&'a str, String> {
    r.get(key)
        .map(String::as_str)
        .ok_or_else(|| format!("missing oracle field {key}"))
}
fn verified_digits(error: f64, magnitude: f64) -> u32 {
    if error == 0.0 {
        45
    } else {
        (-(error / magnitude.max(1.0)).log10())
            .floor()
            .clamp(0.0, 45.0) as u32
    }
}
fn hash(key: &Value) -> Result<String, String> {
    Ok(format!(
        "{:x}",
        Sha256::digest(serde_json::to_vec(key).map_err(|e| e.to_string())?)
    ))
}

pub struct OrderedBank {
    raw: BTreeMap<Address, Row>,
    errors: BTreeMap<Address, Row>,
    positive: BTreeMap<Address, Row>,
    keys: Value,
}

impl OrderedBank {
    pub fn load(dir: &Path) -> Result<Self, String> {
        let positive = dir.join("ordered_elementary_positive.csv");
        Self::load_paths(
            &dir.join("ordered_scalar_bank.csv"),
            &dir.join("ordered_scalar_errors.csv"),
            positive.is_file().then_some(positive.as_path()),
        )
    }

    pub fn load_paths(raw: &Path, errors: &Path, positive: Option<&Path>) -> Result<Self, String> {
        let keys: Value =
            serde_json::from_str(include_str!("../../benchmarks/master-bank-keys.json"))
                .map_err(|e| e.to_string())?;
        Ok(Self {
            raw: csv(raw)?,
            errors: csv(errors)?,
            positive: positive.map(csv).transpose()?.unwrap_or_default(),
            keys,
        })
    }

    /// Overlay verified positive-order tadpole and bubble cells on a separately
    /// measured ordered bank. Other topologies and epsilon orders retain their
    /// own scalar provenance. Errors follow each replaced coefficient.
    pub fn supplement_elementary(
        &self,
        point: &str,
        channel: &str,
        keys: &[ScalarSector],
        dest: &mut [LaurentExpansion],
        through: i32,
    ) -> Result<usize, String> {
        if dest.len() != keys.len() {
            return Err("mismatched destination master count".into());
        }
        let source = self.series(point, channel, keys)?;
        let mut count = 0;
        for (j, _) in keys.iter().enumerate().filter(|(_, k)| k.masses.len() <= 2) {
            for power in 1..=through {
                let Some(value) = source[j].coefficients.get(&power) else {
                    continue;
                };
                let error = source[j]
                    .comparison_errors
                    .get(&power)
                    .ok_or("missing elementary uncertainty")?;
                dest[j].coefficients.insert(power, value.clone());
                dest[j].comparison_errors.insert(power, error.clone());
                let abs = value.re.to_f64().hypot(value.im.to_f64());
                let digits = verified_digits(error.to_f64(), abs);
                dest[j].verified_digits = dest[j].verified_digits.map(|a| a.min(digits));
                count += 1;
            }
        }
        Ok(count)
    }

    pub fn contains(&self, point: &str, channel: &str) -> bool {
        self.raw
            .contains_key(&(point.to_owned(), channel.to_owned(), 0))
    }

    pub fn series(
        &self,
        point: &str,
        channel: &str,
        ordered: &[ScalarSector],
    ) -> Result<Vec<LaurentExpansion>, String> {
        let keys = self.keys[channel]
            .as_array()
            .ok_or_else(|| format!("missing checked key manifest for {channel}"))?;
        let native: Vec<ScalarSector> =
            serde_json::from_value(self.keys[channel].clone()).map_err(|e| e.to_string())?;
        if native != ordered {
            return Err(format!(
                "checked key manifest differs from native {channel} master order"
            ));
        }
        let count = self
            .raw
            .keys()
            .filter(|(p, c, _)| p == point && c == channel)
            .count();
        if count != ordered.len() {
            return Err(format!(
                "{point}/{channel} has {count} scalar rows for {} keys",
                ordered.len()
            ));
        }
        let p = Precision::decimal(50).map_err(|e| e.to_string())?;
        keys.iter()
            .enumerate()
            .map(|(col, key)| {
                let address = (point.to_owned(), channel.to_owned(), col);
                let row = self
                    .raw
                    .get(&address)
                    .ok_or_else(|| format!("missing scalar {address:?}"))?;
                let expected = hash(key)?;
                let validate = |r: &Row| -> Result<(), String> {
                    if field(r, "key_sha256")? != expected {
                        return Err(format!("wrong scalar-sector hash on {address:?}"));
                    }
                    if let Some(lines) = r.get("lines")
                        && lines.parse::<usize>().map_err(|e| e.to_string())?
                            != ordered[col].masses.len()
                    {
                        return Err(format!("wrong topology size on {address:?}"));
                    }
                    Ok(())
                };
                validate(row)?;
                let errorrow = self
                    .errors
                    .get(&address)
                    .ok_or_else(|| format!("missing raw scalar uncertainty on {address:?}"))?;
                validate(errorrow)?;
                let mut data = LaurentExpansion {
                    coefficients: BTreeMap::new(),
                    comparison_errors: BTreeMap::new(),
                    verified_digits: None,
                    working_bits: p.bits,
                    samples: 0,
                    validation_samples: 0,
                    refinements: 1,
                };
                let mut insert =
                    |epsilon: i32, re: &str, im: &str, error: &str| -> Result<(), String> {
                        let z = p.parse(re, im).map_err(|e| e.to_string())?;
                        if !p.finite(&z) {
                            return Err(format!("nonfinite scalar on {address:?}/{epsilon}"));
                        }
                        let scale = p.norm(&z).to_f64().max(1.);
                        let sigma = p.parse(error, "0").map_err(|e| e.to_string())?.re;
                        let e = sigma.to_f64();
                        if !e.is_finite() || e < 0. {
                            return Err(format!("invalid scalar error on {address:?}/{epsilon}"));
                        }
                        let digits = verified_digits(e, scale);
                        data.verified_digits =
                            Some(data.verified_digits.map_or(digits, |x| x.min(digits)));
                        data.coefficients.insert(epsilon, z);
                        data.comparison_errors.insert(epsilon, sigma);
                        Ok(())
                    };
                for (pow, name) in [(-2, "m2"), (-1, "m1"), (0, "0")] {
                    let error = field(errorrow, &format!("err_{name}"))?;
                    insert(
                        pow,
                        field(row, &format!("raw_{name}_re"))?,
                        field(row, &format!("raw_{name}_im"))?,
                        error,
                    )?;
                }
                if let Some(r) = self.positive.get(&address) {
                    validate(r)?;
                    for (pow, name) in [(1, "p1"), (2, "p2"), (3, "p3")] {
                        let re = r.get(&format!("raw_{name}_re"));
                        let im = r.get(&format!("raw_{name}_im"));
                        match (re, im) {
                            (Some(re), Some(im)) => {
                                insert(pow, re, im, field(r, &format!("err_{name}"))?)?
                            }
                            (None, None) => (),
                            _ => {
                                return Err(format!(
                                    "incomplete positive scalar on {address:?}/{pow}"
                                ));
                            }
                        }
                    }
                }
                Ok(data)
            })
            .collect()
    }
}
