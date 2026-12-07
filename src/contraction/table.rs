//! Finite-field-reconstructed point reductions. The point and the coordinate
//! layout are checked before using a row in the physical master projection.

use super::assembly::{Field, Function, TargetKey};
use crate::{
    families::{Channel, Family},
    master_bank::BankPoint,
    numerator::Coordinate,
};
use serde::Deserialize;
use std::{
    collections::{BTreeMap, BTreeSet},
    io::Read,
    path::Path,
    sync::Arc,
};
use symbolica::domains::Field as _;
use symbolica::prelude::*;

const CHART: [&str; 6] = ["h", "s", "t13", "t14", "t23", "t24"];

/// An exact reduction table may cover a selected sector or the complete
/// channel. Strict mode makes a missing signed scalar target an error.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MissingTableRows {
    Error,
    ExactReduction,
}

#[derive(Clone)]
pub struct PointReductionTable {
    channel: Channel,
    pub(super) point: BankPoint,
    pub(super) rows: Arc<BTreeMap<TargetKey, Vec<(Vec<i16>, Function)>>>,
}

#[derive(Deserialize)]
struct Wire {
    #[serde(flatten)]
    header: Header,
    families: Vec<Block>,
}

#[derive(Deserialize)]
struct Header {
    channel: Channel,
    schema: String,
    variable: String,
    dimension: String,
    point: Point,
}

#[derive(Deserialize)]
struct Point {
    hash: String,
    chart: [String; 6],
    coordinates: [String; 6],
}

#[derive(Deserialize)]
struct Block {
    family: Family,
    coordinates: [Slot; 5],
    masters: Vec<Vec<i16>>,
    rows: Vec<Reduction>,
}

#[derive(Clone, Copy, Deserialize)]
#[serde(rename_all = "snake_case")]
enum Slot {
    Propagator(usize),
    Isp(usize),
}

#[derive(Deserialize)]
struct Reduction {
    powers: Vec<i16>,
    terms: Vec<Term>,
}

#[derive(Deserialize)]
struct Term {
    master: usize,
    numerator: Vec<String>,
    denominator: Vec<String>,
}

fn rational(input: &str) -> Result<Rational, String> {
    input
        .parse::<rug::Rational>()
        .map(Rational::from)
        .map_err(|_| format!("invalid rational coefficient {input:?}"))
}

fn polynomial(input: &[String], epsilon: &Atom) -> Result<Function, String> {
    let mut p = Atom::num(0);
    for c in input.iter().rev() {
        p = p * epsilon + Atom::num(rational(c)?);
    }
    Ok(p.to_rational_polynomial(&Q, &Z, None))
}

pub(super) fn coordinate_key(c: &[Coordinate; 5]) -> [isize; 5] {
    c.map(|c| match c {
        Coordinate::Propagator(i) => i as isize,
        Coordinate::Isp(i) => -1 - i as isize,
    })
}

impl Header {
    fn validate(&self) -> Result<BankPoint, String> {
        if self.schema != "pp-tth-point-reduction-v1"
            || self.variable != "epsilon"
            || self.dimension != "d=4-2*epsilon"
            || self.point.chart != CHART
        {
            return Err(
                "reduction table schema, dimension variable, or chart is incompatible".into(),
            );
        }
        let x: Vec<_> = self
            .point
            .coordinates
            .iter()
            .map(|v| rational(v))
            .collect::<Result<_, _>>()?;
        let mut hasher = blake3::Hasher::new();
        hasher.update(b"pp-tth-point-v1\n");
        for value in &x {
            hasher.update(value.to_string().as_bytes());
            hasher.update(b"\n");
        }
        if self.point.hash != hasher.finalize().to_hex().as_str() {
            return Err("reduction table point hash does not match its exact coordinates".into());
        }
        Ok(BankPoint {
            higgs_mass_squared: x[0].clone(),
            coordinates: std::array::from_fn(|i| x[i + 1].clone()),
        })
    }
}

fn check_channel(received: Channel, expected: Channel) -> Result<(), String> {
    if received == expected {
        Ok(())
    } else {
        Err(format!(
            "expected a {expected:?} point reduction table; received {received:?}"
        ))
    }
}

impl PointReductionTable {
    /// Read the versioned RustRed export. Coefficient polynomials are ordered
    /// by ascending powers of ε with d=4−2ε. Chart entries are exact rationals.
    pub fn read(input: impl Read) -> Result<Self, String> {
        let wire: Wire = serde_json::from_reader(input).map_err(|e| e.to_string())?;
        let point = wire.header.validate()?;
        let epsilon = Atom::var(crate::master_bank::DimensionalBank::epsilon());
        let field = Field::new(Z);
        let mut rows = BTreeMap::new();
        let mut seen = BTreeSet::new();
        for block in wire.families {
            let n = block.family.propagators.len();
            if !(1..=5).contains(&n)
                || block
                    .family
                    .propagators
                    .iter()
                    .collect::<BTreeSet<_>>()
                    .len()
                    != n
            {
                return Err("invalid family in a point reduction table".into());
            }
            let coordinates = block.coordinates.map(|slot| match slot {
                Slot::Propagator(i) => Coordinate::Propagator(i),
                Slot::Isp(i) => Coordinate::Isp(i),
            });
            if coordinates.iter().any(|v| {
                matches!(v,Coordinate::Propagator(i) if *i>=n)
                    || matches!(v, Coordinate::Isp(i) if *i>4)
            }) {
                return Err("invalid point-table propagator or ISP coordinate".into());
            }
            let key = coordinate_key(&coordinates);
            if key.iter().collect::<BTreeSet<_>>().len() != key.len()
                || !seen.insert((block.family.clone(), key))
            {
                return Err(
                    "duplicate coordinate or family layout in a point reduction table".into(),
                );
            }
            let nslots = n + key.iter().filter(|&&i| i < 0).count();
            let valid =
                |powers: &[i16]| powers.len() == nslots && powers[n..].iter().all(|&i| i <= 0);
            if !block.masters.iter().all(|p| valid(p))
                || block.masters.iter().collect::<BTreeSet<_>>().len() != block.masters.len()
            {
                return Err("invalid or duplicate local master in a point reduction table".into());
            }
            for reduction in block.rows {
                if !valid(&reduction.powers) {
                    return Err("invalid signed target layout in a point reduction table".into());
                }
                let mut used = BTreeSet::new();
                let mut terms = Vec::new();
                for term in reduction.terms {
                    let powers = block
                        .masters
                        .get(term.master)
                        .ok_or("point reduction table refers to an unknown local master")?;
                    if !used.insert(term.master) {
                        return Err("duplicate local master term in a point reduction table".into());
                    }
                    let numerator = polynomial(&term.numerator, &epsilon)?;
                    let denominator = polynomial(&term.denominator, &epsilon)?;
                    if field.is_zero(&denominator) {
                        return Err("zero denominator in a point reduction table".into());
                    }
                    if !field.is_zero(&numerator) {
                        terms.push((powers.clone(), field.div(&numerator, &denominator)));
                    }
                }
                if rows
                    .insert((block.family.clone(), key, reduction.powers), terms)
                    .is_some()
                {
                    return Err("duplicate signed row in a point reduction table".into());
                }
            }
        }
        Ok(Self {
            channel: wire.header.channel,
            point,
            rows: Arc::new(rows),
        })
    }

    pub fn open(path: impl AsRef<Path>) -> Result<Self, String> {
        Self::read(std::io::BufReader::new(
            std::fs::File::open(path).map_err(|e| e.to_string())?,
        ))
    }

    /// Check that a complete export was generated for the requested channel.
    pub fn check_channel(&self, expected: Channel) -> Result<(), String> {
        check_channel(self.channel, expected)
    }

    /// Validate a strict table's event and channel while streaming past the
    /// reductions. This checks the identity without constructing symbolic
    /// coefficients for an entire batch before scalar transport.
    pub fn check_file(
        path: impl AsRef<Path>,
        at: &BankPoint,
        expected: Channel,
    ) -> Result<(), String> {
        let input = std::io::BufReader::new(std::fs::File::open(path).map_err(|e| e.to_string())?);
        let header: Header = serde_json::from_reader(input).map_err(|e| e.to_string())?;
        if header.validate()? != *at {
            return Err(
                "point reduction table belongs to different exact event coordinates".into(),
            );
        }
        check_channel(header.channel, expected)
    }

    pub fn point(&self) -> &BankPoint {
        &self.point
    }

    pub fn target_count(&self) -> usize {
        self.rows.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::families::{Mass, Propagator};
    use serde_json::json;

    #[test]
    fn reconstructed_rows_keep_coordinate_order_and_rational_epsilon_poles() {
        let family = Family {
            propagators: vec![Propagator {
                mass: Mass::Top,
                shift: [0; 4],
            }],
        };
        let mut wire = json!({
            "schema":"pp-tth-point-reduction-v1", "channel":"qqbar", "variable":"epsilon", "dimension":"d=4-2*epsilon",
            "point":{"hash":blake3::hash(b"pp-tth-point-v1\n1/2\n9\n-1\n-2\n-3\n-4\n").to_hex().to_string(),"chart":CHART,"coordinates":["1/2","9","-1","-2","-3","-4"]},
            "families":[{"family":family, "coordinates":[{"propagator":0},{"isp":1},{"isp":2},{"isp":3},{"isp":4}],
                "masters":[[1,0,0,0,0]], "rows":[{"powers":[2,0,0,0,0],"terms":[{"master":0,"numerator":["3/2","-4"],"denominator":["0","1/3"]}]}]}]
        });
        let table =
            PointReductionTable::read(serde_json::to_vec(&wire).unwrap().as_slice()).unwrap();
        let terms = &table.rows[&(family, [0, -2, -3, -4, -5], vec![2, 0, 0, 0, 0])];
        let e = Atom::var(crate::master_bank::DimensionalBank::epsilon());
        let expected = ((Atom::num((3, 2)) - &e * 4) * 3 / &e).to_rational_polynomial(&Q, &Z, None);
        assert!(Field::new(Z).is_zero(&Field::new(Z).sub(&terms[0].1, &expected)));
        assert!(table.check_channel(Channel::Gg).is_err());
        let mut stale = wire.clone();
        stale["point"]["coordinates"][2] = json!("-5");
        assert!(PointReductionTable::read(serde_json::to_vec(&stale).unwrap().as_slice()).is_err());
        let mut wrong_dimension = wire.clone();
        wrong_dimension["dimension"] = json!("d=4+2*epsilon");
        assert!(
            PointReductionTable::read(serde_json::to_vec(&wrong_dimension).unwrap().as_slice())
                .is_err()
        );
        let mut other = wire.clone();
        other["variable"] = json!("d");
        assert!(PointReductionTable::read(serde_json::to_vec(&other).unwrap().as_slice()).is_err());
        wire["families"][0]["rows"][0]["terms"][0]["denominator"] = json!(["0"]);
        assert!(PointReductionTable::read(serde_json::to_vec(&wire).unwrap().as_slice()).is_err());
    }
}
