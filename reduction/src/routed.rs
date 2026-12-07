//! Build a finite-field RustRed family from the exact routed diagram layout and numerator ISP convention.
use crate::ibp::Laporta;
use serde::{Deserialize, Serialize};
use symbolica::domains::rational::Q;
use symbolica::prelude::Rational;
use symbolica::tensors::matrix::Matrix;

pub const ROUTED_VARS: [&str; 7] = ["d", "h", "s", "t13", "t14", "t23", "t24"];

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Mass {
    Zero,
    Top,
    Higgs,
}
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub struct Line {
    pub mass: Mass,
    pub shift: [i16; 4],
}
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub struct RoutedFamily {
    pub propagators: Vec<Line>,
}

#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum Coordinate {
    Propagator(usize),
    Isp(usize),
}

/// Input coordinates retain every distinct physical denominator, then greedily complete with K² and 2K.p_i.
/// This is the same row-rank prescription as the amplitude numerator's ProjectionFrame.
pub struct RoutedProbe {
    pub coordinates: [Coordinate; 5],
    pub family: RoutedFamily,
    pub laporta: Laporta<5>,
}

fn rank(rows: &[[i16; 5]]) -> Result<usize, String> {
    Ok(Matrix::from_linear(
        rows.iter()
            .flat_map(|r| r.iter().map(|&c| Rational::from(i64::from(c))))
            .collect(),
        rows.len() as u32,
        5,
        Q,
    )?
    .rank())
}

impl RoutedFamily {
    pub fn coordinates(&self) -> Result<[Coordinate; 5], String> {
        if self.propagators.is_empty() || self.propagators.len() > 5 {
            return Err("expected one through five physical propagators".into());
        }
        let mut rows = Vec::new();
        let mut coords = Vec::new();
        for (j, line) in self.propagators.iter().enumerate() {
            let [a, b, c, d] = line.shift;
            rows.push([1, a, b, c, d]);
            if rank(&rows)? != rows.len() {
                return Err(format!(
                    "line {j} is affinely dependent; combine repeated powers before projecting"
                ));
            }
            coords.push(Coordinate::Propagator(j));
        }
        for i in 0..5 {
            if rows.len() == 5 {
                break;
            }
            rows.push(std::array::from_fn(|j| i16::from(i == j)));
            if rank(&rows)? == rows.len() {
                coords.push(Coordinate::Isp(i));
            } else {
                rows.pop();
            }
        }
        coords
            .try_into()
            .map_err(|_| "failed to complete scalar products".into())
    }

    pub fn probe(&self, targets: &[[i16; 5]]) -> Result<RoutedProbe, String> {
        let coords = self.coordinates()?;
        let source = self.source(coords);
        let n = self.propagators.len();
        if targets.iter().any(|t| t[n..].iter().any(|&x| x > 0)) {
            return Err("an ISP has a positive denominator power".into());
        }
        let laporta = Laporta::new(&source, &ROUTED_VARS, targets)?;
        Ok(RoutedProbe {
            family: self.clone(),
            coordinates: coords,
            laporta,
        })
    }

    fn source(&self, coords: [Coordinate; 5]) -> String {
        let names = ["p1", "p2", "t", "tb"];
        let mut descriptors = Vec::new();
        for (slot, c) in coords.iter().enumerate() {
            let (expression, active) = match *c {
                Coordinate::Propagator(i) => {
                    let line = &self.propagators[i];
                    let mut k = "k".to_string();
                    for (&v, name) in line.shift.iter().zip(names) {
                        if v != 0 {
                            k.push_str(&format!("{v:+}*{name}"));
                        }
                    }
                    let minus_mass = match line.mass {
                        Mass::Zero => "",
                        Mass::Top => "-1",
                        Mass::Higgs => "-h",
                    };
                    (format!("({k})^2{minus_mass}"), 1)
                }
                Coordinate::Isp(0) => ("k^2".to_string(), 0),
                Coordinate::Isp(i) => (format!("2*sp(k,{})", names[i - 1]), 0),
            };
            descriptors.push(format!("prop(D{slot},{expression},{active})"));
        }
        let source = format!(
            "I(name(routed),loops(k),externals(p1,p2,t,tb),parameters(d,h,s,t13,t14,t23,t24),dimension(d),{},gram(p1,p1,0),gram(p2,p2,0),gram(t,t,1),gram(tb,tb,1),gram(p1,p2,s/2),gram(p1,t,(1-t13)/2),gram(p1,tb,(1-t14)/2),gram(p2,t,(1-t23)/2),gram(p2,tb,(1-t24)/2),gram(t,tb,(h+2-s-t13-t14-t23-t24)/2))",
            descriptors.join(",")
        );
        source
    }
}

fn specialize(
    source: &str,
    names: &[&str],
    point: &[Rational],
    declaration: &str,
) -> Result<String, String> {
    if names.len() != point.len() {
        return Err("wrong fixed point dimension".into());
    }
    let original = source.replace("parameters(d,h,s,t13,t14,t23,t24),", declaration);
    let mut fixed = String::new();
    let mut chars = original.chars().peekable();
    while let Some(c) = chars.next() {
        if c.is_ascii_alphabetic() || c == '_' {
            let mut token = String::from(c);
            while chars
                .peek()
                .is_some_and(|c| c.is_ascii_alphanumeric() || *c == '_')
            {
                token.push(chars.next().unwrap());
            }
            if let Some(i) = names.iter().position(|&v| v == token) {
                fixed.push_str(&format!("({})", point[i]));
            } else {
                fixed.push_str(&token);
            }
        } else {
            fixed.push(c);
        }
    }
    Ok(fixed)
}

impl RoutedFamily {
    /// Rebuild and reselect the full IBP system at a held-out prime and dimension.
    pub fn reselect_at_dimension(
        &self,
        targets: &[[i16; 5]],
        point: &[Rational],
        dimension: Rational,
        prime: u64,
    ) -> Result<Laporta<5>, String> {
        let coords = self.coordinates()?;
        let mut values = vec![dimension];
        values.extend_from_slice(point);
        let source = specialize(&self.source(coords), &ROUTED_VARS, &values, "")?;
        Laporta::fixed_point(&source, targets, prime)
    }

    /// Keep d free while fixing the complete physical point in the original IBP family.
    pub fn at_kinematics(
        &self,
        targets: &[[i16; 5]],
        point: &[Rational],
    ) -> Result<Laporta<5>, String> {
        let coords = self.coordinates()?;
        if targets
            .iter()
            .any(|t| t[self.propagators.len()..].iter().any(|&x| x > 0))
        {
            return Err("an ISP has a positive denominator power".into());
        }
        let source = specialize(
            &self.source(coords),
            &ROUTED_VARS[1..],
            point,
            "parameters(d),",
        )?;
        Laporta::new(&source, &["d"], targets)
    }
}

impl RoutedProbe {
    /// Reselect rows at a user point after a generic minor vanishes.
    pub fn fresh_at_point(&self, prime: u64, point: &[Rational]) -> Result<Laporta<5>, String> {
        let fixed = specialize(
            &self.family.source(self.coordinates),
            &ROUTED_VARS,
            point,
            "",
        )?;
        Laporta::fixed_point(&fixed, &self.laporta.targets, prime)
    }
}
