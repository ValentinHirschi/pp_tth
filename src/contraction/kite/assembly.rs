//! Signed scalar rows reduced onto the two massless propagator masters.
use super::{FactoredKiteWeights, angular_factors, angular_series};
use crate::{
    amplitude::C64,
    contraction::{
        ColourHelicities,
        wide::{Wide, WideRows, multiply_add, narrow_rows, widen},
    },
    two_loop::abelian_vector_current::pinch_series,
};
use rug::Rational;
use serde::Deserialize;
use std::{
    collections::BTreeMap,
    fs::File,
    io::{BufReader, Read},
    path::Path,
};

#[derive(Deserialize)]
struct RationalFunction {
    numerator: Vec<String>,
    denominator: Vec<String>,
}
impl RationalFunction {
    fn at(&self, d: &Rational) -> Result<f64, String> {
        let horner = |coeff: &[String]| -> Result<Rational, String> {
            let mut result = Rational::from(0);
            for x in coeff.iter().rev() {
                result *= d;
                result += x.parse::<Rational>().map_err(|e| e.to_string())?;
            }
            Ok(result)
        };
        let den = horner(&self.denominator)?;
        if den == 0 {
            return Err("singular dimension in a signed massless kite table".into());
        }
        Ok((horner(&self.numerator)? / den).to_f64())
    }
    fn epsilon(&self, highest: i32) -> Result<Vec<(i32, f64)>, String> {
        fn shift(poly: &[String]) -> Result<Vec<Rational>, String> {
            let mut vals: Vec<Rational> = Vec::new();
            for coef in poly.iter().rev() {
                let mut next = vec![Rational::from(0); vals.len() + 1];
                next[0] = coef.parse::<Rational>().map_err(|e| e.to_string())?;
                for (j, v) in vals.iter().enumerate() {
                    next[j] += v.clone() * 4;
                    next[j + 1] -= v.clone() * 2;
                }
                vals = next;
            }
            Ok(vals)
        }
        let num = shift(&self.numerator)?;
        let den = shift(&self.denominator)?;
        let first_den = den
            .iter()
            .position(|x| x != &0)
            .ok_or("zero denominator in a signed kite reduction")?;
        let Some(first_num) = num.iter().position(|x| x != &0) else {
            return Ok(Vec::new());
        };
        let first = first_num as i32 - first_den as i32;
        let mut q = Vec::<Rational>::new();
        for power in first..=highest {
            let j = (power - first) as usize;
            let mut v = num.get(first_num + j).cloned().unwrap_or_default();
            for l in 1..=j.min(den.len() - first_den - 1) {
                v -= q[j - l].clone() * &den[first_den + l];
            }
            v /= &den[first_den];
            q.push(v);
        }
        Ok(q.iter()
            .enumerate()
            .filter(|(_, v)| *v != &0)
            .map(|(i, v)| (first + i as i32, v.to_f64()))
            .collect())
    }
}
#[derive(Deserialize)]
struct Row {
    powers: [i16; 5],
    overall_s_power: i32,
    #[serde(rename = "P")]
    p: RationalFunction,
    #[serde(rename = "S_over_s")]
    u: RationalFunction,
}
#[derive(Deserialize)]
struct Wire {
    schema: String,
    variable: String,
    basis: [[i16; 5]; 2],
    targets: Vec<Row>,
}
struct MasterRow {
    scale: i32,
    laurent: [Vec<(i32, f64)>; 2],
    functions: [RationalFunction; 2],
}
pub struct KiteMasterTable {
    rows: BTreeMap<[i16; 5], MasterRow>,
    reflect: bool,
}
impl KiteMasterTable {
    /// Also allow the exact change of variables K'=-L-q, L'=-K-q. It
    /// exchanges D1↔D4 and D2↔D3 while leaving D5, P and S/s unchanged.
    pub fn with_reflection(mut self) -> Self {
        self.reflect = true;
        self
    }
    fn row(&self, p: [i16; 5]) -> Result<&MasterRow, String> {
        if let Some(r) = self.rows.get(&p) {
            return Ok(r);
        }
        let reflected = [p[3], p[2], p[1], p[0], p[4]];
        if self.reflect
            && let Some(r) = self.rows.get(&reflected)
        {
            return Ok(r);
        }
        Err(format!(
            "signed target {p:?} missing from the supplied massless kite reduction"
        ))
    }
    pub fn open(path: &Path) -> Result<Self, String> {
        Self::from_reader(BufReader::new(File::open(path).map_err(|e| e.to_string())?))
    }
    /// Read an exact RustRed Q(d) table, including an externally decompressed
    /// fixture or an in-memory response.
    pub fn from_reader(input: impl Read) -> Result<Self, String> {
        let wire: Wire = serde_json::from_reader(input).map_err(|e| e.to_string())?;
        if wire.schema != "pp-tth-massless-two-loop-propagator-reconstruction-v1"
            || wire.variable != "d"
            || wire.basis != [[1, 1, 1, 1, 0], [1, 0, 0, 1, 1]]
        {
            return Err("incompatible massless kite reduction or dimension variable".into());
        }
        Self::from_rows(wire.targets)
    }

    /// Independent exact tensor-bubble reduction for a pair of one-loop gluon
    /// propagator insertions. Removing any of the four bubble lines gives a
    /// polynomial massless tadpole. The remaining fifth numerator (K−L)²
    /// requires only the vector and rank-two moments of one massless bubble.
    pub fn factorized_bubbles(targets: impl IntoIterator<Item = [i16; 5]>) -> Result<Self, String> {
        let rational = |numerator: &[&str], denominator: &[&str]| RationalFunction {
            numerator: numerator.iter().map(|x| x.to_string()).collect(),
            denominator: denominator.iter().map(|x| x.to_string()).collect(),
        };
        let rows=targets.into_iter().map(|powers| {
            if powers[..4].iter().any(|n| *n>1) || !(-2..=0).contains(&powers[4]) {
                return Err(format!("expected at most four simple massless bubble lines and rank four; got {powers:?}"));
            }
            let p = if powers[..4] != [1,1,1,1] {
                rational(&["0"],&["1"])
            } else {
                // On each bubble <K^mu> = -q^mu/2 and
                // <K^mu K^nu> = [d q^mu q^nu - s g^mu nu]/[4(d-1)].
                match powers[4] {
                    0 => rational(&["1"], &["1"]),
                    -1 => rational(&["-1"], &["2"]),
                    -2 => rational(&["0","1"], &["-4","4"]),
                    _=>unreachable!(),
                }
            };
            let overall_s_power=4-powers.iter().map(|n|i32::from(*n)).sum::<i32>();
            Ok(Row{powers,overall_s_power,p,u:rational(&["0"],&["1"])})
        }).collect::<Result<Vec<_>,String>>()?;
        Self::from_rows(rows)
    }
    fn from_rows(input: Vec<Row>) -> Result<Self, String> {
        let mut rows = BTreeMap::new();
        for r in input {
            if r.overall_s_power != 4 - r.powers.into_iter().map(i32::from).sum::<i32>() {
                return Err("wrong mass dimension in a massless kite target".into());
            }
            if rows
                .insert(
                    r.powers,
                    MasterRow {
                        scale: r.overall_s_power,
                        laurent: [r.p.epsilon(2)?, r.u.epsilon(1)?],
                        functions: [r.p, r.u],
                    },
                )
                .is_some()
            {
                return Err("duplicated signed kite reduction".into());
            }
        }
        Ok(Self {
            rows,
            reflect: false,
        })
    }
}
/// Unexpanded coefficients of B² and S/s at a rational dimension.
pub struct KiteDimensionSample {
    dimension: Rational,
    pub s: f64,
    sum: [WideRows; 2],
}
impl KiteDimensionSample {
    pub fn new(dimension: Rational, s: f64) -> Self {
        Self {
            dimension,
            s,
            sum: Default::default(),
        }
    }
    pub fn add(
        &mut self,
        table: &KiteMasterTable,
        powers: [i16; 5],
        w: &FactoredKiteWeights,
    ) -> Result<(), String> {
        let row = table.row(powers)?;
        let d = self.dimension.to_f64();
        let eps = (4. - d) * 0.5;
        let angular = angular_factors(d);
        for (m, f) in row.functions.iter().enumerate() {
            let reduced = Wide::from(f.at(&self.dimension)?) * Wide::from(self.s.powi(row.scale));
            for (i, source) in w.iter().enumerate() {
                for (j, coeff) in source.iter().enumerate() {
                    multiply_add(
                        &mut self.sum[m],
                        coeff,
                        reduced * Wide::from(angular[i] * eps.powi(j as i32)),
                    );
                }
            }
        }
        Ok(())
    }
    pub fn dimension(&self) -> &Rational {
        &self.dimension
    }
    pub fn coefficients(&self) -> [ColourHelicities; 2] {
        self.sum.each_ref().map(narrow_rows)
    }
}
#[derive(Default)]
pub struct IntegratedKite {
    master_weights: BTreeMap<i32, [WideRows; 2]>,
    pub targets: usize,
}
impl IntegratedKite {
    pub fn add(
        &mut self,
        table: &KiteMasterTable,
        s: f64,
        powers: [i16; 5],
        weights: &FactoredKiteWeights,
    ) -> Result<(), String> {
        let row = table.row(powers)?;
        let masters = &row.laurent;
        let count = masters
            .iter()
            .zip([2_i32, 1])
            .flat_map(|(terms, high)| terms.iter().map(move |(p, _)| (high - p + 1) as usize))
            .max()
            .unwrap_or(0);
        let angular = angular_series(count);
        let homogeneity = Wide::from(s.powi(row.scale));
        for (master, terms) in masters.iter().enumerate() {
            let high = [2, 1][master];
            for &(power, ibp) in terms {
                for (angular_id, input) in weights.iter().enumerate() {
                    for (eps, row) in input.iter().enumerate() {
                        let start = power + eps as i32;
                        for output in start..=high {
                            let f = angular[angular_id][(output - start) as usize];
                            if f == 0. {
                                continue;
                            }
                            let out = self.master_weights.entry(output).or_default();
                            multiply_add(
                                &mut out[master],
                                row,
                                homogeneity * Wide::from(ibp) * Wide::from(f),
                            );
                        }
                    }
                }
            }
        }
        self.targets += 1;
        Ok(())
    }
    /// Four-dimensional external amplitudes with the MS-bar exponential at scale μ,
    /// positive-i0 continuation, and normalized measures d^Dk/(iπ^(D/2)).
    /// Native graph phases are retained. Callers supply the overall Born-phase
    /// conversion and the two factors from the (2π)^D integration measure.
    pub fn laurent(
        &self,
        s: f64,
        mu_squared: f64,
    ) -> Result<BTreeMap<i32, ColourHelicities>, String> {
        if !(s > 0. && mu_squared > 0. && s.is_finite() && mu_squared.is_finite()) {
            return Err(
                "physical timelike virtuality and positive renormalization scale required".into(),
            );
        }
        let (p, u) = pinch_series();
        let scale = C64::new((mu_squared / s).ln(), std::f64::consts::PI) * 2.;
        let mut exponential = [C64::new(1., 0.); 5];
        for i in 1..5 {
            exponential[i] = exponential[i - 1] * scale / (i as f64);
        }
        let master0 = [-2, -1];
        let master = [p, u].map(|values| {
            std::array::from_fn::<_, 5, _>(|i| {
                (0..=i).fold(C64::default(), |v, k| v + exponential[k] * values[i - k])
            })
        });
        let mut out = BTreeMap::<i32, WideRows>::new();
        for (order, weights) in &self.master_weights {
            for m in 0..2 {
                if weights[m] == WideRows::default() {
                    continue;
                }
                if -order > master0[m] + 4 {
                    return Err(format!(
                        "positive master {} beyond known ε order {} is required",
                        m,
                        master0[m] + 4
                    ));
                }
                let w = &weights[m];
                for (i, scalar) in master[m].iter().enumerate() {
                    let p = order + master0[m] + i as i32;
                    if p > 0 {
                        continue;
                    }
                    let row = out.entry(p).or_default();
                    let coefficient = widen(*scalar);
                    for (z, w) in row.iter_mut().flatten().zip(w.iter().flatten()) {
                        *z += *w * coefficient;
                    }
                }
            }
        }
        Ok(out.into_iter().map(|(p, r)| (p, narrow_rows(&r))).collect())
    }
    pub fn first_master_weight(&self) -> Option<i32> {
        self.master_weights.keys().next().copied()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn tensor_bubble_product_and_reflected_pinch() {
        let p = [1, 1, 1, 1, -2];
        let pinched = [1, 0, 1, 1, 0];
        let table = KiteMasterTable::factorized_bubbles([p, pinched]).unwrap();
        let d = Rational::from((23, 5));
        let x = table.row(p).unwrap().functions[0].at(&d).unwrap();
        assert!((x - 23. / 72.).abs() < 1e-16);
        assert_eq!(table.row(pinched).unwrap().functions[0].at(&d).unwrap(), 0.);
        let reflected = [1, 1, 0, 1, 0];
        assert!(table.row(reflected).is_err());
        assert_eq!(
            table.with_reflection().row(reflected).unwrap().functions[0]
                .at(&d)
                .unwrap(),
            0.
        );
    }
    #[test]
    fn preserves_true_and_cancelled_dimension_poles() {
        let r = RationalFunction {
            numerator: vec!["-3".into(), "1".into()],
            denominator: vec!["16".into(), "-8".into(), "1".into()],
        };
        assert_eq!(r.epsilon(2).unwrap(), vec![(-2, 0.25), (-1, -0.5)]);
        let cancelled = RationalFunction {
            numerator: vec!["-4".into(), "1".into()],
            denominator: vec!["-8".into(), "2".into()],
        };
        assert_eq!(cancelled.epsilon(2).unwrap(), vec![(0, 0.5)]);
    }
    #[test]
    fn angular_taylor_agrees_with_native_dimension_factors() {
        let eps = 0.007;
        let exact = super::super::angular_factors(4. - 2. * eps);
        for (series, value) in angular_series(10).iter().zip(exact) {
            let sum = series.iter().rev().fold(0., |v, c| v * eps + c);
            assert!((sum - value).abs() < 3e-16);
        }
    }
}
