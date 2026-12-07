//! Exact univariate-in-ε scalar reductions and numerical helicity assembly.

use super::{
    ColourHelicities, HelicityTargets, MissingTableRows, PointReductionTable, table::coordinate_key,
};
use crate::{
    amplitude::C64,
    families::{Family, ScalarSector},
    kinematics::PhaseSpacePoint,
    master_bank::{BankPoint, CommonBank, DimensionalBank, SectorCatalog},
    numerator::Coordinate,
};
use std::collections::BTreeMap;
use symbolica::{domains::integer::IntegerRing, prelude::*};
use symbolica_amflow::algebraic::KernelSolution;

pub(super) type TargetKey = (Family, [isize; 5], Vec<i16>);
pub(super) type Field = RationalPolynomialField<IntegerRing, u16>;
pub(super) type Function = RationalPolynomial<IntegerRing, u16>;
type Row = BTreeMap<usize, Vec<(i32, f64)>>;
const ZERO: ColourHelicities = [[C64 { re: 0., im: 0. }; 3]; 16];

/// Convert a rational function over the single variable ε to a Laurent
/// series. Keep the arithmetic exact until the final binary64 weights.
fn laurent(f: &Function, last: i32) -> Result<Vec<(i32, f64)>, String> {
    fn coefficient_map(
        p: &MultivariatePolynomial<IntegerRing, u16>,
    ) -> Result<BTreeMap<i32, Rational>, String> {
        let variables = p.get_vars_ref();
        if variables.len() > 1 {
            return Err("a scalar reduction still has kinematic variables".into());
        }
        if variables.is_empty() {
            return Ok(p
                .coefficients
                .first()
                .map(|c| BTreeMap::from([(0, Rational::from(c.clone()))]))
                .unwrap_or_default());
        }
        Ok(p.coefficients
            .iter()
            .zip(p.exponents_iter())
            .map(|(c, e)| (i32::from(e[0]), Rational::from(c.clone())))
            .collect())
    }
    let n = coefficient_map(&f.numerator)?;
    let d = coefficient_map(&f.denominator)?;
    let Some((&n0, _)) = n.first_key_value() else {
        return Ok(vec![]);
    };
    let (&d0, leading) = d.first_key_value().ok_or("empty rational denominator")?;
    let first = n0 - d0;
    let mut previous: Vec<Rational> = vec![];
    let mut output = vec![];
    for order in first..=last {
        let degree = order - first;
        let mut c = n
            .get(&(n0 + degree))
            .cloned()
            .unwrap_or_else(|| Rational::from(0));
        for (&exp, v) in d
            .range(d0 + 1..)
            .take_while(|(exp, _)| **exp <= d0 + degree)
        {
            c -= v * &previous[(degree - exp + d0) as usize];
        }
        c /= leading;
        let v = c.to_f64();
        if !v.is_finite() {
            return Err("IBP coefficient overflows binary64".into());
        }
        if v != 0. {
            output.push((order, v));
        }
        previous.push(c);
    }
    Ok(output)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rational_ibp_weights_keep_poles_and_empty_laurent_orders() {
        let e = Atom::var(symbol!("pp_tth::test_contraction_epsilon"));
        let f = (Atom::num(1) + &e * 2) / (&e * (Atom::num(1) - &e * 3));
        assert_eq!(
            laurent(&f.to_rational_polynomial(&Q, &Z, None), 2).unwrap(),
            vec![(-1, 1.), (0, 5.), (1, 15.), (2, 45.)]
        );
        let g = (&e * &e + 1).to_rational_polynomial(&Q, &Z, None);
        assert_eq!(laurent(&g, 4).unwrap(), vec![(0, 1.), (2, 1.)]);
    }
}

#[derive(Clone)]
struct Sum {
    value: ColourHelicities,
    residual: ColourHelicities,
    absolute_terms: [[f64; 3]; 16],
}
impl Default for Sum {
    fn default() -> Self {
        Self {
            value: ZERO,
            residual: ZERO,
            absolute_terms: [[0.; 3]; 16],
        }
    }
}
impl Sum {
    fn add(&mut self, x: &ColourHelicities, w: f64) {
        for h in 0..16 {
            for c in 0..3 {
                let term = x[h][c] * w;
                compensated_add(&mut self.value[h][c], &mut self.residual[h][c], term);
                self.absolute_terms[h][c] += term.re.hypot(term.im);
            }
        }
    }
}

fn compensated_add(value: &mut C64, residual: &mut C64, term: C64) {
    let delta = term - *residual;
    let next = *value + delta;
    *residual = (next - *value) - delta;
    *value = next;
}

/// Ordered Laurent coefficients and absolute uncertainties supplied by a
/// scalar solver. Both arrays are indexed by epsilon power and master column.
pub trait MasterValues {
    fn coefficients(&self) -> &[Vec<symbolica_amflow::ComplexFloat>];
    fn errors(&self) -> &[Vec<Float>];
}

impl MasterValues for KernelSolution {
    fn coefficients(&self) -> &[Vec<symbolica_amflow::ComplexFloat>] {
        &self.coefficients
    }
    fn errors(&self) -> &[Vec<Float>] {
        &self.errors
    }
}

/// Coefficient matrix for an ordered shared vector of scalar masters.
/// Values include the native graph and tree-propagator factors. The common
/// overall one-loop normalization is applied when converting the raw result
/// into the physical channel's Born phase and coupling convention.
pub struct MasterProjection<'a> {
    bank: CommonBank<'a, Field>,
    momenta_top_units: [[f64; 4]; 5],
    pub masters: Vec<ScalarSector>,
    point: BankPoint,
    table: Option<(PointReductionTable, MissingTableRows)>,
    table_master_maps: BTreeMap<TargetKey, BTreeMap<usize, Function>>,
    table_matches: usize,
    last: i32,
    rows: BTreeMap<TargetKey, Row>,
    coefficients: BTreeMap<(i32, usize), Sum>,
    pub graphs: usize,
    pub largest_numerator_check: f64,
}

#[derive(Clone)]
pub struct RawAmplitude {
    pub first: i32,
    pub coefficients: Vec<ColourHelicities>,
    /// Propagated scalar-master uncertainty in complex amplitude magnitude.
    pub scalar_abs_error: Vec<[[f64; 3]; 16]>,
    /// Σ |w| |I| over scalar masters and Laurent powers. Dividing by the
    /// magnitude of the result measures cancellation in the final contraction.
    pub absolute_term_sum: Vec<[[f64; 3]; 16]>,
    /// Binary64 scale γ_(4n+8) Σ |w| |I| for the last n rounded complex
    /// products and their sum. This excludes error in the fitted helicity
    /// coefficients and their preceding reductions.
    pub projection_roundoff_estimate: Vec<[[f64; 3]; 16]>,
}

impl<'a> MasterProjection<'a> {
    /// To obtain an amplitude through ε^n with masters starting at ε^-2,
    /// request reduction weights through n+2. A pole in a reduction weight
    /// can require additional positive orders of the physical master itself.
    pub fn new(
        catalog: &'a SectorCatalog,
        p: &PhaseSpacePoint,
        last_weight_power: i32,
    ) -> Result<Self, String> {
        let point = BankPoint::from_point(p).map_err(|e| e.to_string())?;
        let [s, t13, t14, t23, t24] = point.coordinates.clone();
        let x = [
            Rational::from(1),
            point.higgs_mass_squared.clone(),
            s,
            t13,
            t14,
            t23,
            t24,
        ]
        .map(|v| Atom::num(v).to_rational_polynomial(&Q, &Z, None));
        let eps = DimensionalBank::epsilon();
        let dimension = (Atom::num(4) - Atom::var(eps) * 2).to_rational_polynomial(&Q, &Z, None);
        let bank = CommonBank::new(catalog, Field::new(Z), x, dimension)?;
        Ok(Self::from_bank(bank, point, p, last_weight_power))
    }

    /// Prepare against a known physical transport basis at the same point.
    pub fn with_master_order(
        catalog: &'a SectorCatalog,
        p: &PhaseSpacePoint,
        expected: &[ScalarSector],
        last_weight_power: i32,
    ) -> Result<Self, String> {
        let point = BankPoint::from_point(p).map_err(|e| e.to_string())?;
        let bank =
            DimensionalBank::at_point(catalog, &point, expected).map_err(|e| e.to_string())?;
        Ok(Self::from_bank(bank, point, p, last_weight_power))
    }

    fn from_bank(
        bank: DimensionalBank<'a>,
        point: BankPoint,
        p: &PhaseSpacePoint,
        last_weight_power: i32,
    ) -> Self {
        let masters = bank.masters().cloned().collect();
        Self {
            bank,
            point,
            table: None,
            table_master_maps: BTreeMap::new(),
            table_matches: 0,
            momenta_top_units: p.momenta().map(|v| v.map(|c| c / p.top_mass())),
            masters,
            last: last_weight_power,
            rows: BTreeMap::new(),
            coefficients: BTreeMap::new(),
            graphs: 0,
            largest_numerator_check: 0.,
        }
    }

    /// Use reconstructed target rows at this exact event. The normal ordered
    /// basis maps each local RustRed master to the shared transport columns
    /// once. MissingTableRows specifies how to treat incomplete exports.
    pub fn with_table(
        mut self,
        table: &PointReductionTable,
        missing: MissingTableRows,
    ) -> Result<Self, String> {
        if self.point != table.point {
            return Err(
                "point reduction table belongs to different exact event coordinates".into(),
            );
        }
        if !self.rows.is_empty() || self.graphs != 0 || self.table.is_some() {
            return Err("attach a point reduction table before adding graph weights".into());
        }
        self.table = Some((table.clone(), missing));
        Ok(self)
    }

    pub fn table_target_count(&self) -> usize {
        self.table_matches
    }
    pub fn exact_target_count(&self) -> usize {
        self.rows.len() - self.table_matches
    }
    pub fn table_local_master_count(&self) -> usize {
        self.table_master_maps.len()
    }

    fn reduce_row(
        &mut self,
        key: &TargetKey,
        coordinates: &[Coordinate; 5],
    ) -> Result<(BTreeMap<usize, Function>, bool), String> {
        if let Some((table, missing)) = &self.table {
            if let Some(terms) = table.rows.get(key) {
                let f = Field::new(Z);
                let mut row = BTreeMap::new();
                for (powers, multiplier) in terms {
                    let master = (key.0.clone(), key.1, powers.clone());
                    if !self.table_master_maps.contains_key(&master) {
                        let columns = self.bank.reduce_target(&key.0, coordinates, powers)?;
                        self.table_master_maps.insert(master.clone(), columns);
                    }
                    for (&column, v) in &self.table_master_maps[&master] {
                        f.add_mul_assign(
                            row.entry(column).or_insert_with(|| f.zero()),
                            multiplier,
                            v,
                        );
                    }
                }
                row.retain(|_, v| !f.is_zero(v));
                return Ok((row, true));
            }
            if *missing == MissingTableRows::Error {
                return Err(format!(
                    "reconstructed reduction missing for family {:?}, slots {:?}, powers {:?}",
                    key.0, key.1, key.2
                ));
            }
        }
        Ok((self.bank.reduce_target(&key.0, coordinates, &key.2)?, false))
    }

    /// Cross-check every supplied reconstructed target row, including
    /// explicit zero rows, against a separate dimensional reduction. This is
    /// an optional diagnostic and never runs while using the table normally.
    pub fn verify_table(&mut self) -> Result<usize, String> {
        let keys = self
            .table
            .as_ref()
            .ok_or("no point reduction table is attached")?
            .0
            .rows
            .keys()
            .cloned()
            .collect::<Vec<_>>();
        let field = Field::new(Z);
        for key in &keys {
            let coordinates = key.1.map(|i| {
                if i >= 0 {
                    Coordinate::Propagator(i as usize)
                } else {
                    Coordinate::Isp((-1 - i) as usize)
                }
            });
            let (reconstructed, _) = self.reduce_row(key, &coordinates)?;
            let mut exact = self.bank.reduce_target(&key.0, &coordinates, &key.2)?;
            exact.retain(|_, v| !field.is_zero(v));
            if exact.len() != reconstructed.len()
                || exact.iter().any(|(m, a)| {
                    reconstructed
                        .get(m)
                        .is_none_or(|b| !field.is_zero(&field.sub(a, b)))
                })
            {
                return Err(format!(
                    "exact row mismatch for family {:?}, slots {:?}, powers {:?}",
                    key.0, key.1, key.2
                ));
            }
        }
        Ok(keys.len())
    }

    pub fn add(&mut self, weights: &HelicityTargets) -> Result<(), String> {
        if self.momenta_top_units != weights.momenta_top_units {
            return Err("graph weights belong to a different external state".into());
        }
        let coordinate_key = coordinate_key(&weights.coordinates);
        for powers in weights.terms.keys() {
            let key = (weights.family.clone(), coordinate_key, powers.clone());
            if !self.rows.contains_key(&key) {
                let (reduction, matched) = self.reduce_row(&key, &weights.coordinates)?;
                let reduced = reduction
                    .into_iter()
                    .map(|(column, f)| Ok((column, laurent(&f, self.last)?)))
                    .collect::<Result<Row, String>>()?;
                self.rows.insert(key, reduced);
                self.table_matches += usize::from(matched);
            }
        }
        for (powers, row) in &weights.terms {
            let key = (weights.family.clone(), coordinate_key, powers.clone());
            for (&master, terms) in &self.rows[&key] {
                for &(order, c) in terms {
                    self.coefficients
                        .entry((order, master))
                        .or_default()
                        .add(&row.at_four, c);
                    if order < self.last {
                        self.coefficients
                            .entry((order + 1, master))
                            .or_default()
                            .add(&row.epsilon, c);
                    }
                }
            }
        }
        self.graphs += 1;
        self.largest_numerator_check = self
            .largest_numerator_check
            .max(weights.check.largest_scaled_error);
        Ok(())
    }

    pub fn unique_target_count(&self) -> usize {
        self.rows.len()
    }
    pub fn first_weight_power(&self) -> Option<i32> {
        self.coefficients
            .iter()
            .filter(|(_, row)| row.value != ZERO)
            .map(|(&(order, _), _)| order)
            .next()
    }

    /// Lowest observed Laurent power among the 16 helicities and ordered
    /// colours for one master. At a floating-point cancellation a small
    /// residual counts as present, so inspect the corresponding row as needed.
    pub fn first_power_for_master(&self, master: usize) -> Option<i32> {
        self.coefficients
            .iter()
            .find_map(|(&(power, column), row)| {
                (column == master && row.value != ZERO).then_some(power)
            })
    }

    /// Expose the frozen coefficient layout for checks against separately
    /// generated IBP maps and for repeated scalar transport evaluations.
    pub fn row(&self, power: i32, column: usize) -> Option<&ColourHelicities> {
        self.coefficients.get(&(power, column)).map(|v| &v.value)
    }

    /// Sum of absolute graph/target contributions to this numerical master
    /// weight before cancellation, per physical helicity and colour.
    pub fn weight_term_sum(&self, power: i32, column: usize) -> Option<&[[f64; 3]; 16]> {
        self.coefficients
            .get(&(power, column))
            .map(|v| &v.absolute_terms)
    }

    /// Contract complex RustFlow masters in the ordering used at preparation.
    /// All master arrays must start at their common lower bound, normally −2.
    pub fn project(
        &self,
        solver_order: &[ScalarSector],
        masters: &impl MasterValues,
        first_master: i32,
        first: i32,
        last: i32,
    ) -> Result<RawAmplitude, String> {
        self.project_values(
            solver_order,
            masters.coefficients(),
            masters.errors(),
            first_master,
            first,
            last,
        )
    }

    /// Apply the same ordered helicity projection to independently supplied
    /// scalar coefficients and absolute errors. The outer index is the
    /// Laurent power offset from `first_master`.
    pub fn project_values(
        &self,
        solver_order: &[ScalarSector],
        master_coefficients: &[Vec<symbolica_amflow::ComplexFloat>],
        master_errors: &[Vec<Float>],
        first_master: i32,
        first: i32,
        last: i32,
    ) -> Result<RawAmplitude, String> {
        if solver_order != self.masters
            || master_coefficients
                .iter()
                .any(|r| r.len() != self.masters.len())
            || master_errors.len() != master_coefficients.len()
            || master_errors.iter().any(|r| r.len() != self.masters.len())
        {
            return Err("scalar values/errors do not match the ordered projection basis".into());
        }
        if first > last || self.last < last - first_master {
            return Err("insufficient Laurent orders of the projection weights".into());
        }
        let mut coefficients = vec![ZERO; (last - first + 1) as usize];
        let mut errors = vec![[[0.; 3]; 16]; coefficients.len()];
        let mut residual = vec![ZERO; coefficients.len()];
        let mut absolute_term_sum = vec![[[0.; 3]; 16]; coefficients.len()];
        let mut roundoff = vec![[[0.; 3]; 16]; coefficients.len()];
        for out in first..=last {
            let i = (out - first) as usize;
            let mut terms = 0;
            for (&(n, m), row) in &self.coefficients {
                if row.value == ZERO || out - n < first_master {
                    continue;
                }
                let j = (out - n - first_master) as usize;
                let c = master_coefficients.get(j).ok_or_else(|| {
                    format!("master {m} requires ε^{} for output ε^{out}", out - n)
                })?;
                let z = C64::new(c[m].re.to_f64(), c[m].im.to_f64());
                let e = master_errors[j][m].to_f64();
                if !(z.re.is_finite() && z.im.is_finite() && e.is_finite() && e >= 0.) {
                    return Err("nonfinite scalar master or uncertainty".into());
                }
                let norm = z.re.hypot(z.im);
                terms += 1;
                for h in 0..16 {
                    for a in 0..3 {
                        let w = row.value[h][a];
                        let norm_w = w.re.hypot(w.im);
                        compensated_add(&mut coefficients[i][h][a], &mut residual[i][h][a], w * z);
                        errors[i][h][a] += norm_w * e;
                        absolute_term_sum[i][h][a] += norm_w * norm;
                    }
                }
            }
            let bound = (4. * f64::from(terms) + 8.) * f64::EPSILON / 2.;
            let gamma = bound / (1. - bound);
            roundoff[i] = absolute_term_sum[i].map(|row| row.map(|v| gamma * v));
            if !absolute_term_sum[i].iter().flatten().all(|v| v.is_finite()) {
                return Err("final amplitude term sum exceeds binary64 range".into());
            }
        }
        Ok(RawAmplitude {
            first,
            coefficients,
            scalar_abs_error: errors,
            absolute_term_sum,
            projection_roundoff_estimate: roundoff,
        })
    }
}
