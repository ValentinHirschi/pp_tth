//! Exact univariate-in-ε scalar reductions and numerical helicity assembly.

use super::wide::{Wide, WideComplex, WideRows, narrow, narrow_rows, widen};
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
type Row = BTreeMap<usize, Vec<(i32, Wide)>>;
const ZERO: ColourHelicities = [[C64 { re: 0., im: 0. }; 3]; 16];

/// Convert a rational function over the single variable ε to a Laurent
/// series. Keep the arithmetic exact until the final binary64 weights.
fn laurent(f: &Function, last: i32) -> Result<Vec<(i32, Wide)>, String> {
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
        let v = Wide::from(&c);
        if !v.to_f64().is_finite() {
            return Err("IBP coefficient overflows binary64".into());
        }
        if v != Wide::default() {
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
            laurent(&f.to_rational_polynomial(&Q, &Z, None), 2)
                .unwrap()
                .into_iter()
                .map(|(i, v)| (i, v.to_f64()))
                .collect::<Vec<_>>(),
            vec![(-1, 1.), (0, 5.), (1, 15.), (2, 45.)]
        );
        let g = (&e * &e + 1).to_rational_polynomial(&Q, &Z, None);
        assert_eq!(
            laurent(&g, 4)
                .unwrap()
                .into_iter()
                .map(|(i, v)| (i, v.to_f64()))
                .collect::<Vec<_>>(),
            vec![(0, 1.), (2, 1.)]
        );
    }
    #[test]
    fn scale_convolution_combines_the_same_uncertain_scalar_before_bounding() {
        use crate::families::{Mass, Propagator};
        let family = Family {
            propagators: vec![Propagator {
                mass: Mass::Top,
                shift: [0; 4],
            }],
        };
        let catalog = SectorCatalog::from_families([family]);
        let point = PhaseSpacePoint::new(
            [
                [29. / 16., 0., 0., 29. / 16.],
                [29. / 16., 0., 0., -29. / 16.],
                [1.25, 0.75, 0., 0.],
                [1.25, 0., 0.75, 0.],
                [1.125, -0.75, -0.75, 0.],
            ],
            1.,
            0.375,
        )
        .unwrap();
        let mut tree_factors = ZERO;
        tree_factors[0][0] = C64::new(1., 0.);
        tree_factors[0][1] = C64::new(1., 0.);
        tree_factors[1][0] = C64::new(0., 1.);
        tree_factors[2][0] = C64::new(0., -1.);
        let mut projection = MasterProjection::new(&catalog, &point, 1)
            .unwrap()
            .with_born_interference(&tree_factors);
        let mut h = WideRows::default();
        h[0][0].re = Wide::from(1.);
        h[0][1].re = Wide::from(-1.);
        h[1][0].re = Wide::from(1.);
        h[2][0].re = Wide::from(1.);
        projection
            .coefficients
            .entry((0, 0))
            .or_default()
            .add(&h, Wide::from(1.));
        projection
            .coefficients
            .entry((1, 0))
            .or_default()
            .add(&h, Wide::from(-1.));
        let as_complex = |v| {
            symbolica_amflow::ComplexFloat::new(Float::with_val(128, v), Float::with_val(128, 0))
        };
        let values = vec![vec![as_complex(7.)], vec![as_complex(3.)]];
        let errors = vec![
            vec![Float::with_val(128, 0.5)],
            vec![Float::with_val(128, 0.25)],
        ];
        let raw = projection
            .project_values(&projection.masters, &values, &errors, 0, 1, 1)
            .unwrap();
        let scaled = projection
            .project_scaled_values(&projection.masters, &values, &errors, 0, 1, 1, &[1., 1.])
            .unwrap();
        assert_eq!(
            (
                raw.coefficients[0][0][0].re,
                raw.scalar_abs_error[0][0][0],
                raw.absolute_term_sum[0][0][0]
            ),
            (-4., 0.75, 10.)
        );
        assert_eq!(
            (
                scaled.coefficients[0][0][0].re,
                scaled.scalar_abs_error[0][0][0],
                scaled.absolute_term_sum[0][0][0]
            ),
            (3., 0.25, 3.)
        );
        let budgets = scaled.interference_abs_error.unwrap();
        assert_eq!(
            (budgets[0][0], budgets[0][1], budgets[0][2], budgets[0][16]),
            (0., 0.25, 0.25, 0.)
        );
        assert!(scaled.numerator_roundoff_sensitivity[0][0][0] > f64::EPSILON * 3.);
    }
}

#[derive(Clone)]
struct Sum {
    value: ColourHelicities,
    extended: WideRows,
    absolute_terms: [[f64; 3]; 16],
}
impl Default for Sum {
    fn default() -> Self {
        Self {
            value: ZERO,
            extended: WideRows::default(),
            absolute_terms: [[0.; 3]; 16],
        }
    }
}
impl Sum {
    fn add(&mut self, x: &WideRows, w: Wide) {
        for h in 0..16 {
            for c in 0..3 {
                let term = x[h][c] * w;
                self.extended[h][c] += term;
                self.value[h][c] = narrow(self.extended[h][c]);
                let magnitude = narrow(term);
                self.absolute_terms[h][c] += magnitude.re.hypot(magnitude.im);
            }
        }
    }
}

#[derive(Default)]
struct ScaledWeight {
    value: WideRows,
    absolute_products: [[f64; 3]; 16],
    absolute_graph_terms: [[f64; 3]; 16],
    interference_norms: [f64; 17],
    terms: u32,
}

/// For one scalar Laurent coefficient the same complex perturbation enters
/// every colour and helicity. Contract the coefficient first, then take its
/// magnitude. Row 16 is the full spin sum.
fn interference_norms(weight: &WideRows, born: &WideRows) -> [f64; 17] {
    let mut norms = [0.; 17];
    let mut spin_sum = WideComplex::default();
    for (i, (w, tree)) in weight.iter().zip(born).enumerate() {
        let mut helicity = WideComplex::default();
        for (c, factor) in w.iter().zip(tree) {
            helicity += *c * *factor;
        }
        spin_sum += helicity;
        let h = narrow(helicity);
        norms[i] = h.re.hypot(h.im);
    }
    let total = narrow(spin_sum);
    norms[16] = total.re.hypot(total.im);
    norms
}

fn wide_roundoff_factor(operations: f64) -> f64 {
    let bound = operations * 2.0_f64.powi(-105);
    bound / (1. - bound)
}

/// Ordered Laurent coefficients and absolute uncertainties supplied by a
/// scalar solver. Both arrays are indexed by epsilon power and master column.
pub trait MasterValues {
    fn coefficients(&self) -> &[Vec<symbolica_amflow::ComplexFloat>];
    fn errors(&self) -> &[Vec<Float>];
    fn verified_digits(&self) -> u32;
    fn accepted_charts(&self) -> usize;
}

impl MasterValues for KernelSolution {
    fn coefficients(&self) -> &[Vec<symbolica_amflow::ComplexFloat>] {
        &self.coefficients
    }
    fn errors(&self) -> &[Vec<Float>] {
        &self.errors
    }
    fn verified_digits(&self) -> u32 {
        self.verified_digits
    }
    fn accepted_charts(&self) -> usize {
        self.diagnostics.steps
    }
}

impl MasterValues for crate::transport::MasterSolution {
    fn coefficients(&self) -> &[Vec<symbolica_amflow::ComplexFloat>] {
        &self.coefficients
    }
    fn errors(&self) -> &[Vec<Float>] {
        &self.errors
    }
    fn verified_digits(&self) -> u32 {
        self.verified_digits
    }
    fn accepted_charts(&self) -> usize {
        self.diagnostics.steps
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
    born_interference: Option<WideRows>,
    pub graphs: usize,
    pub largest_numerator_check: f64,
    worst_numerator_graph: Option<String>,
    largest_cartesian_check: f64,
    condition: super::ChartCondition,
    held_out_sites: usize,
    checked_graphs: usize,
}

#[derive(Clone, Debug)]
pub struct NumeratorAccuracy {
    pub requested_relative_tolerance: f64,
    pub meets_requested_tolerance: bool,
    /// Maximum among sampled graphs. Use `measured_target_residual` when a
    /// projection can contain constructed targets without a numerator holdout.
    pub worst_target_residual: f64,
    pub worst_cartesian_residual: f64,
    pub worst_graph: Option<String>,
    pub held_out_sites: usize,
    pub checked_graphs: usize,
    pub unchecked_graphs: usize,
    pub condition: super::ChartCondition,
}

impl NumeratorAccuracy {
    pub fn measured_target_residual(&self) -> Option<f64> {
        (self.held_out_sites > 0).then_some(self.worst_target_residual)
    }

    pub fn measured_cartesian_residual(&self) -> Option<f64> {
        (self.held_out_sites > 0).then_some(self.worst_cartesian_residual)
    }
}

impl serde::Serialize for NumeratorAccuracy {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeStruct;
        let mut out = serializer.serialize_struct("NumeratorAccuracy", 9)?;
        out.serialize_field(
            "requested_relative_tolerance",
            &self.requested_relative_tolerance,
        )?;
        out.serialize_field("meets_requested_tolerance", &self.meets_requested_tolerance)?;
        out.serialize_field("worst_target_residual", &self.measured_target_residual())?;
        out.serialize_field(
            "worst_cartesian_residual",
            &self.measured_cartesian_residual(),
        )?;
        out.serialize_field("worst_graph", &self.worst_graph)?;
        out.serialize_field("held_out_sites", &self.held_out_sites)?;
        out.serialize_field("checked_graphs", &self.checked_graphs)?;
        out.serialize_field("unchecked_graphs", &self.unchecked_graphs)?;
        out.serialize_field("condition", &self.condition)?;
        out.end()
    }
}

#[derive(Clone)]
pub struct RawAmplitude {
    pub first: i32,
    pub coefficients: Vec<ColourHelicities>,
    /// Propagated scalar-master uncertainty in complex amplitude magnitude.
    pub scalar_abs_error: Vec<[[f64; 3]; 16]>,
    /// The 16 signed Born interferences and their spin sum, with every
    /// occurrence of the same uncertain scalar combined at amplitude level.
    pub(crate) interference_abs_error: Option<Vec<[f64; 17]>>,
    /// Σ |w| |I| over scalar masters and Laurent powers. Dividing by the
    /// magnitude of the result measures cancellation in the final contraction.
    pub absolute_term_sum: Vec<[[f64; 3]; 16]>,
    /// Roundoff estimate for the 106-bit scale convolution and master sum,
    /// including the final binary64 rounding. The input scale coefficients,
    /// fitted numerator and reduced master weights are taken as supplied.
    pub projection_roundoff_estimate: Vec<[[f64; 3]; 16]>,
    /// Response scale to independent, one-binary64-epsilon relative shifts
    /// of the graph/target contributions before their cancellations.
    pub numerator_roundoff_sensitivity: Vec<[[f64; 3]; 16]>,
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
            born_interference: None,
            graphs: 0,
            largest_numerator_check: 0.,
            worst_numerator_graph: None,
            largest_cartesian_check: 0.,
            condition: super::ChartCondition::default(),
            held_out_sites: 0,
            checked_graphs: 0,
        }
    }

    pub(crate) fn with_born_interference(mut self, factors: &ColourHelicities) -> Self {
        self.born_interference = Some(factors.map(|row| row.map(widen)));
        self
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
        if let Some((table, MissingTableRows::Error)) = &self.table {
            table.check_channel(weights.channel)?;
        }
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
                    for (i, coefficient) in row.extended.iter().chain(&row.higher).enumerate() {
                        let power = order + i as i32;
                        if power > self.last {
                            break;
                        }
                        self.coefficients
                            .entry((power, master))
                            .or_default()
                            .add(coefficient, c);
                    }
                }
            }
        }
        self.graphs += 1;
        if weights.check.held_out_points > 0 {
            self.checked_graphs += 1;
            if self.worst_numerator_graph.is_none()
                || weights.check.largest_scaled_error > self.largest_numerator_check
            {
                self.worst_numerator_graph = Some(weights.graph.clone());
                self.largest_numerator_check = weights.check.largest_scaled_error;
            }
            self.largest_cartesian_check = self
                .largest_cartesian_check
                .max(weights.check.largest_cartesian_error);
            self.held_out_sites += weights.check.held_out_points;
        }
        self.condition.external_gram = self
            .condition
            .external_gram
            .max(weights.check.condition.external_gram);
        self.condition.cartesian = self
            .condition
            .cartesian
            .max(weights.check.condition.cartesian);
        self.condition.denominator_coordinates = self
            .condition
            .denominator_coordinates
            .max(weights.check.condition.denominator_coordinates);
        Ok(())
    }

    /// Check the measured D7 holdout against the caller's requested relative
    /// tolerance. A miss is returned as a reported value so a caller may
    /// retain the result with its numerical status or require a stricter run.
    pub fn numerator_accuracy(&self, relative_tolerance: f64) -> Result<NumeratorAccuracy, String> {
        if !relative_tolerance.is_finite() || relative_tolerance <= 0. {
            return Err("numerator tolerance must be finite and positive".into());
        }
        Ok(NumeratorAccuracy {
            requested_relative_tolerance: relative_tolerance,
            meets_requested_tolerance: self.checked_graphs > 0
                && self.checked_graphs == self.graphs
                && self.largest_numerator_check <= relative_tolerance,
            worst_target_residual: self.largest_numerator_check,
            worst_cartesian_residual: self.largest_cartesian_check,
            worst_graph: self.worst_numerator_graph.clone(),
            held_out_sites: self.held_out_sites,
            checked_graphs: self.checked_graphs,
            unchecked_graphs: self.graphs - self.checked_graphs,
            condition: self.condition,
        })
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

    /// Lowest Laurent power at which an individual graph/target contribution
    /// enters the one-binary64-epsilon numerator sensitivity model. A signed
    /// cancellation in the summed weight does not remove this demand.
    pub fn first_sensitivity_power_for_master(&self, master: usize) -> Option<i32> {
        self.coefficients
            .iter()
            .find_map(|(&(power, column), row)| {
                (column == master && row.absolute_terms.iter().flatten().any(|&v| v > 0.))
                    .then_some(power)
            })
    }

    /// Audit an analytically known zero of the joint CDR−HV spin projection
    /// before removing its floating-point residuals from the scalar layout.
    /// The caller establishes that only simple, internally massive sectors
    /// with at most four propagators enter this projection.
    pub(crate) fn massive_external_spin_valuation(&mut self) -> Result<(f64, f64), String> {
        let global_scale = self
            .coefficients
            .values()
            .map(|row| row.absolute_terms[0][0])
            .fold(f64::MIN_POSITIVE, f64::max);
        let mut absolute = 0_f64;
        for (&(power, _), row) in &self.coefficients {
            if power >= 1 {
                continue;
            }
            let z = row.value[0][0];
            let error = z.re.hypot(z.im);
            absolute = absolute.max(error);
        }
        let worst = absolute / global_scale;
        if !worst.is_finite() || worst > 1e-7 {
            return Err(format!(
                "massive external-spin dimension-shift identity failed the reduced-weight check ({worst:.3e})"
            ));
        }
        self.coefficients.retain(|(power, _), _| *power >= 1);
        Ok((absolute, worst))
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

    /// Project after multiplying the helicity master weights by the supplied
    /// regular scale series in epsilon. Index zero holds the constant factor.
    pub fn project_scaled(
        &self,
        ordered: &[ScalarSector],
        masters: &impl MasterValues,
        first_master: i32,
        first: i32,
        last: i32,
        scale: &[f64],
    ) -> Result<RawAmplitude, String> {
        self.project_scaled_values(
            ordered,
            masters.coefficients(),
            masters.errors(),
            first_master,
            first,
            last,
            scale,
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
        self.project_scaled_values(
            solver_order,
            master_coefficients,
            master_errors,
            first_master,
            first,
            last,
            &[1.],
        )
    }

    /// Combine every weight multiplying the *same scalar coefficient* before
    /// propagating its error. Distinct masters and distinct Laurent
    /// coefficients have separate supplied error bounds. Trailing scale
    /// coefficients beyond the provided slice are zero.
    pub fn project_scaled_values(
        &self,
        solver_order: &[ScalarSector],
        master_coefficients: &[Vec<symbolica_amflow::ComplexFloat>],
        master_errors: &[Vec<Float>],
        first_master: i32,
        first: i32,
        last: i32,
        scale: &[f64],
    ) -> Result<RawAmplitude, String> {
        if scale.is_empty() || !scale.iter().all(|v| v.is_finite()) {
            return Err("the scale series must contain finite coefficients".into());
        }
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
        let mut coefficients = vec![WideRows::default(); (last - first + 1) as usize];
        let mut errors = vec![[[0.; 3]; 16]; coefficients.len()];
        let mut interference_abs_error = self
            .born_interference
            .as_ref()
            .map(|_| vec![[0.; 17]; coefficients.len()]);
        let mut absolute_term_sum = vec![[[0.; 3]; 16]; coefficients.len()];
        let mut roundoff = vec![[[0.; 3]; 16]; coefficients.len()];
        let mut numerator_sensitivity = vec![[[0.; 3]; 16]; coefficients.len()];
        let mut scaled = BTreeMap::<(i32, usize), ScaledWeight>::new();
        let identity_scale = scale == [1.];
        for (&(power, master), row) in &self.coefficients {
            for (offset, &c) in scale.iter().enumerate() {
                let offset = i32::try_from(offset).map_err(|e| e.to_string())?;
                let n = power
                    .checked_add(offset)
                    .ok_or("scale power exceeds the supported range")?;
                if n > last - first_master {
                    break;
                }
                if c == 0. {
                    continue;
                }
                let sum = scaled.entry((n, master)).or_default();
                sum.terms += 1;
                let abs_scale = c.abs();
                let c = Wide::from(c);
                for h in 0..16 {
                    for colour in 0..3 {
                        let term = row.extended[h][colour] * c;
                        sum.value[h][colour] += term;
                        sum.absolute_graph_terms[h][colour] +=
                            abs_scale * row.absolute_terms[h][colour];
                        if !identity_scale {
                            let term = narrow(term);
                            sum.absolute_products[h][colour] += term.re.hypot(term.im);
                        }
                    }
                }
            }
        }
        scaled.retain(|_, r| {
            r.value
                .iter()
                .flatten()
                .any(|z| *z != WideComplex::default())
                || r.absolute_products.iter().flatten().any(|&v| v != 0.)
                || r.absolute_graph_terms.iter().flatten().any(|&v| v != 0.)
        });
        if let Some(born) = &self.born_interference {
            for row in scaled.values_mut() {
                row.interference_norms = interference_norms(&row.value, born);
            }
        }
        for out in first..=last {
            let i = (out - first) as usize;
            let mut terms = 0;
            for (&(n, m), row) in &scaled {
                if out - n < first_master {
                    continue;
                }
                let j = (out - n - first_master) as usize;
                let Some(c) = master_coefficients.get(j) else {
                    if row
                        .value
                        .iter()
                        .flatten()
                        .all(|w| *w == WideComplex::default())
                    {
                        continue;
                    }
                    return Err(format!(
                        "master {m} requires ε^{} for output ε^{out}",
                        out - n
                    ));
                };
                let z = WideComplex::new(c[m].re.to_double_float(), c[m].im.to_double_float());
                let rounded = narrow(z);
                let e = master_errors[j][m].to_f64();
                if !(rounded.re.is_finite() && rounded.im.is_finite() && e.is_finite() && e >= 0.) {
                    return Err("nonfinite scalar master or uncertainty".into());
                }
                let norm = rounded.re.hypot(rounded.im);
                if let Some(budgets) = &mut interference_abs_error {
                    for (budget, weight) in budgets[i].iter_mut().zip(row.interference_norms) {
                        *budget += weight * e;
                    }
                }
                terms += 1;
                let scale_roundoff = if identity_scale {
                    0.
                } else {
                    wide_roundoff_factor(2. * f64::from(row.terms) + 1.)
                };
                for h in 0..16 {
                    for a in 0..3 {
                        let w = narrow(row.value[h][a]);
                        let norm_w = w.re.hypot(w.im);
                        coefficients[i][h][a] += row.value[h][a] * z;
                        roundoff[i][h][a] += scale_roundoff * row.absolute_products[h][a] * norm;
                        numerator_sensitivity[i][h][a] +=
                            f64::EPSILON * row.absolute_graph_terms[h][a] * norm;
                        errors[i][h][a] += norm_w * e;
                        absolute_term_sum[i][h][a] += norm_w * norm;
                    }
                }
            }
            let gamma = wide_roundoff_factor(4. * f64::from(terms) + 8.);
            for h in 0..16 {
                for a in 0..3 {
                    let rounded = narrow(coefficients[i][h][a]);
                    roundoff[i][h][a] += gamma * absolute_term_sum[i][h][a]
                        + rounded.re.hypot(rounded.im) * (f64::EPSILON / 2.);
                }
            }
            if !absolute_term_sum[i].iter().flatten().all(|v| v.is_finite()) {
                return Err("final amplitude term sum exceeds binary64 range".into());
            }
        }
        Ok(RawAmplitude {
            first,
            coefficients: coefficients.iter().map(narrow_rows).collect(),
            scalar_abs_error: errors,
            interference_abs_error,
            absolute_term_sum,
            projection_roundoff_estimate: roundoff,
            numerator_roundoff_sensitivity: numerator_sensitivity,
        })
    }
}
