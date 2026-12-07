//! Independent physical source from the public ancillary finite-ε measurements
//! of Buccioni, Kreer, Liu and Tancredi (arXiv:2312.10015). This module reads
//! their numeric data and maps the dotted integrals to our labelled corners.
//! Production AMF preparation never reads this source.
use super::{BankPoint, CommonBank, SectorCatalog, algebra::eliminate};
use crate::families::{Family, Mass, Propagator, ScalarSector};
use serde_json::{Value, json};
use std::path::Path;
use std::time::Instant;
use symbolica::prelude::*;
use symbolica_amflow::{ComplexFloat, Error, LaurentExpansion, Precision, Result};

mod condition;
pub(super) mod input;
pub use condition::LowerControls;
use input::Sample;

fn bad(s: impl Into<String>) -> Error {
    Error::InvalidInput(s.into())
}
fn dimensionful() -> [Rational; 7] {
    [
        Rational::from(1_000_000),
        Rational::from((-15_393_705_013i64, 47_152)),
        Rational::from((-39_849_685_741i64, 932_940)),
        Rational::from((-21_485_226_445i64, 77_264)),
        Rational::from((-48_342_263_815i64, 112_029)),
        Rational::from((83_218_910_153i64, 383_674)),
        Rational::from((526_133_493_760_001i64, 17_179_869_184i64)),
    ]
}

pub struct PublishedBoundary {
    pub point: BankPoint,
    pub top_mass_squared: Rational,
    pub masters: Vec<ScalarSector>,
    pub ordered: Vec<LaurentExpansion>,
    pub report: Value,
    regulators: Vec<Rational>,
    samples: Vec<Vec<Sample>>,
}

impl PublishedBoundary {
    /// Refit the complete vector after withholding the same regulator in
    /// every master. Contract these eight vectors with unchanged amplitude
    /// weights to measure coherent fit variation. Each returned uncertainty
    /// also covers the displacement from the supplied full-data estimate.
    pub fn leave_one_out_series(&self, omitted: usize) -> Result<Vec<LaurentExpansion>> {
        if omitted >= self.regulators.len() {
            return Err(bad("withheld regulator index is out of range"));
        }
        let eps = &self.regulators;
        let xs = eps
            .iter()
            .enumerate()
            .filter_map(|(j, e)| (j != omitted).then_some(e.clone()))
            .collect::<Vec<_>>();
        let p = Precision::decimal(95)?;
        let orders = self.ordered[0].coefficients.len();
        let stencils = (-2..=0)
            .map(|leading| weights(&xs, eps, orders, leading))
            .collect::<Vec<_>>();
        let mut out = self.ordered.clone();
        for (c, series) in out.iter_mut().enumerate() {
            let input = self.samples.iter().map(|r| &r[c]).collect::<Vec<_>>();
            let stencil = &stencils[(pole_bound(&self.masters[c]) + 2) as usize];
            let mut verified = 90;
            for (k, w) in stencil.iter().enumerate() {
                let power = k as i32 - 2;
                let (value, _) = combine_refs(p, w, &input);
                let diff = p.norm(&p.sub(&value, &series.coefficients[&power]));
                let error = series.comparison_errors[&power].clone() + diff;
                let relative = error.to_f64() / p.norm(&value).to_f64().max(1.);
                verified = verified.min((-relative.log10()).floor().clamp(0., 90.) as u32);
                series.coefficients.insert(power, value);
                series.comparison_errors.insert(power, error);
            }
            series.samples = xs.len();
            series.validation_samples = 1;
            series.verified_digits = Some(verified);
        }
        Ok(out)
    }

    pub fn top_mass_squared() -> Rational {
        dimensionful()[6].clone()
    }

    /// Evaluate the authors' dotted master basis from a supplied solution, at
    /// its own physical point, for independent finite-regulator form-factor
    /// checks. Each ordinary scalar is truncated at its recorded last power.
    /// The dotted reductions and both master bases are matched exactly before
    /// applying the finite-regulator weights. Values use mt²=1 and the raw
    /// dᴰk/(iπᴰ⁄²) measure, without an integration-prefactor conversion.
    pub fn dotted_samples(
        directory: &Path,
        source: &crate::ordered_solution::OrderedPhysicalSolution,
        regulators: &[Rational],
    ) -> Result<Vec<Vec<ComplexFloat>>> {
        let targets = input::targets(&std::fs::read_to_string(directory.join("calc.wl"))?)?;
        let n = targets.len();
        if n != source.masters.len() || regulators.is_empty() {
            return Err(bad(
                "the dotted conversion requires the complete scalar basis and regulators",
            ));
        }
        let catalog = SectorCatalog::from_families(targets.iter().map(|(f, _)| f.clone()));
        let at = &source.point;
        let x = std::array::from_fn(|i| match i {
            0 => Rational::from(1),
            1 => at.higgs_mass_squared.clone(),
            _ => at.coordinates[i - 2].clone(),
        });
        let p = Precision::decimal(75)?;
        let mut samples = Vec::new();
        for e in regulators {
            if e == &Rational::from(0) {
                return Err(bad("the finite-regulator test requires nonzero epsilon"));
            }
            let mut common = CommonBank::new(
                &catalog,
                Q,
                x.clone(),
                Rational::from(4) - e * &Rational::from(2),
            )
            .map_err(bad)?;
            if common.masters().count() != n {
                return Err(bad(
                    "dotted and ordinary scalar bases have different ranks at this event",
                ));
            }
            // R maps common corners to input corners. A maps common corners
            // to the authors' dotted targets. The wanted matrix is A R^-1.
            let mut r = Vec::with_capacity(n);
            for (i, key) in source.masters.iter().enumerate() {
                let mut row = vec![Rational::from(0); 2 * n];
                for (j, c) in common.reduce_corner(key).map_err(bad)? {
                    row[j] = c;
                }
                row[n + i] = Rational::from(1);
                r.push(row);
            }
            if eliminate(&Q, &mut r, n).len() != n {
                return Err(bad(
                    "ordinary source corners are dependent in the authors' chart",
                ));
            }
            let powers = (source.first_power..=source.last_power)
                .map(|k| p.rational(&signed_power(e, k)))
                .collect::<Vec<_>>();
            let ordinary = (0..n)
                .map(|i| {
                    source
                        .coefficients
                        .iter()
                        .zip(&powers)
                        .fold(p.zero(), |sum, (coeff, power)| {
                            p.add(&sum, &p.mul(power, &coeff[i]))
                        })
                })
                .collect::<Vec<_>>();
            let mut values = Vec::with_capacity(n);
            for (family, powers) in &targets {
                let mut weights = vec![Rational::from(0); n];
                for (j, a) in common.reduce(family, powers).map_err(bad)? {
                    for (w, v) in weights.iter_mut().zip(&r[j][n..]) {
                        if v != &Rational::from(0) {
                            *w += &a * v;
                        }
                    }
                }
                values.push(
                    weights
                        .iter()
                        .zip(&ordinary)
                        .filter(|(w, _)| **w != Rational::from(0))
                        .fold(p.zero(), |sum, (w, v)| {
                            p.add(&sum, &p.mul(&p.rational(w), v))
                        }),
                );
            }
            samples.push(values);
        }
        Ok(samples)
    }
    pub fn point() -> BankPoint {
        let row = dimensionful();
        let coordinates = std::array::from_fn(|i| &row[i] / &row[6]);
        let mass =
            row[..6].iter().fold(Rational::from(0), |a, v| a + v) / &row[6] - Rational::from(4);
        BankPoint {
            coordinates,
            higgs_mass_squared: mass,
        }
    }

    /// Read `config`, `calc.wl` and `results` from the authors' one_loop_amflow
    /// directory. The coordinate and regulator metadata are checked exactly.
    /// Only Laurent coefficients with a measured absolute uncertainty are returned.
    pub fn load(directory: &Path, ordered: &[ScalarSector], last: i32) -> Result<Self> {
        if !(-2..=3).contains(&last) || ordered.is_empty() {
            return Err(bad(
                "published fit covers ε^-2 through ε^3 for a nonempty ordered basis",
            ));
        }
        let start = Instant::now();
        let read =
            |name: &str| -> Result<String> { Ok(std::fs::read_to_string(directory.join(name))?) };
        let p = Precision::decimal(95)?;
        let eps = input::config(&read("config")?)?;
        let targets = input::targets(&read("calc.wl")?)?;
        let raw = input::values(&read("results")?, p)?;
        if raw.len() != eps.len() || raw.iter().any(|row| row.len() != targets.len()) {
            return Err(bad(
                "dimensions of the published sample table do not match its labels",
            ));
        }
        let catalog = SectorCatalog::from_families(targets.iter().map(|(f, _)| f.clone()));
        let point = Self::point();
        let mt2 = Self::top_mass_squared();
        let x = std::array::from_fn(|i| match i {
            0 => Rational::from(1),
            1 => point.higgs_mass_squared.clone(),
            _ => point.coordinates[i - 2].clone(),
        });
        let mut samples = Vec::new();
        let mt2_num = p.rational(&mt2);
        let mut maximum_inverse_row_sum = 0f64;
        let mut analytic_checks = 0usize;
        let mut max_analytic_relative = 0f64;
        for (e, raw_row) in eps.iter().zip(&raw) {
            let mut bank = CommonBank::new(
                &catalog,
                Q,
                x.clone(),
                Rational::from(4) - e * &Rational::from(2),
            )
            .map_err(bad)?;
            let n = bank.masters().count();
            if n != targets.len() {
                return Err(bad(format!(
                    "published {} targets vs {n} independent scalar corners",
                    targets.len()
                )));
            }
            let mut block = Vec::with_capacity(n);
            for (i, (f, powers)) in targets.iter().enumerate() {
                let mut row = vec![Rational::from(0); 2 * n];
                for (j, c) in bank.reduce(f, powers).map_err(bad)? {
                    row[j] = c;
                }
                row[n + i] = Rational::from(1);
                block.push(row);
            }
            if eliminate(&Q, &mut block, n).len() != n {
                return Err(bad(
                    "published dotted basis is singular at this regulator sample",
                ));
            }
            // I_dimensionful=(mt²)^(2−ε−Σa) I_dimensionless.
            let eps_factor = p.pow(&mt2_num, &p.rational(e));
            let normalized = raw_row
                .iter()
                .zip(&targets)
                .map(|(s, (_, powers))| {
                    let a: i64 = powers.iter().map(|n| i64::from(*n)).sum();
                    let scale = p.mul(&eps_factor, &p.powi(&mt2_num, a - 2));
                    Sample {
                        value: p.mul(&scale, &s.value),
                        error: p.norm(&scale) * s.error.clone(),
                    }
                })
                .collect::<Vec<_>>();
            let mut row = Vec::with_capacity(ordered.len());
            for key in ordered {
                let mut weights = vec![Rational::from(0); n];
                for (j, c) in bank.reduce_corner(key).map_err(bad)? {
                    for (a, v) in weights.iter_mut().zip(&block[j][n..]) {
                        if v != &Rational::from(0) {
                            *a += &c * v;
                        }
                    }
                }
                let w: f64 = weights
                    .iter()
                    .map(|v| p.norm(&p.rational(v)).to_f64())
                    .sum();
                maximum_inverse_row_sum = maximum_inverse_row_sum.max(w);
                row.push(combine(p, &weights, &normalized));
            }
            for (key, sample) in ordered.iter().zip(&row) {
                let Some(exact) = analytic_reference(key, &point, e, p)? else {
                    continue;
                };
                let difference = p.norm(&p.sub(&exact, &sample.value));
                let relative = difference.to_f64() / p.norm(&exact).to_f64().max(1.);
                max_analytic_relative = max_analytic_relative.max(relative);
                if difference > sample.error {
                    return Err(Error::Accuracy(format!(
                        "published data at ε={e}, {key:?}: analytic value differs by {difference}, propagated input error {}",
                        sample.error
                    )));
                }
                analytic_checks += 1;
            }
            samples.push(row);
        }
        let orders = (last + 3) as usize;
        let stencils = (-2..=0)
            .map(|leading| {
                let all = weights(&eps, &eps, orders, leading);
                let mut loo = Vec::new();
                for omitted in 0..eps.len() {
                    let xs = eps
                        .iter()
                        .enumerate()
                        .filter_map(|(i, x)| (i != omitted).then_some(x.clone()))
                        .collect::<Vec<_>>();
                    let coefficients = weights(&xs, &eps, orders, leading);
                    let predict = prediction(&xs, &eps, &eps[omitted], leading);
                    loo.push((coefficients, predict));
                }
                (all, loo)
            })
            .collect::<Vec<_>>();
        let mut pole_counts = [0; 3];
        let mut largest_absent_pole_ratio = 0f64;
        let mut result = Vec::new();
        let mut max_withheld_relative = 0f64;
        let mut worst_order_error = vec![0f64; orders];
        let mut input_error_by_order = vec![0f64; orders];
        let mut fit_change_by_order = vec![0f64; orders];
        let mut minimum_order_digits = vec![90u32; orders];
        for col in 0..ordered.len() {
            let values = samples.iter().map(|r| &r[col]).collect::<Vec<_>>();
            let leading = pole_bound(&ordered[col]);
            pole_counts[(leading + 2) as usize] += 1;
            let (all, loo) = &stencils[(leading + 2) as usize];
            // Check the asserted absences against an unconstrained full double-pole
            // fit before using the tighter Laurent bound to condition the extrapolation.
            for k in 0..(leading + 2) as usize {
                let (unconstrained, mut tolerance) = combine_refs(p, &stencils[0].0[k], &values);
                let change = stencils[0]
                    .1
                    .iter()
                    .map(|(subset, _)| {
                        let (v, _) = combine_refs(p, &subset[k], &values);
                        p.norm(&p.sub(&v, &unconstrained))
                    })
                    .max_by(|a, b| a.partial_cmp(b).unwrap())
                    .unwrap();
                tolerance += change * p.real(2);
                let residual = p.norm(&unconstrained);
                if !tolerance.is_zero() {
                    largest_absent_pole_ratio =
                        largest_absent_pole_ratio.max(residual.to_f64() / tolerance.to_f64());
                }
                if residual > tolerance {
                    return Err(Error::Accuracy(format!(
                        "unconstrained ε^{} fit contradicts pole bound {leading} for {:?}: residual {residual}, allowance {tolerance}",
                        k as i32 - 2,
                        ordered[col]
                    )));
                }
            }
            let mut fit = LaurentExpansion {
                coefficients: Default::default(),
                comparison_errors: Default::default(),
                verified_digits: None,
                working_bits: p.bits,
                samples: eps.len(),
                validation_samples: eps.len(),
                refinements: 1,
            };
            for (k, w) in all.iter().enumerate() {
                let (value, mut error) = combine_refs(p, w, &values);
                let mut difference = p.real(0);
                for (omitted, (subset, predict)) in loo.iter().enumerate() {
                    let (part, _) = combine_refs(p, &subset[k], &values);
                    let change = p.norm(&p.sub(&part, &value));
                    if change > difference {
                        difference = change;
                    }
                    if k == 0 {
                        let (at_point, _) = combine_refs(p, predict, &values);
                        let residual = p.norm(&p.sub(&at_point, &values[omitted].value)).to_f64()
                            / p.norm(&values[omitted].value).to_f64().max(1.);
                        max_withheld_relative = max_withheld_relative.max(residual);
                    }
                }
                // Input rounding propagated by |M^-1| and the interpolation
                // weights, plus the largest change across all eight 7-point fits.
                let scale = p.norm(&value).to_f64().max(1.);
                input_error_by_order[k] = input_error_by_order[k].max(error.to_f64() / scale);
                fit_change_by_order[k] =
                    fit_change_by_order[k].max(difference.to_f64() * 2. / scale);
                error += difference * p.real(2);
                let relative = error.to_f64() / scale;
                let digits = (-relative.log10()).floor().clamp(0., 90.) as u32;
                minimum_order_digits[k] = minimum_order_digits[k].min(digits);
                worst_order_error[k] = worst_order_error[k].max(relative);
                fit.coefficients.insert(k as i32 - 2, value);
                fit.comparison_errors.insert(k as i32 - 2, error);
                fit.verified_digits = Some(fit.verified_digits.unwrap_or(90).min(digits));
            }
            result.push(fit);
        }
        let report = json!({"source":"Buccioni, Kreer, Liu and Tancredi, arXiv:2312.10015, one_loop_amflow/results","repository":"https://github.com/Philipp-Alexander-Kreer/TTH/tree/13118efec74c5bfc81fba7c3df6194fea185f748/one_loop_amflow","scheme":"d^Dk/(i pi^(D/2)), D=4-2epsilon, Feynman +i0; invariant and mass arguments in units of mt^2","dimensionful_to_unit_mass":"(mt^2)^(sum(powers)-2+epsilon) per published target","coordinates":point.coordinates.clone().map(|v|v.to_string()),"h":point.higgs_mass_squared.to_string(),"mt_squared_GeV2":mt2.to_string(),"regulators":eps.iter().map(|v|v.to_string()).collect::<Vec<_>>(),"published_targets":targets.len(),"requested_masters":ordered.len(),"fit_lowest_power":-2,"fit_highest_power":last,"source_print_precision":36,"matrix_inverse_largest_row_sum":maximum_inverse_row_sum,"all_sample_count":eps.len(),"leave_one_out_fits":eps.len(),"worst_held_out_relative_sample_residual":max_withheld_relative,"minimum_digits_by_order":minimum_order_digits,"max_relative_uncertainty_by_order":worst_order_error,"uncertainty":"input decimal roundoff transformed by absolute matrix and interpolation weights, plus twice the maximum coefficient change over all leave-one-out fits; normalized by max(1,abs(value))","load_seconds":start.elapsed().as_secs_f64()});
        let mut report = report;
        report["max_propagated_input_uncertainty_by_order"] = json!(input_error_by_order);
        report["max_twice_leave_one_out_change_by_order"] = json!(fit_change_by_order);
        report["power_counting"] = json!({"leading_epsilon_power":[-2,-1,0],"masters_by_leading_bound":pole_counts,"max_unconstrained_absent_pole_to_allowance":largest_absent_pole_ratio});
        let mass_delta = &mt2 - &Rational::from(175 * 175);
        report["mass_difference_from_eq_8_2"] = json!({
            "paper_top_mass_GeV":175,
            "ancillary_minus_paper_mt_squared_GeV2":mass_delta.to_string(),
            "relative_difference_in_squared_mass":p.rational(&(&mass_delta/&Rational::from(175*175))).re.to_f64()
        });
        report["analytic_finite_epsilon_checks"] = json!({"integrals":["massive tadpole","timelike massless bubble"],"checked":analytic_checks,"max_scaled_residual":max_analytic_relative});
        report["original_sha256"] = json!({"config":"a9d3d7f9a4f0fb16c3de3db853dbf9c797408d6c0229cc47fe102b55024f667c","calc.wl":"707cee2bd37a045b1f4bf8166c17b8dabd094d094d6a1b1ff8f582eb75634e98","results":"73c95118b0c3c38257227be57857bf76d55e948b3820b8b145c9c391b2b5aeef"});
        Ok(Self {
            point,
            top_mass_squared: mt2,
            masters: ordered.to_vec(),
            ordered: result,
            report,
            regulators: eps,
            samples,
        })
    }
}

fn analytic_reference(
    key: &ScalarSector,
    point: &BankPoint,
    epsilon: &Rational,
    p: Precision,
) -> Result<Option<ComplexFloat>> {
    let e = p.rational(epsilon);
    if key.masses == [Mass::Top] {
        let gamma = p.gamma_real(&p.add(&p.i(1), &e).re)?;
        return Ok(Some(p.div(&gamma, &p.mul(&e, &p.sub(&p.i(1), &e)))));
    }
    if key.masses == [Mass::Zero, Mass::Zero] && key.intervals == [[0, 0, 1, 0, 0, 0, 0]] {
        let g = p.gamma_real(&e.re)?;
        let f = p.gamma_real(&p.sub(&p.i(1), &e).re)?;
        let n = p.gamma_real(&p.sub(&p.i(2), &p.mul(&p.i(2), &e)).re)?;
        let s = p.rational(&point.coordinates[0]);
        let minus_log = Complex::new(
            -p.log(&s).re,
            Float::with_val(p.bits, rug::float::Constant::Pi),
        );
        let cut = p.exp(&p.mul(&e, &minus_log));
        return Ok(Some(p.div(&p.mul(&p.mul(&g, &p.powi(&f, 2)), &cut), &n)));
    }
    Ok(None)
}

fn combine(p: Precision, weights: &[Rational], s: &[Sample]) -> Sample {
    let (value, error) = combine_refs(p, weights, &s.iter().collect::<Vec<_>>());
    Sample { value, error }
}
fn combine_refs(p: Precision, weights: &[Rational], s: &[&Sample]) -> (ComplexFloat, Float) {
    let mut value = p.zero();
    let mut error = p.real(0);
    for (w, sample) in weights
        .iter()
        .zip(s)
        .filter(|(w, _)| **w != Rational::from(0))
    {
        let w = p.rational(w);
        value = p.add(&value, &p.mul(&w, &sample.value));
        error += p.norm(&w) * sample.error.clone();
    }
    (value, error)
}
fn lagrange(xs: &[Rational], node: &Rational) -> Vec<Rational> {
    let mut coefficients = vec![Rational::from(1)];
    let mut denominator = Rational::from(1);
    for other in xs.iter().filter(|x| *x != node) {
        let mut shifted = vec![Rational::from(0); coefficients.len() + 1];
        for (i, c) in coefficients.iter().enumerate() {
            shifted[i] -= other * c;
            shifted[i + 1] += c;
        }
        denominator *= node - other;
        coefficients = shifted;
    }
    for c in &mut coefficients {
        *c /= &denominator;
    }
    coefficients
}
/// One-loop unit-corner power counting at the specified generic point. A
/// soft light line needs at least two other mass shells through its origin.
/// A lightlike pair can also pinch in its collinear interior.
fn pole_bound(key: &ScalarSector) -> i32 {
    if key.masses.len() <= 2 {
        return -1;
    }
    let mass_poly = |m: Mass| match m {
        Mass::Zero => [0; 7],
        Mass::Top => [1, 0, 0, 0, 0, 0, 0],
        Mass::Higgs => [0, 1, 0, 0, 0, 0, 0],
    };
    let mut soft_neighbors = vec![0; key.masses.len()];
    let mut has_collinear = false;
    let mut k = 0;
    for (i, &a) in key.masses.iter().enumerate() {
        for (j, &b) in key.masses.iter().enumerate().skip(i + 1) {
            let s = key.intervals[k];
            if a == Mass::Zero && s == mass_poly(b) {
                soft_neighbors[i] += 1;
            }
            if b == Mass::Zero && s == mass_poly(a) {
                soft_neighbors[j] += 1;
            }
            has_collinear |= a == Mass::Zero && b == Mass::Zero && s == [0; 7];
            k += 1;
        }
    }
    if has_collinear {
        -2
    } else if soft_neighbors.iter().any(|&n| n >= 2) {
        -1
    } else {
        0
    }
}

fn signed_power(x: &Rational, n: i32) -> Rational {
    if n < 0 {
        Rational::from(1) / x.pow(n.unsigned_abs().into())
    } else {
        x.pow(n as u64)
    }
}

fn weights(
    xs: &[Rational],
    columns: &[Rational],
    orders: usize,
    leading: i32,
) -> Vec<Vec<Rational>> {
    let mut out = vec![vec![Rational::from(0); columns.len()]; orders];
    for x in xs {
        let j = columns.iter().position(|v| v == x).unwrap();
        let basis = lagrange(xs, x);
        for (k, row) in out.iter_mut().enumerate() {
            let power = k as i32 - 2 - leading;
            if power >= 0 {
                row[j] = &basis[power as usize] * &signed_power(x, -leading);
            }
        }
    }
    out
}
fn prediction(xs: &[Rational], columns: &[Rational], at: &Rational, leading: i32) -> Vec<Rational> {
    columns
        .iter()
        .map(|x| {
            if !xs.contains(x) {
                return Rational::from(0);
            }
            let l = xs
                .iter()
                .filter(|y| *y != x)
                .fold(Rational::from(1), |a, y| a * (at - y) / (x - y));
            l * signed_power(&(x / at), -leading)
        })
        .collect()
}
