//! A validation-only fit using independently measured lower coefficients.
//! Each lower coefficient is one shared variable across all regulator nodes.
use super::*;
use std::collections::BTreeMap;

/// Independent coefficients, keyed by Laurent order, for a single master.
pub type LowerControls = BTreeMap<i32, (ComplexFloat, Float)>;

impl PublishedBoundary {
    /// Try additional interpolation constraints from another calculation at the
    /// same labelled point. Only positive coefficients with smaller propagated
    /// allowances are replaced. The original fit diagnostics remain available.
    pub fn refine_with_lower_orders(
        &mut self,
        point: &BankPoint,
        keys: &[ScalarSector],
        controls: &[LowerControls],
    ) -> Result<Value> {
        if point != &self.point || keys != self.masters || controls.len() != keys.len() {
            return Err(bad(
                "independent lower-order data use a different point or scalar basis",
            ));
        }
        let p = Precision::decimal(95)?;
        let eps = &self.regulators;
        let last = self.ordered[0]
            .coefficients
            .last_key_value()
            .ok_or_else(|| bad("empty source fit"))?
            .0
            .to_owned();
        let mut counts = vec![0; last.max(0) as usize];
        let mut best_gain = vec![1f64; counts.len()];
        let mut worst_old = vec![0f64; counts.len()];
        let mut worst_new = vec![0f64; counts.len()];
        let mut max_low_change = 0f64;
        let mut largest_fraction_from_lower = 0f64;
        let mut stencils = BTreeMap::new();
        for leading in -2..=0 {
            for highest in leading..=0 {
                let start = highest + 1;
                // Keep the highest power of the original eight-point fit:
                // prescribed coefficients replace unknowns rather than extending
                // the polynomial through extra, poorly determined high orders.
                let degree = (7 + leading - start) as usize;
                let full = least_squares_weights(eps, eps, (last + 3) as usize, start, degree)?;
                let next = least_squares_weights(eps, eps, (last + 3) as usize, start, degree + 1)?;
                let mut subsets = Vec::new();
                for omit in 0..eps.len() {
                    let xs = eps
                        .iter()
                        .enumerate()
                        .filter_map(|(j, e)| (j != omit).then_some(e.clone()))
                        .collect::<Vec<_>>();
                    subsets.push(least_squares_weights(
                        &xs,
                        eps,
                        (last + 3) as usize,
                        start,
                        degree,
                    )?);
                }
                stencils.insert((leading, highest), (full, subsets, next));
            }
        }
        for (c, (key, control)) in keys.iter().zip(controls).enumerate() {
            let leading = pole_bound(key);
            let source = &mut self.ordered[c];
            let samples = self.samples.iter().map(|r| &r[c]).collect::<Vec<_>>();
            for (&order, (reference, uncertainty)) in control {
                if order > 0 {
                    return Err(bad("independent conditioning inputs must end at ε^0"));
                }
                if let Some(value) = source.coefficients.get(&order) {
                    let diff = p.norm(&p.sub(reference, value));
                    let bound = source.comparison_errors[&order].clone() + uncertainty.clone();
                    let scale = p.norm(reference).to_f64().max(1.);
                    max_low_change = max_low_change.max(diff.to_f64() / scale);
                    if diff > bound {
                        return Err(Error::Accuracy(format!(
                            "independent lower coefficient at column {c}, ε^{order} differs by {diff}, allowance {bound}"
                        )));
                    }
                }
            }
            for order in 1..=last {
                let k = (order + 2) as usize;
                let previous = source.coefficients[&order].clone();
                let old_error = source.comparison_errors[&order].clone();
                let mut best = (previous.clone(), old_error.clone());
                let mut lower_fraction = 0.;
                for highest in leading..=0 {
                    if (leading..=highest).any(|j| !control.contains_key(&j)) {
                        break;
                    }
                    let (full, subsets, next) = &stencils[&(leading, highest)];
                    let (value, printed, lower) =
                        constrained(p, &full[k], eps, &samples, control, leading..=highest);
                    let (higher_degree, _, _) =
                        constrained(p, &next[k], eps, &samples, control, leading..=highest);
                    let mut variation = p.norm(&p.sub(&value, &higher_degree));
                    for subset in subsets {
                        let (v, _, _) =
                            constrained(p, &subset[k], eps, &samples, control, leading..=highest);
                        let d = p.norm(&p.sub(&v, &value));
                        if d > variation {
                            variation = d;
                        }
                    }
                    let err = printed + lower.clone() + variation * p.real(2);
                    if err < best.1 {
                        let change = p.norm(&p.sub(&value, &previous));
                        if change > err.clone() + old_error.clone() {
                            return Err(Error::Accuracy(format!(
                                "inconsistent high-order fits at column {c}, ε^{order}: {change}"
                            )));
                        }
                        lower_fraction = lower.to_f64() / err.to_f64();
                        best = (value, err);
                    }
                }
                let index = (order - 1) as usize;
                worst_old[index] =
                    worst_old[index].max(old_error.to_f64() / p.norm(&previous).to_f64().max(1.));
                worst_new[index] =
                    worst_new[index].max(best.1.to_f64() / p.norm(&best.0).to_f64().max(1.));
                if best.1 < old_error {
                    counts[index] += 1;
                    best_gain[index] = best_gain[index].max(old_error.to_f64() / best.1.to_f64());
                    largest_fraction_from_lower = largest_fraction_from_lower.max(lower_fraction);
                    source.coefficients.insert(order, best.0);
                    source.comparison_errors.insert(order, best.1);
                }
            }
            source.verified_digits = source
                .coefficients
                .iter()
                .map(|(k, v)| {
                    let err = source.comparison_errors[k].to_f64() / p.norm(v).to_f64().max(1.);
                    (-err.log10()).floor().clamp(0., 90.) as u32
                })
                .min();
        }
        let result = json!({"highest_order":last,"lower_orders_used":[-2,-1,0],"positive_coefficients_improved":counts,
            "maximum_improvement_factor_per_order":best_gain,"original_maximum_scaled_error_per_positive_order":worst_old,
            "constrained_maximum_scaled_error_per_positive_order":worst_new,"maximum_lower_control_disagreement":max_low_change,
            "largest_shared_lower_error_fraction_in_selected_fit":largest_fraction_from_lower,
            "uncertainty":"independent lower errors contribute |sum_i w_i epsilon_i^j| delta(a_j) for each shared coefficient; absolute finite-sample rounding and twice the larger of the coherent degree-raise change and all leave-one-out coefficient changes are added. The overdetermined exact rational moment system keeps the highest original Taylor power and makes no statistical covariance assumption."});
        self.report["independent_lower_order_refinement"] = result.clone();
        Ok(result)
    }
}

fn constrained(
    p: Precision,
    w: &[Rational],
    eps: &[Rational],
    samples: &[&Sample],
    control: &LowerControls,
    orders: std::ops::RangeInclusive<i32>,
) -> (ComplexFloat, Float, Float) {
    let (mut value, input_error) = combine_refs(p, w, samples);
    let mut lower_error = p.real(0);
    for j in orders {
        let weight = w
            .iter()
            .zip(eps)
            .fold(Rational::from(0), |a, (w, e)| a + w * &signed_power(e, j));
        let factor = p.rational(&weight);
        let (c, uncertainty) = &control[&j];
        value = p.sub(&value, &p.mul(&factor, c));
        lower_error += p.norm(&factor) * uncertainty.clone();
    }
    (value, input_error, lower_error)
}

/// Exact least-squares extraction from all nodes. For polynomial degree d the
/// moment matrix is (V^T V)_ij = sum_t t^(i+j). The complete fit and its
/// leave-one-out validations use the same degree and externally prescribed powers.
fn least_squares_weights(
    nodes: &[Rational],
    columns: &[Rational],
    orders: usize,
    leading: i32,
    degree: usize,
) -> Result<Vec<Vec<Rational>>> {
    if degree >= nodes.len() {
        return Err(bad("too few nodes for a constrained polynomial fit"));
    }
    let n = degree + 1;
    let v = nodes
        .iter()
        .map(|x| (0..n).map(|k| x.pow(k as u64)).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    let mut moment = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| {
                    v.iter()
                        .fold(Rational::from(0), |a, row| a + &row[i] * &row[j])
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    for (i, row) in moment.iter_mut().enumerate() {
        row.extend((0..n).map(|j| Rational::from(i64::from(i == j))));
    }
    if super::super::algebra::eliminate(&Q, &mut moment, n).len() != n {
        return Err(bad("singular constrained interpolation stencil"));
    }
    let mut out = vec![vec![Rational::from(0); columns.len()]; orders];
    for (k, row) in out.iter_mut().enumerate() {
        let degree = k as i32 - 2 - leading;
        if degree < 0 || degree as usize >= n {
            continue;
        }
        for (j, x) in nodes.iter().enumerate() {
            let c = columns
                .iter()
                .position(|v| v == x)
                .ok_or_else(|| bad("missing constrained interpolation coordinate"))?;
            let w = moment[degree as usize][n..]
                .iter()
                .zip(&v[j])
                .fold(Rational::from(0), |a, (b, c)| a + b * c);
            row[c] = w * signed_power(x, -leading);
        }
    }
    Ok(out)
}
