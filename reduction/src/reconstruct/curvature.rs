//! Exact zero-curvature check on the serialized two-coordinate connection.
use super::polynomial::{Fraction, Polynomial, multiply, one};
use serde::Deserialize;
use serde_json::{Value, json};
use std::time::Instant;
use symbolica::prelude::{Integer, Rational};

#[derive(Deserialize)]
struct Term {
    powers: Vec<usize>,
    coefficient: String,
}

#[derive(Deserialize)]
struct Row {
    label: String,
    numerator: Vec<Term>,
    denominator: Vec<Term>,
}

fn parse(terms: Vec<Term>, variables: usize) -> Result<Polynomial, String> {
    let mut out = Polynomial::new();
    for term in terms {
        if term.powers.len() != variables {
            return Err("wrong map powers dimension".into());
        }
        let (n, d) = term
            .coefficient
            .split_once('/')
            .unwrap_or((&term.coefficient, "1"));
        let read = |s: &str| {
            s.parse::<Integer>()
                .map_err(|_| format!("invalid integer {s}"))
        };
        let den = read(d)?;
        if den.is_zero() {
            return Err("zero rational coefficient denominator".into());
        }
        let c = Rational::from((read(n)?, den));
        if !c.is_zero() && out.insert(term.powers, c).is_some() {
            return Err("duplicated monomial".into());
        }
    }
    Ok(out)
}

fn difference(a: Polynomial, b: &Polynomial) -> Polynomial {
    let mut out = a;
    for (powers, coefficient) in b {
        let c = out.entry(powers.clone()).or_insert_with(Rational::zero);
        *c = &*c - coefficient;
    }
    out.retain(|_, c| !c.is_zero());
    out
}

fn sub(a: Fraction, b: Fraction) -> Fraction {
    if b.numerator.is_empty() {
        return a;
    }
    if a.numerator.is_empty() {
        return Fraction {
            numerator: difference(a.numerator, &b.numerator),
            denominator: b.denominator,
        };
    }
    if a.denominator == b.denominator {
        return Fraction {
            numerator: difference(a.numerator, &b.numerator),
            denominator: a.denominator,
        };
    }
    Fraction {
        numerator: difference(
            multiply(&a.numerator, &b.denominator),
            &multiply(&b.numerator, &a.denominator),
        ),
        denominator: multiply(&a.denominator, &b.denominator),
    }
}

fn derivative(poly: &Polynomial, axis: usize) -> Polynomial {
    poly.iter()
        .filter_map(|(p, c)| {
            let degree = p[axis];
            if degree == 0 {
                return None;
            }
            let mut powers = p.clone();
            powers[axis] -= 1;
            Some((powers, c * &Rational::from(Integer::from(degree as u64))))
        })
        .collect()
}

fn diff(f: &Fraction, axis: usize) -> Fraction {
    Fraction {
        numerator: difference(
            multiply(&derivative(&f.numerator, axis), &f.denominator),
            &multiply(&f.numerator, &derivative(&f.denominator, axis)),
        ),
        denominator: multiply(&f.denominator, &f.denominator),
    }
}

fn product(a: &Fraction, b: &Fraction, variables: usize) -> Fraction {
    if a.numerator.is_empty() || b.numerator.is_empty() {
        return Fraction {
            numerator: Polynomial::new(),
            denominator: one(variables),
        };
    }
    Fraction {
        numerator: multiply(&a.numerator, &b.numerator),
        denominator: multiply(&a.denominator, &b.denominator),
    }
}

/// Verify the rational matrix identity ∂u A_v − ∂v A_u + A_v A_u − A_u A_v = 0.
/// The input is the exported artifact so parsing, variable order and row labels
/// are also checked; no fresh IBP probes or floating-point comparisons enter.
pub fn check_connection_curvature(
    map: &Value,
    basis: &[&str],
    axes: [&str; 2],
) -> Result<Value, String> {
    let timer = Instant::now();
    let (vars, axes_index, entries) = decode(map, basis, &axes)?;
    let (i0, i1) = (axes_index[0], axes_index[1]);
    let n = basis.len();
    let at = |axis: usize, row: usize, col: usize| &entries[(axis * n + row) * n + col];
    for row in 0..n {
        for col in 0..n {
            let mut c = sub(diff(at(1, row, col), i0), diff(at(0, row, col), i1));
            for k in 0..n {
                let comm = sub(
                    product(at(0, row, k), at(1, k, col), vars.len()),
                    product(at(1, row, k), at(0, k, col), vars.len()),
                );
                c = sub(c, comm);
            }
            if !c.numerator.is_empty() {
                return Err(format!(
                    "connection curvature at ({row},{col}) has {} nonzero numerator terms",
                    c.numerator.len()
                ));
            }
        }
    }
    Ok(
        json!({"method":"exact sparse polynomial identity over Q, after reading exported terms and clearing denominators",
              "axes":axes,"basis":basis,"entries_proved_zero":n*n,"ibp_probes":0,"wall_seconds":timer.elapsed().as_secs_f64()}),
    )
}

fn decode(
    map: &Value,
    basis: &[&str],
    axes: &[&str],
) -> Result<(Vec<String>, Vec<usize>, Vec<Fraction>), String> {
    if map["schema"] != "pp-tth-rational-map-v1" {
        return Err("unrecognized rational map schema".into());
    }
    let vars: Vec<String> =
        serde_json::from_value(map["variables"].clone()).map_err(|e| e.to_string())?;
    let rows: Vec<Row> =
        serde_json::from_value(map["coefficients"].clone()).map_err(|e| e.to_string())?;
    let n = basis.len();
    if n == 0
        || axes.len() < 2
        || rows.len() != axes.len() * n * n
        || axes.iter().collect::<std::collections::BTreeSet<_>>().len() != axes.len()
    {
        return Err("malformed connection axes or matrix dimensions".into());
    }
    let axis_index = axes
        .iter()
        .map(|a| {
            vars.iter()
                .position(|k| k == a)
                .ok_or("missing connection coordinate")
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut entries = Vec::new();
    for (i, row) in rows.into_iter().enumerate() {
        let expected = format!(
            "d{}_d{}_from_{}",
            basis[(i / n) % n],
            axes[i / (n * n)],
            basis[i % n]
        );
        if row.label != expected {
            return Err(format!(
                "wrong connection label {}; expected {expected}",
                row.label
            ));
        }
        let f = Fraction {
            numerator: parse(row.numerator, vars.len())?,
            denominator: parse(row.denominator, vars.len())?,
        };
        if f.denominator.is_empty() {
            return Err("zero connection denominator".into());
        }
        entries.push(f);
    }
    Ok((vars, axis_index, entries))
}

/// Prove all axis-pair curvature identities using exact rational functions.
/// Cancelling common polynomial factors as entries are accumulated keeps
/// dense rows with several distinct kinematic denominators tractable.
pub fn check_connection_curvature_exact(
    map: &Value,
    basis: &[&str],
    axes: &[&str],
) -> Result<Value, String> {
    use std::sync::Arc;
    use symbolica::domains::rational::{Q, RationalField};
    use symbolica::domains::rational_polynomial::{
        FromNumeratorAndDenominator, RationalPolynomial,
    };
    use symbolica::poly::{PolyVariable, polynomial::MultivariatePolynomial};
    use symbolica::prelude::{IntegerRing, Z};

    let timer = Instant::now();
    let (variables, directions, entries) = decode(map, basis, axes)?;
    let variables: Arc<Vec<_>> =
        Arc::new((0..variables.len()).map(PolyVariable::Temporary).collect());
    let polynomial = |terms: &Polynomial| -> Result<_, String> {
        let mut p = MultivariatePolynomial::<RationalField, u16>::new(&Q, None, variables.clone());
        for (powers, coefficient) in terms {
            let powers: Vec<_> = powers
                .iter()
                .map(|&v| u16::try_from(v).map_err(|e| e.to_string()))
                .collect::<Result<_, _>>()?;
            p.append_monomial(coefficient.clone(), &powers);
        }
        Ok(p)
    };
    let functions = entries
        .iter()
        .map(|f| {
            Ok(RationalPolynomial::<IntegerRing, u16>::from_num_den(
                polynomial(&f.numerator)?,
                polynomial(&f.denominator)?,
                &Z,
                true,
            ))
        })
        .collect::<Result<Vec<_>, String>>()?;
    let n = basis.len();
    let at = |k: usize, r: usize, c: usize| &functions[(k * n + r) * n + c];
    let mut checked = 0;
    for i in 0..axes.len() {
        for j in i + 1..axes.len() {
            for row in 0..n {
                for col in 0..n {
                    let mut residue = at(j, row, col).derivative(directions[i])
                        - at(i, row, col).derivative(directions[j]);
                    for k in 0..n {
                        for (left, right, sign) in [(j, i, 1), (i, j, -1)] {
                            let a = at(left, row, k);
                            let b = at(right, k, col);
                            if !a.is_zero() && !b.is_zero() {
                                let term = a * b;
                                residue = if sign == 1 {
                                    &residue + &term
                                } else {
                                    residue - term
                                };
                            }
                        }
                    }
                    if !residue.is_zero() {
                        return Err(format!(
                            "nonzero exact curvature for {},{} at {row},{col}",
                            axes[i], axes[j]
                        ));
                    }
                    checked += 1;
                }
            }
        }
    }
    Ok(
        json!({"method":"native Rust formal derivatives and commutators in the exact multivariate rational-function field over Q",
        "axes":axes,"basis":basis,"entries_proved_zero":checked,"ibp_probes":0,"wall_seconds":timer.elapsed().as_secs_f64()}),
    )
}

/// Test each pair of connection directions at fresh primes, with formal
/// derivatives of the exported polynomials and exact field arithmetic.
pub fn check_connection_curvature_modular(
    map: &Value,
    basis: &[&str],
    axes: &[&str],
) -> Result<Value, String> {
    use super::polynomial::evaluate;
    use super::sampling::{random_points, to_elements};
    use rustred::algebra::reconstruct::reconstruction_primes;
    use symbolica::domains::RingOps;
    use symbolica::domains::finite_field::Zp64;
    use symbolica::prelude::Ring;
    let start = Instant::now();
    let (vars, ax, entries) = decode(map, basis, axes)?;
    let partials: Vec<_> = entries
        .iter()
        .map(|f| {
            ax.iter()
                .map(|&a| (derivative(&f.numerator, a), derivative(&f.denominator, a)))
                .collect::<Vec<_>>()
        })
        .collect();
    let mut logs = Vec::new();
    let n = basis.len();
    let idx = |a: usize, r: usize, c: usize| (a * n + r) * n + c;
    for (i, &p) in reconstruction_primes(50)[48..].iter().enumerate() {
        let field = Zp64::new(p);
        let mut used = 0;
        let mut attempted = 0;
        for raw in random_points(vars.len(), 32, p, 0x33a29f0cd + i as u64) {
            attempted += 1;
            let pt = to_elements(&field, &raw);
            let mut images = Vec::new();
            let mut derivatives = Vec::new();
            for (entry, partial) in entries.iter().zip(&partials) {
                let Some(d) =
                    evaluate(&entry.denominator, &field, &pt).and_then(|v| field.try_inv(&v))
                else {
                    break;
                };
                let Some(value) =
                    evaluate(&entry.numerator, &field, &pt).map(|v| field.mul(&v, &d))
                else {
                    break;
                };
                let grad = partial
                    .iter()
                    .map(|(dn, dd)| {
                        Some(field.mul(
                            &d,
                            &field.sub(
                                &evaluate(dn, &field, &pt)?,
                                &field.mul(&value, &evaluate(dd, &field, &pt)?),
                            ),
                        ))
                    })
                    .collect::<Option<Vec<_>>>();
                let Some(grad) = grad else {
                    break;
                };
                images.push(value);
                derivatives.push(grad);
            }
            if images.len() != entries.len() {
                continue;
            }
            for a in 0..axes.len() {
                for b in a + 1..axes.len() {
                    for r in 0..n {
                        for c in 0..n {
                            let mut value = field
                                .sub(&derivatives[idx(b, r, c)][a], &derivatives[idx(a, r, c)][b]);
                            for k in 0..n {
                                field.add_mul_assign(
                                    &mut value,
                                    &images[idx(b, r, k)],
                                    &images[idx(a, k, c)],
                                );
                                field.sub_mul_assign(
                                    &mut value,
                                    &images[idx(a, r, k)],
                                    &images[idx(b, k, c)],
                                );
                            }
                            if !field.is_zero(&value) {
                                return Err(format!(
                                    "nonzero modular curvature for axes {:?}, entry ({r},{c}), p={p}, coordinates={raw:?}",
                                    [axes[a], axes[b]]
                                ));
                            }
                        }
                    }
                }
            }
            used += 1;
            if used == 8 {
                break;
            }
        }
        if used != 8 {
            return Err("too many poles in curvature check".into());
        }
        logs.push(json!({"prime":p,"attempted":attempted,"verified":used}));
    }
    Ok(
        json!({"method":"formal derivatives of exported coefficient maps, exact arithmetic at independent finite-field points",
        "axes":axes,"basis":basis,"curvature_entries_per_point":n*n*axes.len()*(axes.len()-1)/2,"prime_runs":logs,"ibp_probes":0,"wall_seconds":start.elapsed().as_secs_f64()}),
    )
}
