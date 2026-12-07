//! Sparse monomials shared by the line tests, fitting and export.

use rustred::algebra::reconstruct::{Zp, poly, rational_image};
use serde_json::{Value, json};
use std::collections::BTreeMap;
use symbolica::domains::RingOps;
use symbolica::domains::finite_field::Zp64;
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;
use symbolica::prelude::Ring;

pub(super) type Powers = Vec<usize>;
pub(super) type Polynomial = BTreeMap<Powers, Rational>;

/// Candidate kinematic or dimension factor, supplied independently of the IBP values.
/// Positive multiplicities in the final denominator are inferred from the numerical slices.
#[derive(Clone)]
pub struct Factor {
    pub name: String,
    pub(super) polynomial: Polynomial,
}

impl Factor {
    pub fn new(name: &str, terms: impl IntoIterator<Item = (i64, Vec<usize>)>) -> Self {
        let mut polynomial = Polynomial::new();
        for (coefficient, powers) in terms {
            add_term(
                &mut polynomial,
                powers,
                Rational::from(Integer::from(coefficient)),
            );
        }
        polynomial.retain(|_, c| !c.is_zero());
        Self {
            name: name.to_owned(),
            polynomial,
        }
    }

    /// Factor a kinematic determinant before any probes. A coefficient can
    /// contain only one of its irreducible factors. Multiplicities are learned
    /// later, from the sampled denominator.
    pub fn irreducibles(self) -> Result<Vec<Self>, String> {
        use std::sync::Arc;
        use symbolica::poly::{
            PolyVariable, factor::Factorize, polynomial::MultivariatePolynomial,
        };
        use symbolica::prelude::{IntegerRing, Z};
        if !self.polynomial.keys().any(|v| v.iter().any(|p| *p > 0)) {
            return Ok(Vec::new());
        }
        let dims = self
            .polynomial
            .keys()
            .next()
            .ok_or("zero kinematic determinant")?
            .len();
        let names = Arc::new((0..dims).map(PolyVariable::Temporary).collect());
        let mut original = MultivariatePolynomial::<IntegerRing, u16>::new(&Z, None, names);
        for (powers, coeff) in &self.polynomial {
            if !coeff.denominator().is_one() {
                return Err("determinant entries must have integer coefficients".into());
            }
            let exps: Vec<u16> = powers
                .iter()
                .map(|&d| u16::try_from(d).map_err(|e| e.to_string()))
                .collect::<Result<_, _>>()?;
            original.append_monomial(coeff.numerator(), &exps);
        }
        let mut check = original.one();
        let mut factors = Vec::new();
        for (part, exponent) in original.factor() {
            check = check * &part.pow(exponent);
            if part.is_constant() {
                continue;
            }
            let terms: Polynomial = (&part)
                .into_iter()
                .map(|m| {
                    (
                        m.exponents.iter().copied().map(usize::from).collect(),
                        Rational::from(m.coefficient.clone()),
                    )
                })
                .collect();
            factors.push(terms);
        }
        if check != original {
            return Err(format!(
                "factorization of {} did not multiply back",
                self.name
            ));
        }
        factors.sort();
        let n = factors.len();
        Ok(factors
            .into_iter()
            .enumerate()
            .map(|(i, polynomial)| Self {
                name: if n == 1 {
                    self.name.clone()
                } else {
                    format!("{}_factor_{}", self.name, i + 1)
                },
                polynomial,
            })
            .collect())
    }

    /// Merge associates such as two subsectors carrying the same threshold.
    pub fn deduplicate(factors: Vec<Self>) -> Vec<Self> {
        let mut seen = std::collections::BTreeSet::new();
        let mut result = Vec::new();
        for mut factor in factors {
            let Some(first) = factor.polynomial.values().next().cloned() else {
                continue;
            };
            for c in factor.polynomial.values_mut() {
                *c = &*c / &first;
            }
            if seen.insert(factor.polynomial.clone()) {
                result.push(factor);
            }
        }
        result
    }

    /// Form a candidate from a determinant of kinematic polynomials. This
    /// uses only the propagator masses and external scalar products.
    pub fn determinant(
        name: &str,
        variables: usize,
        entries: &[Vec<Factor>],
    ) -> Result<Self, String> {
        if entries.is_empty()
            || entries.iter().any(|r| {
                r.len() != entries.len()
                    || r.iter()
                        .any(|f| f.polynomial.keys().any(|p| p.len() != variables))
            })
        {
            return Err("invalid kinematic matrix".into());
        }
        fn minor(
            entries: &[Vec<Factor>],
            row: usize,
            columns: &[usize],
            vars: usize,
        ) -> Polynomial {
            if columns.is_empty() {
                return one(vars);
            }
            let mut out = Polynomial::new();
            for (j, col) in columns.iter().enumerate() {
                let entry = &entries[row][*col].polynomial;
                if entry.is_empty() {
                    continue;
                }
                let rest: Vec<_> = columns.iter().copied().filter(|c| c != col).collect();
                let term = multiply(entry, &minor(entries, row + 1, &rest, vars));
                for (powers, v) in term {
                    add_term(&mut out, powers, if j % 2 == 0 { v } else { -v });
                }
            }
            out.retain(|_, c| !c.is_zero());
            out
        }
        let columns: Vec<_> = (0..entries.len()).collect();
        Ok(Self {
            name: name.into(),
            polynomial: minor(entries, 0, &columns, variables),
        })
    }
}

fn add_term(out: &mut Polynomial, powers: Powers, coefficient: Rational) {
    let value = out.entry(powers).or_insert_with(Rational::zero);
    *value = &*value + &coefficient;
}

pub(super) fn multiply(a: &Polynomial, b: &Polynomial) -> Polynomial {
    let mut out = Polynomial::new();
    for (i, x) in a {
        for (j, y) in b {
            let powers = i.iter().zip(j).map(|(i, j)| i + j).collect();
            add_term(&mut out, powers, x * y);
        }
    }
    out.retain(|_, v| !v.is_zero());
    out
}

pub(super) fn one(variables: usize) -> Polynomial {
    [(vec![0; variables], Rational::one())].into()
}

pub(super) fn monomial(field: &Zp64, powers: &[usize], point: &[Zp]) -> Zp {
    powers
        .iter()
        .zip(point)
        .filter(|(p, _)| **p > 0)
        .fold(field.one(), |v, (&n, x)| {
            field.mul(&v, &field.pow(x, n as u64))
        })
}

pub(super) fn evaluate(poly: &Polynomial, field: &Zp64, point: &[Zp]) -> Option<Zp> {
    let mut result = field.zero();
    for (powers, coefficient) in poly {
        let c = rational_image(coefficient, field)?;
        field.add_mul_assign(&mut result, &c, &monomial(field, powers, point));
    }
    Some(result)
}

/// Substitute x_i = a_i + b_i t. The candidate is known before probing.
pub(super) fn on_line(
    poly: &Polynomial,
    field: &Zp64,
    offset: &[Zp],
    slope: &[Zp],
) -> Option<Vec<Zp>> {
    let mut result = vec![field.zero()];
    for (powers, c) in poly {
        let mut term = vec![rational_image(c, field)?];
        for ((power, &a), &b) in powers.iter().zip(offset).zip(slope) {
            for _ in 0..*power {
                term = poly::mul(field, &term, &[a, b]);
            }
        }
        result.resize(result.len().max(term.len()), field.zero());
        for (sum, v) in result.iter_mut().zip(term) {
            field.add_assign(sum, &v);
        }
    }
    poly::trim(field, &mut result);
    Some(result)
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Fraction {
    pub numerator: Polynomial,
    pub denominator: Polynomial,
}

impl Fraction {
    /// Fix a single scalar ambiguity after expanding tested denominator factors.
    pub fn normalize(&mut self) -> Result<(), String> {
        self.numerator.retain(|_, c| !c.is_zero());
        self.denominator.retain(|_, c| !c.is_zero());
        let scale = self
            .denominator
            .values()
            .next()
            .ok_or("zero fitted denominator")?
            .clone();
        for c in self
            .numerator
            .values_mut()
            .chain(self.denominator.values_mut())
        {
            *c = &*c / &scale;
        }
        Ok(())
    }

    pub fn image(&self, field: &Zp64, point: &[Zp]) -> Option<Zp> {
        let n = evaluate(&self.numerator, field, point)?;
        let d = evaluate(&self.denominator, field, point)?;
        Some(field.mul(&n, &field.try_inv(&d)?))
    }

    pub fn json(&self, label: &str, variables: usize) -> Value {
        let terms = |poly: &Polynomial| -> Vec<Value> {
            if poly.is_empty() {
                return vec![json!({"powers": vec![0; variables], "coefficient":"0"})];
            }
            poly.iter()
                .map(|(p, c)| json!({"powers":p,"coefficient":c.to_string()}))
                .collect()
        };
        json!({"label":label,"numerator":terms(&self.numerator),"denominator":terms(&self.denominator)})
    }
}

/// Total-degree simplex, in increasing total degree. Refuse an oversized dense fit before allocation.
pub(super) fn monomials(
    variables: usize,
    degree: usize,
    limit: usize,
    bounds: Option<&[usize]>,
) -> Result<Vec<Powers>, String> {
    fn compositions(
        rest: usize,
        pos: usize,
        powers: &mut [usize],
        out: &mut Vec<Powers>,
        limit: usize,
        bounds: &[usize],
    ) -> Result<(), String> {
        if pos + 1 == powers.len() {
            if rest <= bounds[pos] {
                if out.len() >= limit {
                    return Err(format!("degree-bounded monomial count exceeds {limit}"));
                }
                powers[pos] = rest;
                out.push(powers.to_vec());
            }
        } else {
            for k in 0..=rest.min(bounds[pos]) {
                powers[pos] = k;
                compositions(rest - k, pos + 1, powers, out, limit, bounds)?;
            }
        }
        Ok(())
    }
    let default = vec![degree; variables];
    let bounds = bounds.unwrap_or(&default);
    if bounds.len() != variables {
        return Err("wrong number of coordinate degree bounds".into());
    }
    let mut out = Vec::new();
    let mut powers = vec![0; variables];
    for d in 0..=degree {
        compositions(d, 0, &mut powers, &mut out, limit, bounds)?;
    }
    Ok(out)
}
