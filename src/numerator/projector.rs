use super::add_weight;
use crate::families::{Family, Interval, square};
use feynkit_graph::symbols;
use spenso::network::library::symbolic::ETS;
use std::collections::BTreeMap;
use symbolica::{
    atom::{Atom, AtomCore},
    prelude::Rational,
};

/// The independent monomials of a one-loop scalar numerator in four external
/// directions. The coordinate order is given by `ProjectionFrame::coordinates`.
pub type ScalarPolynomial = BTreeMap<[u8; 5], Atom>;

#[derive(Debug, Copy, Clone, Eq, PartialEq)]
pub enum Coordinate {
    /// (K + shift)^2 - mass^2 from this slot of the physical family.
    Propagator(usize),
    /// 0 denotes K²; 1 through 4 denote 2K·p1,...,2K·ptbar.
    Isp(usize),
}

impl Coordinate {
    fn coefficients(self, family: &Family) -> ([i16; 5], Interval) {
        match self {
            Self::Propagator(i) => family.propagators[i].coefficients(),
            Self::Isp(i) => (std::array::from_fn(|j| i16::from(i == j)), [0; 7]),
        }
    }
}

fn constant(x: Atom) -> ScalarPolynomial {
    BTreeMap::from([([0; 5], x)])
}

fn constant_or_coordinate(i: usize) -> [u8; 5] {
    let mut key = [0; 5];
    key[i] = 1;
    key
}

fn scaled_add(dest: &mut ScalarPolynomial, source: &ScalarPolynomial, coefficient: &Atom) {
    if !coefficient.is_zero() {
        for (k, v) in source {
            add_weight(dest, *k, coefficient * v);
        }
    }
}

fn product(a: &ScalarPolynomial, b: &ScalarPolynomial) -> ScalarPolynomial {
    let mut out = ScalarPolynomial::new();
    for (i, x) in a {
        for (j, y) in b {
            add_weight(&mut out, std::array::from_fn(|k| i[k] + j[k]), x * y);
        }
    }
    out.retain(|_, x| !x.is_zero());
    out
}

/// Pivot only on exact Symbolica scalars. For a singular selection this
/// also returns its rank, so redundant physical propagators retain their
/// denominator powers without pretending to be independent coordinates.
fn row_reduce(rows: &mut [Vec<Atom>], columns: usize) -> usize {
    let mut r = 0;
    for col in 0..columns {
        let Some(pivot) = (r..rows.len()).find(|&i| !rows[i][col].is_zero()) else {
            continue;
        };
        rows.swap(r, pivot);
        let scale = rows[r][col].clone();
        for x in &mut rows[r] {
            *x = &*x / &scale;
        }
        let reference = rows[r].clone();
        for (i, row) in rows.iter_mut().enumerate() {
            if i == r || row[col].is_zero() {
                continue;
            }
            let c = row[col].clone();
            for (x, p) in row.iter_mut().zip(&reference) {
                *x -= &c * p;
            }
        }
        r += 1;
        if r == rows.len() {
            break;
        }
    }
    r
}

fn inverse(rows: &[Vec<Atom>]) -> Result<Vec<Vec<Atom>>, String> {
    let n = rows.len();
    let mut block: Vec<_> = rows
        .iter()
        .enumerate()
        .map(|(i, row)| {
            let mut augmented = row.clone();
            augmented.extend((0..n).map(|j| Atom::num(i64::from(i == j))));
            augmented
        })
        .collect();
    if row_reduce(&mut block, n) != n {
        return Err("singular momentum Gram matrix".into());
    }
    Ok(block.into_iter().map(|row| row[n..].to_vec()).collect())
}

fn linear(interval: Interval, values: &[Atom; 7]) -> Atom {
    Atom::add_many(
        interval
            .into_iter()
            .zip(values)
            .filter_map(|(c, val)| (c != 0).then(|| Atom::num(i64::from(c)) * val)),
    )
}

// R has rows r_a in the external basis. P_parallel = p_i A_ij p_j,
// A=R^T (R G R^T)^{-1} R. A massless exceptional subspace can be
// included in the full four-dimensional span with an invertible Gram matrix.
fn projection_matrix(
    family: &Family,
    gram: &[Vec<Atom>],
    minimal: bool,
) -> Result<(usize, Vec<Vec<Atom>>), String> {
    if !minimal {
        return Ok((4, inverse(gram)?));
    }
    let mut spans = Vec::new();
    for p in &family.propagators {
        let row: Vec<_> = p.shift.iter().map(|n| Atom::num(i64::from(*n))).collect();
        let mut check = spans.clone();
        check.push(row.clone());
        if row_reduce(&mut check, 4) > spans.len() {
            spans.push(row);
        }
    }
    let small: Vec<Vec<Atom>> = spans
        .iter()
        .map(|a| {
            spans
                .iter()
                .map(|b| {
                    Atom::add_many(
                        (0..4).flat_map(|i| (0..4).map(move |j| &a[i] * &gram[i][j] * &b[j])),
                    )
                })
                .collect()
        })
        .collect();
    let Ok(inv) = inverse(&small) else {
        return Ok((4, inverse(gram)?));
    };
    let mut out = vec![vec![Atom::new(); 4]; 4];
    for (a, r) in spans.iter().enumerate() {
        for (b, s) in spans.iter().enumerate() {
            for i in 0..4 {
                for j in 0..4 {
                    out[i][j] += &r[i] * &inv[a][b] * &s[j];
                }
            }
        }
    }
    Ok((spans.len(), out))
}

/// Rational on-shell invariants avoid numerical matrix inversion. Incoming
/// momenta have positive energy; pH=p1+p2-pt-ptbar. Singular external Gram
/// points require a different independent external basis.
pub struct ProjectionFrame {
    pub family: Family,
    pub coordinates: [Coordinate; 5],
    pub(crate) coordinate_slots: [usize; 5],
    invariants: [Atom; 7],
    slots: usize,
    external_rank: usize,
    inverse_gram: Vec<Vec<Atom>>,
    longitudinal: Vec<ScalarPolynomial>,
    transverse_square: ScalarPolynomial,
}

impl ProjectionFrame {
    /// Project transverse to all four physical vectors, exhibiting -mu²
    /// explicitly. Values are (mt²,mH²,s12,t13,t14,t23,t24).
    pub fn new(family: &Family, invariants: [Atom; 7]) -> Result<Self, String> {
        Self::build(family, invariants, false)
    }

    /// Angular-integrate every direction invisible to the physical
    /// denominators. Nondegenerate bubbles then use only their own external
    /// vector, boxes at most three. For a null Gram subspace, fall back
    /// to the full external span so lightlike shifts are retained.
    pub fn for_integrals(family: &Family, invariants: [Atom; 7]) -> Result<Self, String> {
        Self::build(family, invariants, true)
    }

    /// Independent loop scalar coordinates, their signed-target slots, and the
    /// full target width. The row rank depends only on integer momentum shifts.
    pub fn coordinate_layout(
        family: &Family,
    ) -> Result<([Coordinate; 5], [usize; 5], usize), String> {
        let mut rows = Vec::new();
        let mut coordinates = Vec::new();
        let mut coordinate_slots = Vec::new();
        let mut slots = family.propagators.len();
        let candidates = (0..slots)
            .map(Coordinate::Propagator)
            .chain((0..5).map(Coordinate::Isp));
        for key in candidates {
            let row: Vec<_> = key
                .coefficients(family)
                .0
                .into_iter()
                .map(|v| Atom::num(i64::from(v)))
                .collect();
            let mut check = rows.clone();
            check.push(row.clone());
            if row_reduce(&mut check, 5) <= rows.len() {
                continue;
            }
            coordinate_slots.push(match key {
                Coordinate::Propagator(i) => i,
                Coordinate::Isp(_) => {
                    let next = slots;
                    slots += 1;
                    next
                }
            });
            coordinates.push(key);
            rows.push(row);
            if rows.len() == 5 {
                break;
            }
        }
        Ok((
            coordinates
                .try_into()
                .map_err(|_| "incomplete scalar basis")?,
            coordinate_slots
                .try_into()
                .map_err(|_| "incomplete scalar slot map")?,
            slots,
        ))
    }

    fn build(family: &Family, invariants: [Atom; 7], minimal: bool) -> Result<Self, String> {
        if invariants
            .iter()
            .any(|x| Rational::try_from(x.as_view()).is_err())
        {
            return Err("the projection frame takes rational kinematic samples".into());
        }
        let basis: Vec<[i16; 4]> = (0..4)
            .map(|i| std::array::from_fn(|j| i16::from(i == j)))
            .collect();
        let gram: Vec<Vec<Atom>> = basis
            .iter()
            .map(|a| {
                basis
                    .iter()
                    .map(|b| {
                        let ab = std::array::from_fn(|i| a[i] + b[i]);
                        (linear(square(ab), &invariants)
                            - linear(square(*a), &invariants)
                            - linear(square(*b), &invariants))
                            / 2
                    })
                    .collect()
            })
            .collect();
        let (external_rank, inverse_gram) = projection_matrix(family, &gram, minimal)?;
        let (coordinates, coordinate_slots, slots) = Self::coordinate_layout(family)?;
        let (rows, offsets): (Vec<Vec<Atom>>, Vec<Atom>) = coordinates
            .iter()
            .map(|key| {
                let (row, offset) = key.coefficients(family);
                (
                    row.into_iter().map(|v| Atom::num(i64::from(v))).collect(),
                    linear(offset, &invariants),
                )
            })
            .unzip();
        let inv = inverse(&rows)?;
        let canonical: Vec<ScalarPolynomial> = inv
            .iter()
            .map(|row| {
                let mut out = constant(-Atom::add_many(
                    row.iter().zip(&offsets).map(|(x, b)| x * b),
                ));
                for (i, c) in row.iter().enumerate().filter(|(_, c)| !c.is_zero()) {
                    out.insert(constant_or_coordinate(i), c.clone());
                }
                out.retain(|_, x| !x.is_zero());
                out
            })
            .collect();
        let longitudinal: Vec<_> = inverse_gram
            .iter()
            .map(|row| {
                let mut out = ScalarPolynomial::new();
                for (j, value) in row.iter().enumerate() {
                    scaled_add(&mut out, &canonical[1 + j], &(value / 2));
                }
                out.retain(|_, x| !x.is_zero());
                out
            })
            .collect();
        let mut transverse_square = canonical[0].clone();
        for (j, coeff) in longitudinal.iter().enumerate() {
            scaled_add(
                &mut transverse_square,
                &product(coeff, &canonical[1 + j]),
                &(-Atom::one() / 2),
            );
        }
        transverse_square.retain(|_, x| !x.is_zero());
        Ok(Self {
            family: family.clone(),
            coordinates,
            coordinate_slots,
            invariants,
            slots,
            external_rank,
            inverse_gram,
            longitudinal,
            transverse_square,
        })
    }

    pub fn slots(&self) -> usize {
        self.slots
    }

    pub fn external_rank(&self) -> usize {
        self.external_rank
    }

    pub fn interval(&self, interval: Interval) -> Atom {
        linear(interval, &self.invariants)
    }

    /// K_perp² = K_D² - K_parallel²; in the four-vector frame this equals -mu².
    pub fn transverse_square(&self) -> &ScalarPolynomial {
        &self.transverse_square
    }

    fn longitudinal_component(&self, slot: &Atom) -> ScalarPolynomial {
        let mut out = ScalarPolynomial::new();
        for (i, coefficient) in self.longitudinal.iter().enumerate() {
            scaled_add(
                &mut out,
                coefficient,
                &symbols::external_momentum().call((i, slot)),
            );
        }
        out
    }

    fn transverse_metric(&self, left: &Atom, right: &Atom) -> Atom {
        let parallel = Atom::add_many(self.inverse_gram.iter().enumerate().flat_map(|(i, row)| {
            row.iter()
                .enumerate()
                .filter(|(_, v)| !v.is_zero())
                .map(move |(j, c)| {
                    c * symbols::external_momentum().call((i, left))
                        * symbols::external_momentum().call((j, right))
                })
        }));
        ETS.metric.call((left, right)) - parallel
    }

    /// Angular average at fixed K² and K·p. Each paired transverse direction
    /// gives g_perp*K_perp², with normalization n(n+2)..., n=D-external_rank.
    /// Odd transverse tensors vanish. Even ones still carry their full trace.
    pub fn project(&self, components: &BTreeMap<Vec<Atom>, Atom>) -> ScalarPolynomial {
        let mut cache = BTreeMap::new();
        let mut result = ScalarPolynomial::new();
        for (slots, coefficient) in components {
            let moment = self.moment(slots, 0, &mut cache);
            scaled_add(&mut result, &moment, coefficient);
        }
        result.retain(|_, x| !x.is_zero());
        result
    }

    fn moment(
        &self,
        slots: &[Atom],
        pairs: usize,
        cache: &mut BTreeMap<(Vec<Atom>, usize), ScalarPolynomial>,
    ) -> ScalarPolynomial {
        let Some((first, rest)) = slots.split_first() else {
            return constant(Atom::one());
        };
        let key = (slots.to_vec(), pairs);
        if let Some(value) = cache.get(&key) {
            return value.clone();
        }
        let mut out = product(
            &self.longitudinal_component(first),
            &self.moment(rest, pairs, cache),
        );
        let mut traces = ScalarPolynomial::new();
        for (j, other) in rest.iter().enumerate() {
            let mut left = rest.to_vec();
            let _ = left.remove(j);
            let trace = self.moment(&left, pairs + 1, cache);
            scaled_add(&mut traces, &trace, &self.transverse_metric(first, other));
        }
        if !traces.is_empty() {
            let dimension =
                Atom::var(symbols::dimension()) + (2 * pairs) as i64 - self.external_rank as i64;
            scaled_add(
                &mut out,
                &product(&traces, &self.transverse_square),
                &(Atom::one() / dimension),
            );
        }
        out.retain(|_, x| !x.is_zero());
        cache.insert(key, out.clone());
        out
    }
}
