//! Integrals with the numerators of a transported system, written with those of the chart.
//!
//! The last three lines of a family are no propagators: they only name scalar products for
//! numerators. In one family (`Md553a7978f`) the system that was transported has other ones
//! than the charts. An integral with a power of such a line is then not the chart's integral
//! with the same powers. Each of them is written in the lines of the chart, reduced to the
//! masters `M` of the chart, `W = A M`, and the equations are solved for the masters.
use crate::coefficients::COEFFICIENT_BITS;
use crate::common::{WORKING_BITS, modulus};
use crate::equations::{Family, Index, lanes, point, sector};
use crate::error::{Error, Result};
use crate::integrals::{ChartIntegrals, MISSING};
use crate::kinematics::Event;
use rug::{Complex, Float, Rational};
use rustflow::linear_source::{SystemSource, Word};
use std::collections::{BTreeMap, BTreeSet, HashMap};

/// Massive or not, and the momentum in `k, l, p1, p2, t, tbar`.
type Line = (bool, [i64; 6]);

/// Lines that are propagators.
const PROPAGATORS: usize = 8;

pub(crate) struct Rewriting {
    /// Of the coefficients of the chart.
    equations: Family,
    /// Masters with a power of a numerator.
    others: Vec<usize>,
    /// Lines of each way, written with the momenta of the event.
    ways: Vec<Vec<Line>>,
    record: SystemSource,
    unknowns: HashMap<Index, u32>,
}

/// A line as `factors . (products of the loop momenta) + constant`.
fn split(line: &Line, twice: &[[Rational; 4]; 4]) -> ([Rational; 11], Rational) {
    let c = &line.1;
    let mut factors = vec![c[0] * c[0], 2 * c[0] * c[1], c[1] * c[1]];
    factors.extend((0..2).flat_map(|a| (0..4).map(move |j| 2 * c[a] * c[2 + j])));
    let mut constant = Rational::new();
    for a in 0..4 {
        for b in 0..4 {
            constant += Rational::from(&twice[a][b] * (c[2 + a] * c[2 + b]));
        }
    }
    (std::array::from_fn(|i| Rational::from(factors[i])), constant / 2u32 - line.0 as u32)
}

/// Twice the products of `p1, p2, t, tbar`.
fn twice(event: &Event) -> [[Rational; 4]; 4] {
    let g = event.products();
    let place = [[None, Some(0), Some(1), Some(2)], [Some(0), None, Some(3), Some(4)], [Some(1), Some(3), None, Some(5)], [Some(2), Some(4), Some(5), None]];
    std::array::from_fn(|a| {
        std::array::from_fn(|b| match place[a][b] {
            Some(i) => g[i].clone(),
            None => Rational::from(if a < 2 { 0 } else { 2 }),
        })
    })
}

/// `line` as a sum over `lines` with factors, and a constant.
fn in_lines(line: &Line, lines: &[Line], twice: &[[Rational; 4]; 4]) -> Result<([Rational; 11], Rational)> {
    let parts = lines.iter().map(|l| split(l, twice)).collect::<Vec<_>>();
    let (wanted, mut constant) = split(line, twice);
    // factors . F = wanted
    let mut m: Vec<Vec<Rational>> =
        (0..11).map(|u| parts.iter().map(|p| p.0[u].clone()).chain([wanted[u].clone()]).collect()).collect();
    for c in 0..11 {
        let pivot = (c..11).find(|&r| m[r][c] != 0).ok_or_else(|| Error::Data("the lines of a chart are incomplete".into()))?;
        m.swap(c, pivot);
        let factor = m[c][c].clone().recip();
        for x in &mut m[c] {
            *x *= &factor;
        }
        let row = m[c].clone();
        for (r, other) in m.iter_mut().enumerate() {
            if r != c && other[c] != 0 {
                let factor = other[c].clone();
                for (x, y) in other.iter_mut().zip(&row) {
                    *x -= Rational::from(&factor * y);
                }
            }
        }
    }
    let factors: [Rational; 11] = std::array::from_fn(|i| m[i][11].clone());
    for (f, p) in factors.iter().zip(&parts) {
        constant -= Rational::from(f * &p.1);
    }
    Ok((factors, constant))
}

/// An integral with the lines `way` as a sum of integrals with the lines `chart`.
fn expand(index: &Index, way: &[Line], chart: &[Line], twice: &[[Rational; 4]; 4]) -> Result<BTreeMap<Index, Rational>> {
    if way[..PROPAGATORS] != chart[..PROPAGATORS] {
        return Err(Error::Data("a chart and its system have other propagators".into()));
    }
    let mut start = *index;
    start[PROPAGATORS..].fill(0);
    let mut sum = BTreeMap::from([(start, Rational::from(1))]);
    for line in PROPAGATORS..11 {
        if index[line] > 0 {
            return Err(Error::Data("a numerator stands in a denominator".into()));
        }
        let (factors, constant) = in_lines(&way[line], chart, twice)?;
        for _ in 0..-index[line] {
            let mut next: BTreeMap<Index, Rational> = BTreeMap::new();
            for (n, x) in &sum {
                *next.entry(*n).or_default() += Rational::from(x * &constant);
                for (i, factor) in factors.iter().enumerate().filter(|f| *f.1 != 0) {
                    let mut lower = *n;
                    lower[i] -= 1;
                    *next.entry(lower).or_default() += Rational::from(x * factor);
                }
            }
            sum = next;
        }
    }
    sum.retain(|_, x| *x != 0);
    Ok(sum)
}

/// The inverse of a small matrix.
fn inverse(mut m: Vec<Vec<Float>>) -> Result<Vec<Vec<Float>>> {
    let n = m.len();
    for (i, row) in m.iter_mut().enumerate() {
        row.extend((0..n).map(|j| Float::with_val(WORKING_BITS, (i == j) as u32)));
    }
    for c in 0..n {
        let pivot = (c..n).max_by(|&a, &b| m[a][c].cmp_abs(&m[b][c]).unwrap_or(std::cmp::Ordering::Equal)).unwrap_or(c);
        m.swap(c, pivot);
        if m[c][c].is_zero() {
            return Err(Error::Data("the integrals with other numerators do not determine the masters".into()));
        }
        let factor = Float::with_val(WORKING_BITS, m[c][c].recip_ref());
        for x in &mut m[c] {
            *x *= &factor;
        }
        let row = m[c].clone();
        for (r, other) in m.iter_mut().enumerate() {
            if r != c && !other[c].is_zero() {
                let factor = other[c].clone();
                for (x, y) in other.iter_mut().zip(&row) {
                    *x -= Float::with_val(WORKING_BITS, &factor * y);
                }
            }
        }
    }
    Ok(m.into_iter().map(|row| row[n..].to_vec()).collect())
}

impl Rewriting {
    /// All integrals that the rewriting meets, listed at a sample event.
    pub fn integrals(equations: &Family, others: &[usize], ways: &[Vec<Line>], sample: &Event) -> Result<BTreeSet<Index>> {
        let twice = twice(sample);
        let mut all = BTreeSet::new();
        for way in ways {
            for &k in others {
                all.extend(expand(&equations.masters[k], way, &equations.lines, &twice)?.into_keys());
            }
        }
        Ok(all)
    }

    pub fn new(equations: Family, others: Vec<usize>, ways: Vec<Vec<Line>>, record: SystemSource, unknowns: HashMap<Index, u32>) -> Result<Self> {
        if others.iter().any(|k| *k >= equations.masters.len()) {
            return Err(Error::Data("a master with other numerators is not in the chart".into()));
        }
        Ok(Self { equations, others, ways, record, unknowns })
    }

    /// Replaces the integrals of the ways in `out` by the masters of the chart, for the values
    /// of `eps` that start at the place `first`. `from` is the way of every master, `None` if
    /// the data do not have it. Every master gets its own error.
    pub fn apply(&self, event: &Event, eps: &[Rational], from: &[Option<usize>], first: usize, out: &mut ChartIntegrals) -> Result<()> {
        let twice = twice(event);
        let masters = &self.equations.masters;
        let known: Vec<(usize, usize)> = self.others.iter().filter_map(|&k| Some((k, from[k]?))).collect();
        let mut words = vec![];
        for &(k, way) in &known {
            let mut word = vec![];
            for (index, x) in expand(&masters[k], &self.ways[way], &self.equations.lines, &twice)? {
                if self.equations.sectors.contains(&sector(&index)) {
                    let unknown = self.unknowns.get(&index).copied();
                    let unknown = unknown.ok_or_else(|| Error::Data(format!("integral {index:?} was not recorded for the rewriting")))?;
                    word.push((unknown, vec![x; eps.len()]));
                }
            }
            words.push(Word(word));
        }
        let rows = self.record.reduce_words(&point(&event.invariants), &lanes(eps), &words, COEFFICIENT_BITS)?;
        let rows = rows.into_iter().map(|row| Ok(row?.values)).collect::<Result<Vec<_>>>()?;
        let numbers: HashMap<u32, usize> = masters.iter().enumerate().filter_map(|(i, m)| Some((*self.unknowns.get(m)?, i))).collect();
        let places = self.record.functions().iter().map(|f| {
            numbers.get(f).copied().ok_or_else(|| Error::Data("a function of the rewriting is no master".into()))
        });
        let places = places.collect::<Result<Vec<usize>>>()?;
        let rounding = 2f64.powi(2 - COEFFICIENT_BITS as i32);
        let order: HashMap<usize, usize> = known.iter().enumerate().map(|(i, (k, _))| (*k, i)).collect();
        for &k in self.others.iter().filter(|k| from[**k].is_none()) {
            out.errors[k][first..first + eps.len()].fill(MISSING);
        }
        for lane in 0..eps.len() {
            let at = first + lane;
            let mut square = vec![vec![Float::new(WORKING_BITS); known.len()]; known.len()];
            let mut right = vec![];
            for (i, &(k, _)) in known.iter().enumerate() {
                // W - A M over the masters that are the same in both.
                let (mut value, mut error) = (out.values[k][at].clone(), out.errors[k][at]);
                for (function, &m) in places.iter().enumerate() {
                    let a = &rows[i][function][lane];
                    if a.is_zero() {
                        continue;
                    }
                    if let Some(&j) = order.get(&m) {
                        square[i][j] = Float::with_val(WORKING_BITS, a);
                        error += a.to_f64().abs() * rounding * modulus(&out.values[m][at]);
                    } else {
                        value -= Complex::with_val(WORKING_BITS, &out.values[m][at] * a);
                        error += a.to_f64().abs() * (out.errors[m][at] + rounding * modulus(&out.values[m][at]));
                    }
                }
                right.push((value, error));
            }
            let inverse = inverse(square)?;
            for (row, &(k, _)) in inverse.iter().zip(&known) {
                let (mut value, mut error) = (Complex::new(WORKING_BITS), 0.0);
                for (a, (w, e)) in row.iter().zip(&right) {
                    value += Complex::with_val(WORKING_BITS, w * a);
                    error += a.to_f64().abs() * e;
                }
                out.values[k][at] = value;
                out.errors[k][at] = error;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lines() -> Vec<Line> {
        // k^2, (k+p1)^2, (k-t)^2-1, l^2, (l+p2)^2, (k-l)^2-1, (l-tbar)^2-1, (k+p1+p2)^2,
        // then three numerators
        let c = [
            (false, [1, 0, 0, 0, 0, 0]), (false, [1, 0, 1, 0, 0, 0]), (true, [1, 0, 0, 0, -1, 0]), (false, [0, 1, 0, 0, 0, 0]),
            (false, [0, 1, 0, 1, 0, 0]), (true, [1, -1, 0, 0, 0, 0]), (true, [0, 1, 0, 0, 0, -1]), (false, [1, 0, 1, 1, 0, 0]),
            (false, [1, 0, 0, 0, 0, 1]), (false, [0, 1, 1, 0, 0, 0]), (false, [0, 1, 0, 0, 1, 0]),
        ];
        c.to_vec()
    }

    fn event() -> Event {
        let q = |a: i32, b: i32| Rational::from((a, b));
        Event::new([q(12, 1), q(-147, 50), q(-19, 5), q(-399, 100), q(-73, 25)], Rational::from(1)).unwrap()
    }

    /// Value of a line for loop products that are chosen at random.
    fn value(line: &Line, products: &[Rational; 11], twice: &[[Rational; 4]; 4]) -> Rational {
        let (factors, constant) = split(line, twice);
        factors.iter().zip(products).fold(constant, |s, (f, x)| s + Rational::from(f * x))
    }

    #[test]
    fn a_numerator_in_other_lines_has_the_same_value() {
        let (chart, twice) = (lines(), twice(&event()));
        let mut way = lines();
        way[8] = (false, [1, 1, 0, 1, 0, 0]);
        way[9] = (true, [0, 1, 0, 0, 1, 1]);
        way[10] = (false, [1, 0, 0, 0, 1, -2]);
        let products: [Rational; 11] = std::array::from_fn(|i| Rational::from((7 * i as i32 * i as i32 - 30 * i as i32 + 11, 13 + i as i32)));
        let power = |lines: &[Line], n: &Index| {
            lines.iter().zip(n).fold(Rational::from(1), |mut s, (l, p)| {
                let x = value(l, &products, &twice);
                for _ in 0..p.abs() {
                    if *p < 0 { s *= &x } else { s /= &x }
                }
                s
            })
        };
        for n in [[1, 0, 2, 1, 0, 1, 1, 0, -1, 0, 0], [1, 1, 1, 1, 0, 1, 0, 0, -2, -1, 0], [0, 1, 1, 1, 1, 1, 0, 0, 0, 0, -3]] {
            let sum = expand(&n, &way, &chart, &twice).unwrap();
            let sum = sum.iter().fold(Rational::new(), |s, (m, x)| s + Rational::from(x * power(&chart, m)));
            assert_eq!(sum, power(&way, &n));
            let same = expand(&n, &chart, &chart, &twice).unwrap();
            assert_eq!(same, BTreeMap::from([(n, Rational::from(1))]));
        }
    }

    #[test]
    fn an_inverse_is_one() {
        let m = [[0, 2, 1], [3, 1, -4], [5, 0, 2]].map(|r| r.map(|x| Float::with_val(WORKING_BITS, x)).to_vec()).to_vec();
        let n = inverse(m.clone()).unwrap();
        for i in 0..3 {
            for j in 0..3 {
                let sum = (0..3).map(|k| Float::with_val(WORKING_BITS, &m[i][k] * &n[k][j])).fold(Float::new(WORKING_BITS), |a, b| a + b);
                assert!((sum - (i == j) as u32).to_f64().abs() < 1e-100);
            }
        }
    }
}
