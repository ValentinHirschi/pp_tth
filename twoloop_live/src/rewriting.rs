//! Integrals with the numerators of a transported system, written with those of the chart.
//!
//! The last three lines of a family are no propagators: they only name scalar products for
//! numerators. In one family (`Md553a7978f`) the system that was transported has other ones
//! than the charts. An integral with a power of such a line is then not the chart's integral
//! with the same powers. Each of them is written in the lines of the chart, reduced to the
//! masters `M` of the chart, `W = A M`, and the equations are solved for the masters. Some of
//! the masters in the list of the chart depend on others and never have a coefficient, so there
//! are more equations than unknowns. Those left over are a test.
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

/// Largest ratio of what an equation leaves over and its error.
const LEFT_OVER: f64 = 10.0;

/// One equation: factors of the unknowns, the right side and its error.
type Equation = (Vec<Float>, Complex, f64);

/// Solves the equations for `unknowns` numbers, each with its error. `None` is an unknown that
/// the equations do not fix. Every unknown is taken from the equation that gives it best; the
/// equations that remain must hold within their errors.
fn solve(mut equations: Vec<Equation>, unknowns: usize) -> Result<Vec<Option<(Complex, f64)>>> {
    let mut row_of = vec![None; unknowns];
    let mut used = vec![false; equations.len()];
    for c in 0..unknowns {
        let quality = |e: &Equation| e.0[c].to_f64().abs() / e.2.max(f64::MIN_POSITIVE);
        let free = (0..equations.len()).filter(|&r| !used[r] && !equations[r].0[c].is_zero());
        let Some(pivot) = free.max_by(|&a, &b| quality(&equations[a]).total_cmp(&quality(&equations[b]))) else {
            continue;
        };
        (used[pivot], row_of[c]) = (true, Some(pivot));
        let (mut row, mut value, mut error) = equations[pivot].clone();
        let factor = Float::with_val(WORKING_BITS, row[c].recip_ref());
        row.iter_mut().for_each(|x| *x *= &factor);
        value *= &factor;
        error *= factor.to_f64().abs();
        row[c] = Float::with_val(WORKING_BITS, 1);
        for (r, other) in equations.iter_mut().enumerate() {
            if r != pivot && !other.0[c].is_zero() {
                let factor = std::mem::replace(&mut other.0[c], Float::new(WORKING_BITS));
                for (x, y) in other.0.iter_mut().zip(&row).skip(c + 1) {
                    *x -= Float::with_val(WORKING_BITS, &factor * y);
                }
                other.1 -= Complex::with_val(WORKING_BITS, &value * &factor);
                other.2 += factor.to_f64().abs() * error;
            }
        }
        equations[pivot] = (row, value, error);
    }
    for (equation, _) in equations.iter().zip(&used).filter(|(_, used)| !**used) {
        let left = modulus(&equation.1);
        if left > LEFT_OVER * equation.2 {
            return Err(Error::Accuracy(format!(
                "integrals with different numerators contradict each other: {left:.1e} with an error of {:.1e}",
                equation.2
            )));
        }
    }
    let fixed = |c: usize| {
        let (row, value, error) = &equations[row_of[c]?];
        let open = (0..unknowns).any(|d| row_of[d].is_none() && !row[d].is_zero());
        (!open).then(|| (value.clone(), *error))
    };
    Ok((0..unknowns).map(fixed).collect())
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
        // Masters that depend on others have no place and never a coefficient.
        let wanted: Vec<usize> = self.others.iter().copied().filter(|k| places.contains(k)).collect();
        let order: HashMap<usize, usize> = wanted.iter().enumerate().map(|(i, k)| (*k, i)).collect();
        for lane in 0..eps.len() {
            let at = first + lane;
            let mut equations = vec![];
            for (i, &(k, _)) in known.iter().enumerate() {
                // W - A M over the masters that are the same in both.
                let mut factors = vec![Float::new(WORKING_BITS); wanted.len()];
                let (mut value, mut error) = (out.values[k][at].clone(), out.errors[k][at]);
                for (function, &m) in places.iter().enumerate() {
                    let a = &rows[i][function][lane];
                    if a.is_zero() {
                        continue;
                    }
                    if let Some(&j) = order.get(&m) {
                        factors[j] = Float::with_val(WORKING_BITS, a);
                        error += a.to_f64().abs() * rounding * modulus(&out.values[m][at]);
                    } else {
                        value -= Complex::with_val(WORKING_BITS, &out.values[m][at] * a);
                        error += a.to_f64().abs() * (out.errors[m][at] + rounding * modulus(&out.values[m][at]));
                    }
                }
                equations.push((factors, value, error));
            }
            let solved = solve(equations, wanted.len())?;
            for &k in &self.others {
                let found = order.get(&k).and_then(|&j| solved[j].clone());
                (out.values[k][at], out.errors[k][at]) = found.unwrap_or_else(|| (Complex::new(WORKING_BITS), MISSING));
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

    fn equation(factors: [i32; 3], value: f64, error: f64) -> Equation {
        (factors.map(|x| Float::with_val(WORKING_BITS, x)).to_vec(), Complex::with_val(WORKING_BITS, (value, -value)), error)
    }

    #[test]
    fn more_equations_than_unknowns() {
        // x = 2, y = -3; z is not fixed by anything.
        let good = vec![
            equation([1, 1, 0], -1.0, 1e-3),
            equation([2, 0, 0], 4.0, 1e-9),
            equation([0, 5, 0], -15.0, 1e-8),
            equation([1, 0, 0], 2.0 + 1e-3, 1e-3),
        ];
        let found = solve(good.clone(), 3).unwrap();
        for (x, (right, error)) in found.iter().zip([(2.0, 5e-10), (-3.0, 2e-9)]) {
            let (value, own) = x.as_ref().unwrap();
            assert!((value.real().to_f64() - right).abs() < 1e-12 && (value.imag().to_f64() + right).abs() < 1e-12);
            assert!((own / error - 1.0).abs() < 1e-6);
        }
        assert!(found[2].is_none());
        // A wrong equation is seen.
        let mut wrong = good.clone();
        wrong[0].1 += 0.1;
        assert!(matches!(solve(wrong, 3), Err(Error::Accuracy(_))));
        // x + z = 2 alone fixes neither.
        let open = solve(vec![equation([1, 0, 1], 2.0, 1e-9)], 3).unwrap();
        assert!(open.iter().all(Option::is_none));
    }
}
