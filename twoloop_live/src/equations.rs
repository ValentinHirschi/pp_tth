//! Integration-by-parts equations of a family of two-loop integrals as a linear system of
//! RustFlow: coefficients are polynomials in the five invariants and eps, with rational
//! numbers; the Higgs mass is put in.
//!
//! This is needed once for every chart, to make its records. An evaluation reads the records.
use crate::error::{Error, Result};
use crate::kinematics::higgs_mass_squared;
use rug::Rational;
use rustflow::collocation::{ExactPoint, LaneSet, Wall};
use rustflow::linear_source::{DerivativeRows, DerivativeTerm, LinearSystem, SystemPolynomial};
use std::collections::{BTreeMap, HashMap};
use std::sync::Arc;
use symbolica::domains::rational::Q;
use symbolica::poly::PolyVariable;
use symbolica::prelude::*;

/// Powers of the eleven lines of an integral; the last three are numerators only.
pub type Index = [i8; 11];

/// Powers of the five invariants and of eps.
type Monomial = [u16; 6];
type Poly = BTreeMap<Monomial, Rational>;

/// Number of propagators; the others are scalar products that occur in numerators.
pub(crate) const PROPAGATORS: usize = 8;

/// A family of integrals and the equations chosen for one chart.
pub struct Family {
    /// Massive or not, and the momentum in `k, l, p1, p2, t, tbar`.
    pub lines: Vec<(bool, [i64; 6])>,
    /// Sectors whose integrals do not vanish, as bit masks of the lines.
    pub sectors: Vec<usize>,
    /// The functions of the chart.
    pub masters: Vec<Index>,
    /// Chosen equations: seed and number of the operator.
    pub equations: Vec<(Index, usize)>,
}

/// The equations with the numbers of their unknowns.
pub struct System {
    pub system: LinearSystem,
    pub unknowns: Vec<Index>,
}

pub fn sector(n: &Index) -> usize {
    (0..PROPAGATORS).filter(|&i| n[i] > 0).map(|i| 1 << i).sum()
}

fn variables() -> ([Symbol; 5], Symbol) {
    let invariants = [
        symbol!("pp_tth::s12"),
        symbol!("pp_tth::t13"),
        symbol!("pp_tth::t14"),
        symbol!("pp_tth::t23"),
        symbol!("pp_tth::t24"),
    ];
    (invariants, symbol!("pp_tth::eps"))
}

pub(crate) fn point(invariants: &[Rational; 5]) -> ExactPoint {
    ExactPoint::real(variables().0.into_iter().zip(invariants.iter().cloned()))
}

pub(crate) fn lanes(eps: &[Rational]) -> LaneSet {
    LaneSet { parameter: variables().1, values: eps.to_vec() }
}

fn constant(x: Rational) -> Poly {
    if x == 0 { Poly::new() } else { Poly::from([([0; 6], x)]) }
}

fn variable(i: usize) -> Poly {
    let mut m = [0; 6];
    m[i] = 1;
    Poly::from([(m, Rational::from(1))])
}

/// `a += factor * b`
fn add(a: &mut Poly, b: &Poly, factor: &Rational) {
    if *factor == 0 {
        return;
    }
    for (m, x) in b {
        let entry = a.entry(*m).or_default();
        *entry += Rational::from(x * factor);
        if *entry == 0 {
            a.remove(m);
        }
    }
}

fn times(a: &Poly, b: &Poly) -> Poly {
    let mut out = Poly::new();
    for (m, x) in a {
        for (n, y) in b {
            *out.entry(std::array::from_fn(|i| m[i] + n[i])).or_default() += Rational::from(x * y);
        }
    }
    out.retain(|_, x| *x != 0);
    out
}

fn determinant(m: &[Vec<Poly>]) -> Poly {
    if m.is_empty() {
        return constant(Rational::from(1));
    }
    let mut out = Poly::new();
    for j in 0..m.len() {
        let minor = without(&m[1..], usize::MAX, j);
        let sign = Rational::from(if j % 2 == 0 { 1 } else { -1 });
        add(&mut out, &times(&m[0][j], &determinant(&minor)), &sign);
    }
    out
}

fn without(m: &[Vec<Poly>], row: usize, column: usize) -> Vec<Vec<Poly>> {
    let rows = m.iter().enumerate().filter(|r| r.0 != row);
    rows.map(|(_, r)| {
        let entries = r.iter().enumerate().filter(|x| x.0 != column);
        entries.map(|x| x.1.clone()).collect()
    })
    .collect()
}

/// Scalar products of `p1, p2, t, tbar`.
fn gram() -> Vec<Vec<Poly>> {
    let half = Rational::from((1, 2));
    let with_top = |i: usize| {
        let mut p = constant(half.clone());
        add(&mut p, &variable(i), &-half.clone());
        p
    };
    let mut beams = Poly::new();
    add(&mut beams, &variable(0), &half);
    let [a, b, c, d] = [1, 2, 3, 4].map(with_top);
    let mut tops = constant((higgs_mass_squared() - 2u32) / 2u32);
    add(&mut tops, &variable(0), &-half.clone());
    for x in [&a, &b, &c, &d] {
        add(&mut tops, x, &Rational::from(1));
    }
    let (zero, one) = (Poly::new(), constant(Rational::from(1)));
    vec![
        vec![zero.clone(), beams.clone(), a.clone(), b.clone()],
        vec![beams, zero, c.clone(), d.clone()],
        vec![a, c, one.clone(), tops.clone()],
        vec![b, d, tops, one],
    ]
}

/// Integration by parts: derivative by one loop momentum, contracted with one vector.
struct Operator {
    /// Both are the same loop momentum: the dimension appears.
    dimension: bool,
    /// For every raised line the lines that are lowered with it.
    lowered: Vec<Vec<(usize, Rational)>>,
    /// The same without a lowered line.
    plain: Vec<Poly>,
}

fn operators(lines: &[(bool, [i64; 6])], g: &[Vec<Poly>]) -> Result<Vec<Operator>> {
    let dot = |u: &[i64], v: &[i64]| {
        let mut s = Poly::new();
        for i in 0..4 {
            for j in 0..4 {
                add(&mut s, &g[i][j], &Rational::from(u[i] * v[j]));
            }
        }
        s
    };
    // A line in terms of k.k, k.l, l.l, k.p, l.p.
    let row = |c: &[i64; 6]| -> Vec<i64> {
        let (a, b) = (c[0], c[1]);
        let mut r = vec![a * a, 2 * a * b, b * b];
        r.extend((0..4).map(|j| 2 * a * c[2 + j]));
        r.extend((0..4).map(|j| 2 * b * c[2 + j]));
        r
    };
    let constants = lines.iter().map(|(massive, c)| {
        let mut q = dot(&c[2..], &c[2..]);
        if *massive {
            add(&mut q, &constant(Rational::from(1)), &Rational::from(-1));
        }
        q
    });
    let constants = constants.collect::<Vec<Poly>>();
    let mut inverse = lines
        .iter()
        .enumerate()
        .map(|(i, line)| {
            let mut r: Vec<Rational> = row(&line.1).into_iter().map(Rational::from).collect();
            r.extend((0..11).map(|j| Rational::from((i == j) as i64)));
            r
        })
        .collect::<Vec<_>>();
    for c in 0..11 {
        let pivot = (c..11).find(|&i| inverse[i][c] != 0);
        let pivot = pivot.ok_or_else(|| Error::Data("the lines of a family are incomplete".into()))?;
        inverse.swap(c, pivot);
        let factor = inverse[c][c].clone().recip();
        for x in &mut inverse[c] {
            *x *= &factor;
        }
        let row = inverse[c].clone();
        for (i, other) in inverse.iter_mut().enumerate() {
            if i != c && other[c] != 0 {
                let factor = other[c].clone();
                for (x, y) in other.iter_mut().zip(&row) {
                    *x -= Rational::from(&factor * y);
                }
            }
        }
    }
    let mut out = vec![];
    for momentum in 0..2 {
        for vector in 0..6 {
            let (mut lowered, mut plain) = (vec![], vec![]);
            for (_, c) in lines {
                let factor = 2 * c[momentum];
                let (a, b) = (c[0], c[1]);
                let mut products = [0i64; 11];
                let mut rest = Poly::new();
                match vector {
                    0 => {
                        products[0] += a;
                        products[1] += b;
                        for j in 0..4 {
                            products[3 + j] += c[2 + j];
                        }
                    }
                    1 => {
                        products[1] += a;
                        products[2] += b;
                        for j in 0..4 {
                            products[7 + j] += c[2 + j];
                        }
                    }
                    _ => {
                        let m = vector - 2;
                        products[3 + m] += a;
                        products[7 + m] += b;
                        let mut unit = [0i64; 4];
                        unit[m] = 1;
                        add(&mut rest, &dot(&c[2..], &unit), &Rational::from(factor));
                    }
                }
                let mut terms = vec![];
                for j in 0..11 {
                    let mut s = Rational::new();
                    for k in 0..11 {
                        if products[k] != 0 {
                            s += Rational::from(&inverse[k][11 + j] * (factor * products[k]));
                        }
                    }
                    if s != 0 {
                        add(&mut rest, &constants[j], &-s.clone());
                        terms.push((j, s));
                    }
                }
                lowered.push(terms);
                plain.push(rest);
            }
            out.push(Operator { dimension: momentum == vector, lowered, plain });
        }
    }
    Ok(out)
}

/// Every polynomial once.
#[derive(Default)]
struct Pool {
    list: Vec<Poly>,
    numbers: HashMap<Vec<(Monomial, Rational)>, u32>,
}

impl Pool {
    fn get(&mut self, p: Poly) -> u32 {
        let key = p.iter().map(|(m, x)| (*m, x.clone())).collect::<Vec<_>>();
        let next = self.list.len() as u32;
        let number = *self.numbers.entry(key).or_insert(next);
        if number == next {
            self.list.push(p);
        }
        number
    }
}

/// The unknowns in the order in which they appear.
#[derive(Default)]
struct Unknowns {
    list: Vec<Index>,
    numbers: HashMap<Index, u32>,
}

impl Unknowns {
    fn get(&mut self, x: Index) -> u32 {
        let next = self.list.len() as u32;
        let number = *self.numbers.entry(x).or_insert(next);
        if number == next {
            self.list.push(x);
        }
        number
    }
}

/// Order of the unknowns: lines, sector, dots and numerators; a master is the lowest of
/// its sector.
fn weight(n: &Index, master: bool) -> u128 {
    let mask = sector(n);
    let dots: i32 = n[..PROPAGATORS].iter().map(|&x| (x as i32 - 1).max(0)).sum();
    let rank: i32 = n.iter().map(|&x| (-(x as i32)).max(0)).sum();
    let mut w = (mask.count_ones() as u128) << 8 | mask as u128;
    w = w << 5 | (dots + rank) as u128;
    w = w << 5 | rank as u128;
    w = w << 5 | dots as u128;
    for &x in n {
        w = w << 4 | (8 - x as i32) as u128 & 15;
    }
    if master { w & !(0x7fff << 44) } else { w }
}

impl Family {
    /// The equations of the chart and the derivatives of its functions.
    pub fn system(&self) -> Result<System> {
        if self.lines.len() != 11 || self.equations.iter().any(|e| e.1 >= 12) {
            return Err(Error::Data("a family needs 11 lines and operators below 12".into()));
        }
        let mut alive = vec![false; 1 << PROPAGATORS];
        for &s in &self.sectors {
            *alive.get_mut(s).ok_or_else(|| Error::Data("sector out of range".into()))? = true;
        }
        let g = gram();
        let operators = operators(&self.lines, &g)?;
        let (mut pool, mut unknowns) = (Pool::default(), Unknowns::default());
        let mut dimension = constant(Rational::from(4));
        add(&mut dimension, &variable(5), &Rational::from(-2));
        let dimension = pool.get(dimension);

        let mut rows = vec![];
        for (seed, operator) in &self.equations {
            let op = &operators[*operator];
            let mut row: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
            let mut put = |x: Index, number: u32, unknowns: &mut Unknowns| {
                if alive[sector(&x)] {
                    row.entry(unknowns.get(x)).or_default().push(number);
                }
            };
            if op.dimension {
                put(*seed, dimension, &mut unknowns);
            }
            for i in 0..11 {
                if seed[i] == 0 {
                    continue;
                }
                let factor = Rational::from(-(seed[i] as i64));
                let mut raised = *seed;
                raised[i] += 1;
                if !op.plain[i].is_empty() {
                    let mut q = Poly::new();
                    add(&mut q, &op.plain[i], &factor);
                    put(raised, pool.get(q), &mut unknowns);
                }
                for (j, a) in &op.lowered[i] {
                    let mut x = raised;
                    x[*j] -= 1;
                    put(x, pool.get(constant(Rational::from(&factor * a))), &mut unknowns);
                }
            }
            let mut entries = vec![];
            for (unknown, numbers) in row {
                let number = if numbers.len() == 1 {
                    numbers[0]
                } else {
                    let mut q = Poly::new();
                    for k in numbers {
                        let x = pool.list[k as usize].clone();
                        add(&mut q, &x, &Rational::from(1));
                    }
                    if q.is_empty() {
                        continue;
                    }
                    pool.get(q)
                };
                entries.push((unknown, number));
            }
            if !entries.is_empty() {
                rows.push(entries);
            }
        }

        let (denominator, derivatives) =
            self.derivatives(&g, &operators, &alive, &mut pool, &mut unknowns);
        let free = self.masters.iter().map(|m| unknowns.get(*m)).collect::<Vec<u32>>();
        let mut master = vec![false; unknowns.list.len()];
        for &x in &free {
            master[x as usize] = true;
        }
        let mut order: Vec<u32> = (0..unknowns.list.len() as u32).collect();
        order.sort_by_key(|&i| weight(&unknowns.list[i as usize], master[i as usize]));
        let (invariants, eps) = variables();
        let names = invariants.iter().chain([&eps]).map(|&s| PolyVariable::Symbol(s));
        let names: Arc<Vec<PolyVariable>> = Arc::new(names.collect());
        let polynomial = |p: &Poly| {
            let mut out = SystemPolynomial::new(&Q, None, names.clone());
            for (m, x) in p {
                out.append_monomial(symbolica::prelude::Rational::from(x.clone()), m);
            }
            out
        };
        let system = LinearSystem {
            variables: invariants.to_vec(),
            parameter: eps,
            coefficients: pool.list.iter().map(polynomial).collect(),
            rows,
            order,
            free,
            derivatives: DerivativeRows { denominators: vec![denominator; 5], rows: derivatives },
            walls: self.walls(&g, &alive),
        };
        Ok(System { system, unknowns: unknowns.list })
    }

    /// For the invariant `v`: `D dI/dv` in terms of integrals with one line raised, with
    /// `D = 2 det G`.
    fn derivatives(
        &self,
        g: &[Vec<Poly>],
        operators: &[Operator],
        alive: &[bool],
        pool: &mut Pool,
        unknowns: &mut Unknowns,
    ) -> (u32, Vec<Vec<DerivativeTerm>>) {
        let adjugate = (0..4).map(|i| {
            let entry = |j: usize| {
                let sign = Rational::from(if (i + j) % 2 == 0 { 1 } else { -1 });
                let mut q = Poly::new();
                add(&mut q, &determinant(&without(g, j, i)), &sign);
                q
            };
            (0..4).map(entry).collect::<Vec<Poly>>()
        });
        let adjugate = adjugate.collect::<Vec<_>>();
        let mut twice = Poly::new();
        add(&mut twice, &determinant(g), &Rational::from(2));
        let denominator = pool.get(twice);
        let mut rows: Vec<BTreeMap<(u32, u32), Poly>> = vec![BTreeMap::new(); self.masters.len()];
        for v in 0..5 {
            let mut unit = [0; 6];
            unit[v] = 1;
            let slope = |b: usize, a: usize| g[b][a].get(&unit).cloned().unwrap_or_default();
            let shift = |b: usize, k: usize| {
                let mut s = Poly::new();
                for (a, row) in adjugate.iter().enumerate() {
                    add(&mut s, &row[k], &slope(b, a));
                }
                s
            };
            let shift: Vec<Vec<Poly>> =
                (0..4).map(|b| (0..4).map(|k| shift(b, k)).collect()).collect();
            for (i, (_, c)) in self.lines.iter().enumerate() {
                let momentum = if c[0] != 0 { 0 } else { 1 };
                let sign = Rational::from((1, c[momentum]));
                // The last entry belongs to no lowered line.
                let mut factors = vec![Poly::new(); 12];
                for k in 0..4 {
                    let op = &operators[momentum * 6 + 2 + k];
                    let mut w = Poly::new();
                    for b in 0..4 {
                        add(&mut w, &shift[b][k], &Rational::from(&sign * c[2 + b]));
                    }
                    add(&mut factors[11], &times(&w, &op.plain[i]), &Rational::from(1));
                    for (j, x) in &op.lowered[i] {
                        add(&mut factors[*j], &w, x);
                    }
                }
                for (row, m) in rows.iter_mut().zip(&self.masters) {
                    if m[i] == 0 {
                        continue;
                    }
                    let mut raised = *m;
                    raised[i] += 1;
                    for (j, factor) in factors.iter().enumerate() {
                        let mut x = raised;
                        if j < 11 {
                            x[j] -= 1;
                        }
                        if factor.is_empty() || !alive[sector(&x)] {
                            continue;
                        }
                        let entry = row.entry((v as u32, unknowns.get(x))).or_default();
                        add(entry, factor, &Rational::from(-(m[i] as i64)));
                    }
                }
            }
        }
        let mut terms = |row: BTreeMap<(u32, u32), Poly>| {
            let row = row.into_iter().filter(|x| !x.1.is_empty());
            row.map(|((variable, unknown), q)| DerivativeTerm {
                variable,
                unknown,
                numerator: pool.get(q),
            })
            .collect()
        };
        (denominator, rows.into_iter().map(&mut terms).collect())
    }

    /// Thresholds of all cuts through two or three lines of a sector that is not zero.
    fn walls(&self, g: &[Vec<Poly>], alive: &[bool]) -> Vec<Wall> {
        let mut found: BTreeMap<String, Poly> = BTreeMap::new();
        let mut cut = |parts: &[(usize, i64)]| {
            let mask: usize = parts.iter().map(|p| 1 << p.0).sum();
            let momentum: [i64; 6] =
                std::array::from_fn(|k| parts.iter().map(|&(i, s)| s * self.lines[i].1[k]).sum());
            let inside = (0..alive.len()).any(|k| alive[k] && k & mask == mask);
            if momentum[0] != 0 || momentum[1] != 0 || !inside {
                return;
            }
            let mut p = [momentum[2], momentum[3], momentum[4], momentum[5]];
            let Some(first) = p.iter().find(|x| **x != 0) else {
                return;
            };
            if *first < 0 {
                p = p.map(|x| -x);
            }
            let masses = parts.iter().filter(|p| self.lines[p.0].0).count() as i64;
            let mut q = constant(Rational::from(-masses * masses));
            for a in 0..4 {
                for b in 0..4 {
                    add(&mut q, &g[a][b], &Rational::from(p[a] * p[b]));
                }
            }
            if q.keys().any(|m| m.iter().any(|&e| e > 0)) {
                found.insert(format!("P {p:?} threshold {}", masses * masses), q);
            }
        };
        for i in 0..PROPAGATORS {
            for j in 0..i {
                for s in [1, -1] {
                    cut(&[(i, 1), (j, s)]);
                }
                for h in 0..j {
                    for (s, t) in [(1, 1), (1, -1), (-1, 1), (-1, -1)] {
                        cut(&[(i, 1), (j, s), (h, t)]);
                    }
                }
            }
        }
        let (names, _) = variables();
        let wall = |(name, q): (String, Poly)| {
            let mut form = Atom::Zero;
            for (m, x) in q {
                let mut term = Atom::num(symbolica::prelude::Rational::from(x));
                for (i, symbol) in names.iter().enumerate() {
                    for _ in 0..m[i] {
                        term = term * Atom::var(*symbol);
                    }
                }
                form = form + term;
            }
            Wall { name, form }
        };
        found.into_iter().map(wall).collect()
    }
}
