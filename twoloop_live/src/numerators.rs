//! Numerators of the graphs, stored as polynomials in the external invariants, at a point.
//!
//! A stored word is the Born projection of one graph with one power of N: a sum of scalar
//! integrals with indices `n` and coefficients of degree two in eps. Nothing is rounded.
use crate::equations::Index;
use crate::error::{Error, Result};
use crate::kinematics::{Event, higgs_mass_squared};
use rug::Rational;
use serde::Deserialize;
use std::collections::{BTreeMap, HashMap};

/// Integral and coefficients of `1, eps, eps^2`.
pub type Request = (Index, [Rational; 3]);

/// A sum over products of inverse propagators; the key holds 4 bits for every line.
type Form = Vec<(u64, Rational)>;
type Tree = (i64, Vec<[i64; 4]>);

#[derive(Deserialize)]
struct Header {
    trees: Vec<Tree>,
    lines: Vec<(i64, [i64; 6])>,
    scale: String,
    heads: usize,
    cols: usize,
    terms: usize,
}

/// One stored word.
pub struct Numerator {
    trees: Vec<Tree>,
    lines: Vec<(i64, [i64; 6])>,
    scale: Rational,
    /// Indices, transverse factors, power of the spin dimension.
    heads: Vec<(u64, u8, u8)>,
    start: Vec<u32>,
    columns: Vec<u16>,
    coefficients: Vec<i32>,
    /// Powers of the external products, Born denominator and tree.
    monomials: Vec<(u32, u8)>,
}

/// The index `0` is stored as this number.
const BIAS: i8 = 7;

/// Powers of `D_s = 4 - 2 eps` in powers of eps.
const DIMENSION: [[i32; 3]; 3] = [[1, 0, 0], [4, -2, 0], [16, -16, 4]];

struct Reader<'a>(&'a [u8]);

impl<'a> Reader<'a> {
    fn take<const N: usize>(&mut self) -> Result<[u8; N]> {
        let short = || Error::Data("a stored numerator is cut short".into());
        let (head, rest) = self.0.split_first_chunk::<N>().ok_or_else(short)?;
        self.0 = rest;
        Ok(*head)
    }
}

impl Numerator {
    pub fn from_bytes(bytes: &[u8]) -> Result<Self> {
        let damaged = |why: String| Error::Data(format!("stored numerator: {why}"));
        let end = bytes.iter().position(|b| *b == b'\n');
        let end = end.ok_or_else(|| damaged("no header".into()))?;
        let header: Header =
            serde_json::from_slice(&bytes[..end]).map_err(|e| damaged(e.to_string()))?;
        let mut rest = Reader(&bytes[end + 1..]);
        let heads = (0..header.heads)
            .map(|_| {
                let index = u64::from_le_bytes(rest.take()?);
                let [transverse, dimension] = rest.take()?;
                Ok((index, transverse, dimension))
            })
            .collect::<Result<Vec<_>>>()?;
        let start = (0..=header.heads).map(|_| Ok(u32::from_le_bytes(rest.take()?)));
        let start = start.collect::<Result<Vec<_>>>()?;
        let monomials = (0..header.cols)
            .map(|_| Ok((u32::from_le_bytes(rest.take()?), rest.take::<1>()?[0])))
            .collect::<Result<Vec<_>>>()?;
        let columns = (0..header.terms).map(|_| Ok(u16::from_le_bytes(rest.take()?)));
        let columns = columns.collect::<Result<Vec<_>>>()?;
        let coefficients = (0..header.terms).map(|_| Ok(i32::from_le_bytes(rest.take()?)));
        let coefficients = coefficients.collect::<Result<Vec<_>>>()?;
        let good = rest.0.is_empty()
            && header.lines.len() == 11
            && start.windows(2).all(|w| w[0] <= w[1])
            && start.last().is_some_and(|n| *n as usize == header.terms)
            && columns.iter().all(|c| (*c as usize) < header.cols)
            && heads.iter().all(|h| h.1 & 15 < 11 && h.1 >> 4 < 11 && h.2 < 3)
            && monomials.iter().all(|m| (m.1 as usize >> 3) < header.trees.len());
        if !good {
            return Err(damaged("sizes do not agree".into()));
        }
        Ok(Self {
            trees: header.trees,
            lines: header.lines,
            scale: header.scale.parse().map_err(|_| damaged("scale".into()))?,
            heads,
            start,
            columns,
            coefficients,
            monomials,
        })
    }

    /// The word at a point: all integrals with a coefficient that is not zero.
    pub fn at(&self, event: &Event) -> Result<Vec<Request>> {
        let external = Externals::new(event, &self.lines)?;
        let trees = self.trees.iter().map(|t| Ok(external.tree(t)? * &self.scale));
        let trees = trees.collect::<Result<Vec<Rational>>>()?;
        let monomials = self.monomials.iter().map(|(powers, place)| {
            let mut x = Rational::from(&trees[*place as usize >> 3] * &external.born[*place as usize & 7]);
            for i in 0..6 {
                let n = (powers >> (3 * i)) & 7;
                if n > 0 {
                    x *= &external.powers[i as usize][n as usize];
                }
            }
            x
        });
        let monomials = monomials.collect::<Vec<Rational>>();
        // By transverse factors first, so that each product of those is used once.
        let mut inner: BTreeMap<u8, HashMap<u64, [Rational; 3]>> = BTreeMap::new();
        for (head, &(index, transverse, dimension)) in self.heads.iter().enumerate() {
            let mut sum = Rational::new();
            for term in self.start[head] as usize..self.start[head + 1] as usize {
                sum += Rational::from(&monomials[self.columns[term] as usize] * self.coefficients[term]);
            }
            let entry = inner.entry(transverse).or_default().entry(index).or_default();
            for (x, factor) in entry.iter_mut().zip(DIMENSION[dimension as usize]) {
                if factor != 0 {
                    *x += Rational::from(&sum * factor);
                }
            }
        }
        let mut words: BTreeMap<u64, [Rational; 3]> = BTreeMap::new();
        for (transverse, integrals) in &inner {
            let left = &external.transverse[*transverse as usize & 15];
            let right = &external.transverse[*transverse as usize >> 4];
            let factor = times(left, right);
            for (index, values) in integrals {
                for (lines, x) in &factor {
                    let entry = words.entry(index - lines).or_default();
                    for (sum, value) in entry.iter_mut().zip(values) {
                        if *value != 0 {
                            *sum += Rational::from(value * x);
                        }
                    }
                }
            }
        }
        words.retain(|_, v| v.iter().any(|x| *x != 0));
        let index = |key: u64| std::array::from_fn(|i| ((key >> (4 * i)) & 15) as i8 - BIAS);
        Ok(words.into_iter().map(|(key, v)| (index(key), v)).collect())
    }
}

fn times(a: &Form, b: &Form) -> Form {
    let mut out: BTreeMap<u64, Rational> = BTreeMap::new();
    for (k, x) in a {
        for (l, y) in b {
            *out.entry(k + l).or_default() += Rational::from(x * y);
        }
    }
    out.into_iter().filter(|x| x.1 != 0).collect()
}

fn sum(parts: impl IntoIterator<Item = Form>) -> Form {
    let mut out: BTreeMap<u64, Rational> = BTreeMap::new();
    for (k, x) in parts.into_iter().flatten() {
        *out.entry(k).or_default() += x;
    }
    out.into_iter().filter(|x| x.1 != 0).collect()
}

fn scaled(a: &Form, factor: &Rational) -> Form {
    a.iter().map(|(k, x)| (*k, Rational::from(x * factor))).collect()
}

/// What all graphs need of the external momenta.
struct Externals {
    /// Twice the products of `p1, p2, t, tbar`.
    products: [[Rational; 4]; 4],
    powers: Vec<Vec<Rational>>,
    /// Inverse denominators of the eight Born graphs.
    born: Vec<Rational>,
    /// Products of transverse components as polynomials in the inverse propagators.
    transverse: Vec<Form>,
}

impl Externals {
    fn new(event: &Event, lines: &[(i64, [i64; 6])]) -> Result<Self> {
        let g = event.products();
        let zero = Rational::new;
        let two = || Rational::from(2);
        let products = [
            [zero(), g[0].clone(), g[1].clone(), g[2].clone()],
            [g[0].clone(), zero(), g[3].clone(), g[4].clone()],
            [g[1].clone(), g[3].clone(), two(), g[5].clone()],
            [g[2].clone(), g[4].clone(), g[5].clone(), two()],
        ];
        let inverse = |x: Rational| -> Result<Rational> {
            if x == 0 {
                return Err(Error::Unsupported("a tree propagator vanishes at this point".into()));
            }
            Ok(x.recip())
        };
        let powers = g.iter().map(|x| {
            let mut v = vec![Rational::from(1)];
            for n in 0..7 {
                v.push(Rational::from(&v[n] * x));
            }
            v
        });
        let powers = powers.collect();
        // Propagators of the top line next to the top and next to the antitop, for the
        // emission of beam 1, beam 2 and the Higgs.
        let higgs = higgs_mass_squared();
        let with_top = Rational::from(&g[1] + &g[3]) - 2u32 - &g[5];
        let with_antitop = Rational::from(&g[2] + &g[4]) - 2u32 - &g[5];
        let left = [-g[1].clone(), -g[3].clone(), Rational::from(&higgs + &with_top)];
        let right = [-g[2].clone(), -g[4].clone(), Rational::from(&higgs + &with_antitop)];
        let orders = [[2usize, 0, 1], [0, 2, 1], [0, 1, 2], [2, 1, 0], [1, 2, 0], [1, 0, 2]];
        let mut born = orders
            .iter()
            .map(|o| inverse(Rational::from(&left[o[0]] * &right[o[2]])))
            .collect::<Result<Vec<_>>>()?;
        born.push(inverse(Rational::from(&left[2] * &g[0]))?);
        born.push(inverse(Rational::from(&right[2] * &g[0]))?);
        let transverse = transverse(&products, lines)?;
        Ok(Self { products, powers, born, transverse })
    }

    /// Product of the propagators of a graph that carry no loop momentum.
    fn tree(&self, tree: &Tree) -> Result<Rational> {
        let mut out = Rational::from(1);
        for (n, q) in tree.1.iter().enumerate() {
            let mass = (tree.0 >> n) & 1;
            let mut square = Rational::new();
            for a in 0..4 {
                for b in 0..4 {
                    square += Rational::from(&self.products[a][b] * (q[a] * q[b]));
                }
            }
            let denominator = square / 2u32 - mass;
            if denominator == 0 {
                return Err(Error::Unsupported("a tree propagator vanishes at this point".into()));
            }
            out /= denominator;
        }
        Ok(out)
    }
}

/// The eleven products of a loop momentum with itself, the other one and the external
/// momenta: `k.k, k.l, l.l, k.p, l.p`.
pub(crate) const UNKNOWNS: [(usize, usize); 11] = [
    (0, 0), (0, 1), (1, 1), (0, 2), (0, 3), (0, 4), (0, 5), (1, 2), (1, 3), (1, 4), (1, 5),
];

fn transverse(products: &[[Rational; 4]; 4], lines: &[(i64, [i64; 6])]) -> Result<Vec<Form>> {
    // Every product of a loop momentum as a linear form in the inverse propagators.
    let mut matrix = lines
        .iter()
        .enumerate()
        .map(|(n, (mass, c))| {
            let factor = |&(a, b): &(usize, usize)| if a == b { c[a] * c[a] } else { 2 * c[a] * c[b] };
            let mut row: Vec<Rational> = UNKNOWNS.iter().map(|u| Rational::from(factor(u))).collect();
            row.extend((0..11).map(|j| Rational::from(if j == n { 2 } else { 0 })));
            let mut constant = Rational::from(2 * mass);
            for a in 0..4 {
                for b in 0..4 {
                    constant -= Rational::from(&products[a][b] * (c[2 + a] * c[2 + b]));
                }
            }
            row.push(constant);
            row
        })
        .collect::<Vec<_>>();
    for c in 0..11 {
        let pivot = (c..11).find(|&p| matrix[p][c] != 0);
        let pivot = pivot.ok_or_else(|| Error::Data("the lines of a numerator are incomplete".into()))?;
        matrix.swap(c, pivot);
        let factor = matrix[c][c].clone();
        for x in &mut matrix[c] {
            *x /= &factor;
        }
        let row = matrix[c].clone();
        for (q, other) in matrix.iter_mut().enumerate() {
            if q != c && other[c] != 0 {
                let factor = other[c].clone();
                for (x, y) in other.iter_mut().zip(&row) {
                    *x -= Rational::from(&factor * y);
                }
            }
        }
    }
    let form = |a: usize, j: usize| -> Form {
        let u = UNKNOWNS.iter().position(|x| *x == (a, 2 + j)).expect("a listed product");
        let constant = (0u64, matrix[u][22].clone());
        let lines = (0..11).map(|n| (1u64 << (4 * n), matrix[u][11 + n].clone()));
        std::iter::once(constant).chain(lines).filter(|x| x.1 != 0).collect()
    };
    // Transverse to both beams: 2 a_T.t_T = 2 a.t - (2 a.p1 2 t.p2 + 2 a.p2 2 t.p1)/s.
    let minus = -Rational::from(products[0][1].recip_ref());
    let g = |a: usize, b: usize| &products[a][b];
    let loop_part = |a: usize, j: usize| {
        let first = scaled(&form(a, 0), &Rational::from(g(1, j) * &minus));
        let second = scaled(&form(a, 1), &Rational::from(g(0, j) * &minus));
        sum([form(a, j), first, second])
    };
    let top_part = |i: usize, j: usize| {
        let x = Rational::from(g(0, i) * g(1, j)) + Rational::from(g(1, i) * g(0, j));
        Rational::from(g(i, j) + &(x * &minus))
    };
    let (a, b, c) = (top_part(2, 2), top_part(2, 3), top_part(3, 3));
    let determinant = Rational::from(&a * &c) - Rational::from(&b * &b);
    if determinant == 0 {
        return Err(Error::Kinematics("the event lies in a plane".into()));
    }
    let over = |x: &Rational| Rational::from(x / &determinant);
    let inverse = [[over(&c), -over(&b)], [-over(&b), over(&a)]];
    let v = [[loop_part(0, 2), loop_part(0, 3)], [loop_part(1, 2), loop_part(1, 3)]];
    let square = |x: usize, y: usize| {
        sum((0..4).map(|q| scaled(&times(&v[x][q / 2], &v[y][q % 2]), &inverse[q / 2][q % 2])))
    };
    let constant = |x: &Rational| -> Form { vec![(0, x.clone())] };
    Ok(vec![
        constant(&Rational::from(1)),
        square(0, 0),
        square(0, 1),
        square(1, 1),
        v[0][0].clone(),
        v[0][1].clone(),
        v[1][0].clone(),
        v[1][1].clone(),
        constant(&a),
        constant(&b),
        constant(&c),
    ])
}
