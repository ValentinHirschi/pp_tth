//! Products of Dirac traces that share Lorentz indices, with integer coefficients, for all
//! events at once.
//!
//! A trace is a string of slashed vectors and gamma matrices with an index. Every index
//! occurs twice in the whole product, in one trace or in two. The dimension of the indices is
//! the symbol `D_s`; an index can be restricted to the two directions that are transverse to
//! both beams (the gluon of the Born amplitude in the 't Hooft-Veltman scheme).
//!
//! This is needed once for every graph, to store its numerator.
use crate::error::{Error, Result};
use std::collections::{BTreeMap, HashMap};
use std::rc::Rc;
use std::sync::Arc;
use symbolica::domains::integer::Z;
use symbolica::domains::rational::Q;
use symbolica::poly::PolyVariable;
use symbolica::poly::polynomial::MultivariatePolynomial;
use symbolica::prelude::*;
use symbolica::tensors::matrix::Matrix;

/// Coefficients of `k, l, p1, p2, t, tbar`.
pub type Vector = [i32; 6];
/// A numerator as a polynomial: eleven inverse propagators, six external products, ten
/// transverse products, `D_s`.
pub type Poly = MultivariatePolynomial<IntegerRing, u8>;

pub const EXTERNAL: usize = 11;
pub const TRANSVERSE: usize = 17;
pub const DIMENSION: usize = 27;
const VARIABLES: usize = 28;

/// Letters of a string: below 128 the number of a slashed vector, above it
/// `128 + 2 * index + (1 if transverse)`.
type Letter = u8;
const INDEX: Letter = 128;
/// Marks a transverse vector in the place of its component along `p1`.
const TRANSVERSE_MARK: i32 = 1000;
/// Scalar products in one monomial.
pub const MOST_PRODUCTS: usize = 6;

/// A sum of products of scalar products. The key holds up to six numbers of products, 10
/// bits each and sorted, and the power of `D_s` above them. Every product stands for
/// `2 a.b`, so that a monomial with `n` of them carries a factor `2^-n`.
type Products = HashMap<u64, i64>;

fn sign(odd: usize) -> i64 {
    if odd % 2 == 0 { 1 } else { -1 }
}

fn numbers(key: u64) -> impl Iterator<Item = u16> {
    (0..MOST_PRODUCTS).map(move |i| (key >> (10 * i) & 1023) as u16).filter(|x| *x != 0)
}

fn times_product(key: u64, product: u16) -> u64 {
    let mut all: Vec<u16> = numbers(key).chain([product]).collect();
    assert!(all.len() <= MOST_PRODUCTS, "more scalar products than a monomial can hold");
    all.sort_unstable();
    let low = all.iter().enumerate().fold(0, |k, (i, x)| k | (*x as u64) << (10 * i));
    key >> 60 << 60 | low
}

fn add(out: &mut Products, key: u64, value: i64) {
    let entry = out.entry(key).or_insert(0);
    *entry = entry.checked_add(value).expect("coefficients of a trace fit into 64 bits");
}

fn add_all(out: &mut Products, other: &Products, factor: i64, dimension: u64) {
    for (key, value) in other {
        assert!(key >> 60 <= 3 - dimension, "power of the spin dimension");
        add(out, key + (dimension << 60), factor.checked_mul(*value).expect("64 bits"));
    }
}

/// What the first eleven variables of a [`Poly`] stand for.
pub enum Variables<'a> {
    /// The inverse propagators of a family.
    Lines(&'a [(bool, Vector)]),
    /// `k.k, 2 k.l, l.l, 2 k.p, 2 l.p`. With `inserted = s` they hold under the integral of a
    /// massless bubble: `l.l = 0`, `2 k.l = -s k.k`.
    Products { inserted: Option<i32> },
}

/// `2 a.b` of all momenta as polynomials in the eleven variables and external products.
fn products(variables: &Variables, ring: &Poly) -> Result<Vec<Vec<Poly>>> {
    let number = |x: i64| ring.constant(Integer::from(x));
    let variable = |i: usize| {
        let mut e = vec![0; VARIABLES];
        e[i] = 1;
        ring.monomial(Integer::from(1), e)
    };
    let g = |i: usize| variable(EXTERNAL + i);
    let external = [
        [number(0), g(0), g(1), g(2)],
        [g(0), number(0), g(3), g(4)],
        [g(1), g(3), number(2), g(5)],
        [g(2), g(4), g(5), number(2)],
    ];
    let unknowns = crate::numerators::UNKNOWNS;
    let mut out = vec![vec![number(0); 6]; 6];
    for i in 0..4 {
        for j in 0..4 {
            out[2 + i][2 + j] = external[i][j].clone();
        }
    }
    let lines = match variables {
        Variables::Lines(lines) => lines,
        Variables::Products { inserted } => {
            for (u, &(a, b)) in unknowns.iter().enumerate() {
                let form = match (u, inserted) {
                    (0, _) | (2, None) => variable(u) * &number(2),
                    (1, Some(s)) => variable(0) * &number(-*s as i64),
                    (2, Some(_)) => number(0),
                    _ => variable(u),
                };
                out[a][b] = form.clone();
                out[b][a] = form;
            }
            return Ok(out);
        }
    };
    // Inverse propagator: 2 rho = sum c_a c_b (2 v_a.v_b) - 2 m^2.
    let matrix = lines.iter().map(|(_, c)| {
        unknowns
            .iter()
            .map(|&(a, b)| (if a == b { c[a] * c[a] } else { 2 * c[a] * c[b] }).into())
            .collect::<Vec<symbolica::prelude::Rational>>()
    });
    let wrong = |e: String| Error::Data(format!("lines of a family: {e}"));
    let matrix = Matrix::from_nested_vec(matrix.collect(), Q).map_err(|e| wrong(format!("{e:?}")))?;
    let inverse = matrix.inv().map_err(|e| wrong(format!("{e:?}")))?;
    for (u, &(a, b)) in unknowns.iter().enumerate() {
        let mut sum = number(0);
        // All sums are formed with a factor 4 and divided at the end.
        for (n, (massive, c)) in lines.iter().enumerate() {
            let factor = &inverse[(u as u32, n as u32)] * &symbolica::prelude::Rational::from(4);
            if factor.is_zero() {
                continue;
            }
            if !factor.is_integer() {
                return Err(wrong("scalar products with large denominators".into()));
            }
            let mut right = variable(n) * &number(2) + number(2 * *massive as i64);
            for i in 0..4 {
                for j in 0..4 {
                    right = right - external[i][j].clone() * &number((c[2 + i] * c[2 + j]) as i64);
                }
            }
            sum = sum + right.mul_coeff(factor.numerator());
        }
        let mut exact = ring.zero();
        for term in &sum {
            let (q, rest) = Z.quot_rem(term.coefficient, &Integer::from(4));
            if !rest.is_zero() {
                return Err(wrong("scalar products are not integer in the propagators".into()));
            }
            exact.append_monomial(q, term.exponents);
        }
        out[a][b] = exact.clone();
        out[b][a] = exact;
    }
    Ok(out)
}

/// Number 1 to 10 of the transverse product of two momenta: `kk kl ll kt kT lt lT tt tT TT`.
fn transverse_number(a: usize, b: usize) -> usize {
    let place = |x| [0, 1, 9, 9, 2, 3][x];
    let (a, b) = (place(a).min(place(b)), place(a).max(place(b)));
    [[1, 2, 4, 5], [2, 3, 6, 7], [4, 6, 8, 9], [5, 7, 9, 10]][a][b]
}

/// Traces of one graph, with a memory of what was calculated before.
pub struct Traces {
    ring: Poly,
    products: Vec<Vec<Poly>>,
    vectors: Vec<Vector>,
    vector_numbers: HashMap<Vector, u8>,
    /// Polynomials of the products; number 0 is zero.
    forms: Vec<Poly>,
    pairs: HashMap<(u8, u8), u16>,
    known: HashMap<Vec<Letter>, Rc<Products>>,
}

impl Traces {
    pub fn new(variables: Variables) -> Result<Self> {
        let names = (0..VARIABLES).map(|i| PolyVariable::Symbol(symbol!(format!("pp_tth::trace{i}"))));
        let ring = Poly::new(&Z, None, Arc::new(names.collect()));
        Ok(Self {
            products: products(&variables, &ring)?,
            vectors: vec![],
            vector_numbers: HashMap::new(),
            forms: vec![ring.zero()],
            pairs: HashMap::new(),
            known: HashMap::new(),
            ring,
        })
    }

    pub fn zero(&self) -> Poly {
        self.ring.zero()
    }

    /// The letter of a slashed vector and its sign; `None` if it vanishes.
    pub fn vector(&mut self, v: &Vector, transverse: bool) -> Option<(Letter, i64)> {
        let mut v = *v;
        if transverse {
            v[2] = 0;
            v[3] = 0;
        }
        let sign = v.iter().find(|x| **x != 0)?.signum();
        v = v.map(|x| x * sign);
        if transverse {
            v[2] = TRANSVERSE_MARK;
        }
        let next = self.vectors.len();
        let number = *self.vector_numbers.entry(v).or_insert(next as u8);
        if number as usize == next {
            assert!(next < INDEX as usize, "too many vectors");
            self.vectors.push(v);
        }
        Some((number, sign as i64))
    }

    pub fn index(number: usize, transverse: bool) -> Letter {
        INDEX + 2 * number as u8 + transverse as u8
    }

    fn transverse_part(&mut self, letter: Letter) -> Option<(Letter, i64)> {
        let v = self.vectors[letter as usize];
        if v[2] == TRANSVERSE_MARK { Some((letter, 1)) } else { self.vector(&v, true) }
    }

    /// Number of the product `2 a.b`, 0 if it vanishes.
    pub fn product(&mut self, a: Letter, b: Letter) -> u16 {
        let key = (a.min(b), a.max(b));
        if let Some(x) = self.pairs.get(&key) {
            return *x;
        }
        let (v, w) = (self.vectors[a as usize], self.vectors[b as usize]);
        let transverse = v[2] == TRANSVERSE_MARK || w[2] == TRANSVERSE_MARK;
        let mut form = self.ring.zero();
        for i in 0..6 {
            for j in 0..6 {
                if transverse && (i == 2 || i == 3 || j == 2 || j == 3) || v[i] * w[j] == 0 {
                    continue;
                }
                let factor = Integer::from(v[i] * w[j]);
                let part = if transverse {
                    let mut e = vec![0; VARIABLES];
                    e[TRANSVERSE + transverse_number(i, j) - 1] = 1;
                    self.ring.monomial(factor, e)
                } else {
                    self.products[i][j].clone().mul_coeff(factor)
                };
                form = form + part;
            }
        }
        let number = self.forms.iter().position(|f| *f == form).unwrap_or_else(|| {
            self.forms.push(form);
            self.forms.len() - 1
        });
        assert!(number < 1024, "too many scalar products");
        self.pairs.insert(key, number as u16);
        number as u16
    }

    /// The product of traces, each divided by 4.
    pub fn product_of_traces(&mut self, strings: &[Vec<Letter>]) -> Rc<Products> {
        // Names of the indices by order of appearance.
        let mut names: Vec<u8> = vec![];
        let mut strings = strings.to_vec();
        for x in strings.iter_mut().flatten().filter(|x| **x >= INDEX) {
            let old = (*x - INDEX) >> 1;
            let new = names.iter().position(|n| *n == old).unwrap_or_else(|| {
                names.push(old);
                names.len() - 1
            });
            *x = INDEX + 2 * new as u8 + (*x & 1);
        }
        let key = strings.join(&255);
        if let Some(x) = self.known.get(&key) {
            return x.clone();
        }
        let mut out = Products::new();
        if let Some((n, i, j)) = nearest(&strings) {
            self.contract_inside(&strings, n, i, j, &mut out);
        } else if let Some(n) = (0..strings.len())
            .filter(|&n| strings[n].iter().any(|x| *x >= INDEX))
            .min_by_key(|&n| strings[n].len())
        {
            self.contract_between(&strings, n, &mut out);
        } else {
            out.insert(0, 1);
            for string in &strings {
                let trace = self.trace(string);
                let mut next = Products::new();
                for (a, x) in &out {
                    for (b, y) in trace.iter() {
                        let key = numbers(*b).fold(*a, times_product);
                        add(&mut next, key, x.checked_mul(*y).expect("64 bits"));
                    }
                }
                out = next;
            }
        }
        out.retain(|_, x| *x != 0);
        let out = Rc::new(out);
        self.known.insert(key, out.clone());
        out
    }

    /// `gamma_mu a_1 ... a_m gamma^mu` in string `n`, at the places `i` and `i + j`.
    fn contract_inside(&mut self, strings: &[Vec<Letter>], n: usize, i: usize, j: usize, out: &mut Products) {
        let string = &strings[n];
        let turned: Vec<Letter> = (0..string.len()).map(|q| string[(i + q) % string.len()]).collect();
        let transverse = turned[0] & 1 == 1;
        let (between, rest) = (&turned[1..j], &turned[j + 1..]);
        let m = between.len();
        let with = |string: Vec<Letter>| {
            let mut all = strings.to_vec();
            all[n] = string;
            all
        };
        let all = self.product_of_traces(&with([between, rest].concat()));
        if transverse {
            add_all(out, &all, 2 * sign(m), 0);
        } else {
            add_all(out, &all, sign(m), 1);
        }
        for p in 0..m {
            let mut factor = 2 * sign(m - 1 - p);
            let mut letter = between[p];
            if transverse && letter < INDEX {
                let Some((part, s)) = self.transverse_part(letter) else { continue };
                letter = part;
                factor *= s;
            }
            let mut string = vec![letter];
            string.extend(between[..p].iter().chain(&between[p + 1..]).chain(rest));
            let mut all = with(string);
            if transverse && letter >= INDEX {
                make_transverse(&mut all, letter);
            }
            let all = self.product_of_traces(&all);
            add_all(out, &all, factor, 0);
        }
    }

    /// An index of string `n` whose partner stands in another string.
    fn contract_between(&mut self, strings: &[Vec<Letter>], n: usize, out: &mut Products) {
        let string = &strings[n];
        let i = string.iter().position(|x| *x >= INDEX).expect("a string with an index");
        let turned: Vec<Letter> = (0..string.len()).map(|q| string[(i + q) % string.len()]).collect();
        let index = turned[0];
        for j in 1..turned.len() {
            let mut factor = sign(j - 1);
            let mut letter = turned[j];
            if index & 1 == 1 {
                if letter >= INDEX {
                    letter |= 1;
                } else {
                    let Some((part, s)) = self.transverse_part(letter) else { continue };
                    letter = part;
                    factor *= s;
                }
            }
            let mut all = strings.to_vec();
            all[n] = [&turned[1..j], &turned[j + 1..]].concat();
            let partner = all.iter_mut().flatten().find(|x| **x >= INDEX && **x >> 1 == index >> 1);
            *partner.expect("every index occurs twice") = letter;
            if letter >= INDEX && letter & 1 == 1 {
                make_transverse(&mut all, letter);
            }
            let all = self.product_of_traces(&all);
            add_all(out, &all, factor, 0);
        }
    }

    /// One trace of slashed vectors, divided by 4.
    fn trace(&mut self, string: &[Letter]) -> Rc<Products> {
        let n = string.len();
        // The smallest of all rotations, forward and backward, has the same trace.
        let turned = (0..n).flat_map(|i| {
            let forward = (0..n).map(move |q| string[(i + q) % n]).collect::<Vec<_>>();
            let backward = (0..n).map(move |q| string[(i + n - q) % n]).collect();
            [forward, backward]
        });
        let string: Vec<Letter> = turned.min().unwrap_or_default();
        if let Some(x) = self.known.get(&string) {
            return x.clone();
        }
        let mut out = Products::new();
        if n == 0 {
            out.insert(0, 1);
        } else if let Some(i) = (0..n).find(|&i| n > 1 && string[i] == string[(i + 1) % n]) {
            let square = self.product(string[i], string[i]);
            if square != 0 {
                let rest: Vec<Letter> = (2..n).map(|q| string[(i + q) % n]).collect();
                for (key, x) in self.trace(&rest).iter() {
                    add(&mut out, times_product(*key, square), *x);
                }
            }
        } else {
            for j in 1..n {
                let product = self.product(string[0], string[j]);
                if product == 0 {
                    continue;
                }
                let rest = [&string[1..j], &string[j + 1..]].concat();
                for (key, x) in self.trace(&rest).iter() {
                    add(&mut out, times_product(*key, product), sign(j - 1) * x);
                }
            }
        }
        out.retain(|_, x| *x != 0);
        let out = Rc::new(out);
        self.known.insert(string, out.clone());
        out
    }

    /// The sum as a polynomial, multiplied by `2^MOST_PRODUCTS`.
    pub fn polynomial(&self, sum: &Products) -> Poly {
        let terms = sum.iter().map(|(key, x)| {
            let products: Vec<u16> = numbers(*key).collect();
            let factor = Integer::from(*x) * Integer::from(1i64 << (MOST_PRODUCTS - products.len()));
            (products, (key >> 60) as u8, factor)
        });
        self.expanded(terms.collect())
    }

    /// Takes out the most frequent product, again and again.
    fn expanded(&self, mut terms: Vec<(Vec<u16>, u8, Integer)>) -> Poly {
        let mut out = self.ring.zero();
        loop {
            let mut count: BTreeMap<u16, usize> = BTreeMap::new();
            for (products, _, _) in &terms {
                let mut products = products.clone();
                products.dedup();
                for x in products {
                    *count.entry(x).or_insert(0) += 1;
                }
            }
            let Some((&product, _)) = count.iter().max_by_key(|x| x.1) else { break };
            let (mut inside, outside): (Vec<_>, Vec<_>) =
                terms.into_iter().partition(|t| t.0.contains(&product));
            terms = outside;
            for term in &mut inside {
                let place = term.0.iter().position(|x| *x == product).expect("chosen above");
                term.0.remove(place);
            }
            out = out + &self.expanded(inside) * &self.forms[product as usize];
        }
        let mut rest = self.ring.zero();
        for (_, dimension, factor) in terms {
            let mut e = vec![0; VARIABLES];
            e[DIMENSION] = dimension;
            rest = rest + self.ring.monomial(factor, e);
        }
        out + rest
    }
}

/// Number of a string, place and distance of the two equal indices that are closest.
fn nearest(strings: &[Vec<Letter>]) -> Option<(usize, usize, usize)> {
    let mut best: Option<(usize, usize, usize)> = None;
    for (n, string) in strings.iter().enumerate() {
        for i in (0..string.len()).filter(|&i| string[i] >= INDEX) {
            let equal = |j: &usize| string[(i + j) % string.len()] >> 1 == string[i] >> 1;
            if let Some(j) = (1..string.len()).find(equal)
                && best.is_none_or(|b| j < b.2)
            {
                best = Some((n, i, j));
            }
        }
    }
    best
}

/// Both places of an index become transverse.
fn make_transverse(strings: &mut [Vec<Letter>], index: Letter) {
    for x in strings.iter_mut().flatten().filter(|x| **x >= INDEX && **x >> 1 == index >> 1) {
        *x |= 1;
    }
}

pub type Sum = Products;
pub fn add_to(sum: &mut Sum, other: &Sum, factor: i64, dimension: u64, products: &[u16]) {
    for (key, value) in other {
        let key = products.iter().fold(*key, |k, p| times_product(k, *p));
        assert!(key >> 60 <= 3 - dimension, "power of the spin dimension");
        add(sum, key + (dimension << 60), factor.checked_mul(*value).expect("64 bits"));
    }
}
