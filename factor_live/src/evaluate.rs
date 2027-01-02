//! From an event to the Laurent coefficients of every graph.
//!
//! 1. The recorded polynomials at the event, by powers of `2 k.p_j`, `2 l.p_j`.
//! 2. All one-loop integrals that the graphs share, each once, at ten values of eps.
//! 3. Averages of the monomials over the directions of the loop momenta.
//! 4. Values of the graphs, and the Laurent series.
use crate::averages::{averages, bubble, key};
use crate::fam::{Tab, host, plain};
use crate::flow::{Set, invn};
use crate::fp::{C, CZ, R, Z, cis, egamma, exp, gamma, ln, pi};
use crate::package::{Channel, Graph, Kind, Line, Package};
use crate::prop::{Prop, Q, aver};
use std::collections::{BTreeMap, HashMap};
use std::hash::{BuildHasherDefault, Hasher};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::time::Instant;

#[derive(Default)]
pub(crate) struct Fast(u64);

impl Hasher for Fast {
    fn finish(&self) -> u64 {
        self.0 ^ (self.0 >> 29)
    }
    fn write(&mut self, bytes: &[u8]) {
        for b in bytes {
            self.write_u64(*b as u64);
        }
    }
    fn write_u64(&mut self, n: u64) {
        self.0 = (self.0.rotate_left(5) ^ n).wrapping_mul(0x517c_c1b7_2722_0a95);
    }
    fn write_u32(&mut self, n: u32) {
        self.write_u64(n as u64);
    }
}

pub(crate) type FastMap<K, V> = HashMap<K, V, BuildHasherDefault<Fast>>;

/// Values of eps.
const POINTS: usize = 10;
/// Orders `eps^-4 ... eps^0`.
const ORDERS: usize = 5;

/// An event as exact fractions or decimals.
#[derive(Debug, Clone)]
pub struct Event {
    /// `(p1+p2)^2, (p1-t)^2, (p1-tbar)^2, (p2-t)^2, (p2-tbar)^2` over `m_t^2`.
    pub invariants: [String; 5],
    /// `m_H^2/m_t^2`.
    pub higgs_mass_squared: String,
    /// Sets the unit of the result.
    pub top_mass: String,
}

#[derive(Debug, Clone)]
pub struct Options {
    pub threads: usize,
    /// Calculate every integral a second time with other expansion points and use the
    /// difference as its error. Without this the errors are only those of the Laurent series.
    pub second_calculation: bool,
    /// eps is this number times 1, -1, ..., 5, -5.
    pub eps_step: String,
}

impl Default for Options {
    fn default() -> Self {
        Self { threads: 1, second_calculation: false, eps_step: "1/1048583".into() }
    }
}

/// The part of a graph with one power of N.
#[derive(Debug, Clone)]
pub struct Value {
    pub graph: String,
    /// Closed loops of top quarks and of massless quarks (one flavour each).
    pub top_loops: u8,
    pub light_loops: u8,
    pub power_of_n: i32,
    /// 0 for `T1 T2`, 1 for `T2 T1` in the gluonic Born amplitude.
    pub born_order: usize,
    /// `eps^-4 ... eps^0`.
    pub values: [C; ORDERS],
    pub errors: [f64; ORDERS],
}

/// Wall time of the steps in seconds.
#[derive(Debug, Clone, Default)]
pub struct Timing {
    pub numerators: f64,
    pub integrals: f64,
    pub averages: f64,
    pub sums: f64,
}

/// What all graphs need of the event.
pub(crate) struct Externals {
    /// Twice the products of `p1, p2, t, tbar`.
    pub products: [[R; 4]; 4],
    inverse: Vec<Vec<R>>,
    s: R,
    /// The six independent products, in the order of the recorded powers.
    independent: [R; 6],
    /// Inverse denominators of the Born graphs.
    born: [R; 8],
    top_mass: R,
}

/// Half the square with the table of twice the products.
fn square(products: &[[R; 4]; 4], q: &[i64; 4]) -> R {
    let mut sum = Z;
    for a in 0..4 {
        for b in 0..4 {
            if q[a] * q[b] != 0 {
                sum += products[a][b] * R::i(q[a] * q[b]);
            }
        }
    }
    sum.mul2(-1)
}

impl Externals {
    fn new(event: &Event) -> Result<Self, String> {
        let v = event.invariants.each_ref().map(|x| R::parse(x));
        let (o, two) = (|i: usize| R::i(1) - v[i], R::i(2));
        let tops = R::parse(&event.higgs_mass_squared) + two - v[0] - v[1] - v[2] - v[3] - v[4];
        let products = [
            [Z, v[0], o(1), o(2)],
            [v[0], Z, o(3), o(4)],
            [o(1), o(3), two, tops],
            [o(2), o(4), tops, two],
        ];
        let propagator = |q: [i64; 4]| square(&products, &q) - R::i(1);
        let incoming = [[1, 0, 0, 0], [0, 1, 0, 0], [-1, -1, 1, 1]];
        let left = incoming.map(|a| propagator([-a[0], -a[1], 1 - a[2], -a[3]]));
        let right = incoming.map(|a| propagator([a[0], a[1], a[2], a[3] - 1]));
        if left.iter().chain(&right).chain([&v[0]]).any(|x| x.is0()) {
            return Err("a tree propagator vanishes at this point".into());
        }
        let orders = [[2, 0, 1], [0, 2, 1], [0, 1, 2], [2, 1, 0], [1, 2, 0], [1, 0, 2]];
        let mut born = [Z; 8];
        for (x, o) in born.iter_mut().zip(orders) {
            *x = (left[o[0]] * right[o[2]]).recip();
        }
        born[6] = (left[2] * v[0]).recip();
        born[7] = (right[2] * v[0]).recip();
        Ok(Self {
            inverse: invn(&products.map(|r| r.to_vec())),
            products,
            s: v[0],
            independent: [v[0], o(1), o(2), o(3), o(4), tops],
            born,
            top_mass: R::parse(&event.top_mass),
        })
    }
}

/// A monomial: powers of `x_j = 2 k.p_j` (4 bits each), of `k.k` beyond four dimensions
/// (bits 16-19), of `y_j = 2 l.p_j` (20-35), of `l.l` (36-39), and a tag from bit 40 on:
/// power of `D_s` plus 3 times a number that depends on the kind of graph.
type Monomial = u64;
type Poly = FastMap<Monomial, R>;

const K_SQUARE: u64 = 1 << 16;
const L_SQUARE: u64 = 1 << 36;

fn x(j: usize) -> u64 {
    1 << (4 * j)
}

fn y(j: usize) -> u64 {
    1 << (20 + 4 * j)
}

fn tag(t: u64) -> u64 {
    t << 40
}

fn times(a: &[(Monomial, R)], b: &[(Monomial, R)]) -> Vec<(Monomial, R)> {
    let mut out = Poly::default();
    for (k, x) in a {
        for (l, y) in b {
            *out.entry(k + l).or_insert(Z) += *x * *y;
        }
    }
    out.into_iter().filter(|x| !x.1.is0()).collect()
}

fn power(a: &[(Monomial, R)], n: u32) -> Vec<(Monomial, R)> {
    (0..n).fold(vec![(0, R::i(1))], |p, _| times(&p, a))
}

/// Forms for the recorded variables, the same for all graphs.
struct Substitutions {
    k_square: Vec<(Monomial, R)>,
    l_square: Vec<(Monomial, R)>,
    /// `2 k.l` in four dimensions.
    k_l: Vec<(Monomial, R)>,
    /// Transverse products 1 to 10; the first entry is 1.
    transverse: Vec<Vec<(Monomial, R)>>,
}

impl Substitutions {
    fn new(external: &Externals) -> Self {
        let one = R::i(1);
        let inverse_s = external.s.recip();
        let product = |u: fn(usize) -> u64, v: fn(usize) -> u64| -> Vec<(Monomial, R)> {
            let mut out = Poly::default();
            for i in 0..4 {
                for j in 0..4 {
                    *out.entry(u(i) + v(j)).or_insert(Z) += external.inverse[i][j];
                }
            }
            out.into_iter().collect()
        };
        let transverse = |u: fn(usize) -> u64, v: fn(usize) -> u64| -> Vec<(Monomial, R)> {
            let mut out: Poly = product(u, v).into_iter().collect();
            *out.entry(u(0) + v(1)).or_insert(Z) -= inverse_s;
            *out.entry(u(1) + v(0)).or_insert(Z) -= inverse_s;
            out.into_iter().collect()
        };
        let g = &external.products;
        let with_top = |u: fn(usize) -> u64, j: usize| {
            vec![(u(j), one), (u(0), -(g[1][j] * inverse_s)), (u(1), -(g[0][j] * inverse_s))]
        };
        let tops = |i: usize, j: usize| {
            vec![(0, g[i][j] - (g[0][i] * g[1][j] + g[1][i] * g[0][j]) * inverse_s)]
        };
        let half = |p: Vec<(Monomial, R)>, beyond: u64| {
            p.into_iter().map(|t| (t.0, t.1.mul2(-1))).chain([(beyond, one)]).collect()
        };
        Self {
            k_square: half(product(x, x), K_SQUARE),
            l_square: half(product(y, y), L_SQUARE),
            k_l: product(x, y),
            transverse: vec![
                vec![(0, one)],
                transverse(x, x),
                transverse(x, y),
                transverse(y, y),
                with_top(x, 2),
                with_top(x, 3),
                with_top(y, 2),
                with_top(y, 3),
                tops(2, 2),
                tops(2, 3),
                tops(3, 3),
            ],
        }
    }

    /// `(2 k.l)^n`. Odd powers of the part beyond four dimensions average to zero; the tag
    /// counts pairs of it.
    fn k_l_power(&self, n: u32) -> Vec<(Monomial, R)> {
        let mut out = vec![];
        let mut binomial = 1i64;
        for q in 0..=n {
            if q % 2 == 0 {
                assert!(q <= 4, "power of k.l");
                let pairs = q as u64 / 2;
                let factor = R::i(binomial << q);
                let beyond = tag(3 * pairs) + (K_SQUARE + L_SQUARE) * pairs;
                out.extend(power(&self.k_l, n - q).into_iter().map(|t| (t.0 + beyond, t.1 * factor)));
            }
            binomial = binomial * (n - q) as i64 / (q + 1) as i64;
        }
        out
    }

    /// Product of the loop products and transverse factors of a recorded head.
    fn head(&self, kind: &Kind, head: u64) -> Vec<(Monomial, R)> {
        let f = |i: u32| head >> (3 * i) & 7;
        let loops = match kind {
            Kind::Insertion { .. } => {
                assert!(f(1) == 0 && f(2) == 0, "products of the bubble momentum are left");
                vec![(K_SQUARE * f(0), R::i(1))]
            }
            Kind::Propagator { .. } => {
                vec![(K_SQUARE * f(0) + L_SQUARE * f(2) + tag(3 * f(1)), R::i(1))]
            }
            Kind::Product { .. } => times(
                &times(&power(&self.k_square, f(0) as u32), &self.k_l_power(f(1) as u32)),
                &power(&self.l_square, f(2) as u32),
            ),
        };
        let [a, b] = [51, 55].map(|place| &self.transverse[(head >> place & 15) as usize]);
        times(&loops, &times(a, b))
    }
}


/// The same integral for all routings: the smallest list over reflection, order and origin.
/// Also the place of every line in it. A host keeps its first line.
fn shape(lines: &[Line], host: bool) -> (Vec<Line>, Vec<usize>) {
    let mut best: Option<(Vec<(i64, [i64; 4])>, Vec<usize>)> = None;
    for origin in 0..if host { 1 } else { lines.len() } {
        for sign in [1, -1] {
            let shifted = lines.iter().enumerate().map(|(i, line)| {
                let q = std::array::from_fn(|j| sign * (line.1[j] - lines[origin].1[j]));
                ((line.0, q), i)
            });
            let mut shifted: Vec<((i64, [i64; 4]), usize)> = shifted.collect();
            shifted[host as usize..].sort();
            let mut places = vec![0; lines.len()];
            for (place, (_, i)) in shifted.iter().enumerate() {
                places[*i] = place;
            }
            let list: Vec<_> = shifted.into_iter().map(|x| x.0).collect();
            if best.as_ref().is_none_or(|b| list < b.0) {
                best = Some((list, places));
            }
        }
    }
    let (list, places) = best.expect("a factor has lines");
    (list.into_iter().map(|(m, q)| Line(m, q)).collect(), places)
}

fn cayley(external: &Externals, lines: &[Line]) -> Vec<Vec<R>> {
    let entry = |a: &Line, b: &Line| {
        R::i(a.0 + b.0) - square(&external.products, &std::array::from_fn(|i| a.1[i] - b.1[i]))
    };
    lines.iter().map(|a| lines.iter().map(|b| entry(a, b)).collect()).collect()
}

/// `f(0), ..., f(count - 1)` on several threads, in order.
fn parallel<T: Send>(count: usize, threads: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let next = AtomicUsize::new(0);
    let all: Mutex<Vec<(usize, T)>> = Mutex::new(Vec::with_capacity(count));
    let work = || {
        loop {
            let i = next.fetch_add(1, Ordering::Relaxed);
            if i >= count {
                break;
            }
            let value = f(i);
            all.lock().expect("no panic").push((i, value));
        }
    };
    std::thread::scope(|scope| {
        for _ in 1..threads.clamp(1, count.max(1)) {
            scope.spawn(work);
        }
        work();
    });
    let mut all = all.into_inner().expect("no panic");
    all.sort_by_key(|x| x.0);
    all.into_iter().map(|x| x.1).collect()
}

fn size(x: &C) -> f64 {
    x.re.f().abs().max(x.im.f().abs())
}

/// Precision of sums, relative to their largest term.
fn rounding(x: f64) -> f64 {
    x * 2f64.powi(-240)
}

/// Coefficients of `eps^-4 ...` of the polynomial through the first `count` points.
fn laurent(eps: &[R], values: &[C], count: usize) -> Vec<C> {
    let scaled = values.iter().zip(eps).take(count).map(|(v, e)| v.s(*e * *e * *e * *e));
    let mut differences: Vec<C> = scaled.collect();
    for k in 1..count {
        for i in (k..count).rev() {
            differences[i] = (differences[i] - differences[i - 1]).s((eps[i] - eps[i - k]).recip());
        }
    }
    let mut out: Vec<C> = vec![];
    for i in (0..count).rev() {
        let mut next = vec![CZ; out.len() + 1];
        for (j, c) in out.iter().enumerate() {
            next[j + 1] += *c;
            next[j] -= c.s(eps[i]);
        }
        next[0] += differences[i];
        out = next;
    }
    out
}

/// A number and its error at every eps.
type AtPoints = Vec<(C, f64)>;
/// Averages of a factor: for every eps and power of the square beyond four dimensions, by
/// monomial.
type Moments = Vec<Vec<FastMap<u32, (C, f64)>>>;

/// A factor with the routing of a graph: shape, places of the lines, lines.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord)]
struct Factor {
    host: bool,
    shape: Vec<(i64, [i64; 4])>,
    places: Vec<usize>,
    shifts: Vec<[i64; 4]>,
}

/// Highest degree in `2 k.p_j` and highest power of the square that occur.
type Degrees = (usize, usize);

struct Evaluation<'a> {
    package: &'a Package,
    external: Externals,
    eps: Vec<R>,
    threads: usize,
}

impl Package {
    /// All graphs at an event.
    pub fn evaluate(&self, event: &Event, options: &Options) -> Result<(Vec<Value>, Timing), String> {
        let step = R::parse(&options.eps_step);
        let eps = (1..=POINTS as i64 / 2).flat_map(|k| [step * R::i(k), step * R::i(-k)]);
        let evaluation = Evaluation {
            package: self,
            external: Externals::new(event)?,
            eps: eps.collect(),
            threads: options.threads.max(1),
        };
        evaluation.run(options)
    }
}

impl Evaluation<'_> {
    fn dimension(&self, e: usize) -> R {
        R::i(4) - self.eps[e].mul2(1)
    }

    fn run(&self, options: &Options) -> Result<(Vec<Value>, Timing), String> {
        let mut timing = Timing::default();
        let begin = Instant::now();
        let graphs = &self.package.index.graphs;
        let polynomials = self.polynomials()?;
        timing.numerators = begin.elapsed().as_secs_f64();

        let begin = Instant::now();
        let mut shapes: BTreeMap<(bool, Vec<(i64, [i64; 4])>), Degrees> = BTreeMap::new();
        let mut factors: BTreeMap<Factor, Degrees> = BTreeMap::new();
        let mut of_graph: Vec<Vec<Factor>> = vec![];
        for (graph, parts) in graphs.iter().zip(&polynomials) {
            let mut mine = vec![];
            let degree = |powers: u64| (0..4).map(|i| (powers >> (4 * i) & 15) as usize).sum::<usize>();
            let mut degrees = [(0, 0); 2];
            for k in parts.iter().flatten().flat_map(|p| p.keys()) {
                for (d, shift) in degrees.iter_mut().zip([0, 20]) {
                    let k = k >> shift;
                    *d = (d.0.max(degree(k & 0xffff)), d.1.max((k >> 16 & 15) as usize));
                }
            }
            let (lines, host): (Vec<&Vec<Line>>, bool) = match &graph.kind {
                Kind::Product { first, second } => (vec![first, second], false),
                Kind::Insertion { host, .. } => (vec![host], true),
                Kind::Propagator { .. } => (vec![], false),
            };
            for (lines, (degree, square)) in lines.into_iter().zip(degrees) {
                let (list, places) = shape(lines, host);
                let list: Vec<_> = list.into_iter().map(|l| (l.0, l.1)).collect();
                let need = shapes.entry((host, list.clone())).or_default();
                let wanted = if host { (degree, square) } else { (degree + square, 0) };
                *need = (need.0.max(wanted.0), need.1.max(wanted.1));
                let factor = Factor { host, shape: list, places, shifts: lines.iter().map(|l| l.1).collect() };
                let need = factors.entry(factor.clone()).or_default();
                *need = (need.0.max(degree), need.1.max(square));
                mine.push(factor);
            }
            of_graph.push(mine);
        }
        let shapes: Vec<_> = shapes.into_iter().collect();
        let integrals = self.integrals(&shapes, options.second_calculation)?;
        timing.integrals = begin.elapsed().as_secs_f64();

        let begin = Instant::now();
        let factors: Vec<(Factor, Degrees)> = factors.into_iter().collect();
        let moments = parallel(factors.len(), self.threads, |i| {
            let (factor, need) = &factors[i];
            let place = shapes.iter().position(|s| s.0.0 == factor.host && s.0.1 == factor.shape);
            let place = place.expect("every factor has a shape");
            self.moments(factor, *need, shapes[place].1, &integrals[place])
        });
        let number: BTreeMap<&Factor, usize> = factors.iter().enumerate().map(|(i, f)| (&f.0, i)).collect();
        timing.averages = begin.elapsed().as_secs_f64();

        let begin = Instant::now();
        let pi = pi() * pi() * R::i(16);
        let unit = R::i(2) / (pi * pi * self.external.top_mass * self.external.top_mass);
        let units: Vec<R> = self.eps.iter().map(|e| exp(*e * egamma().mul2(1)) * unit).collect();
        let bubbles: Vec<Vec<R>> = (0..POINTS).map(|e| self.bubbles(e)).collect();
        let values = parallel(graphs.len(), self.threads, |i| {
            let moments: Vec<&Moments> = of_graph[i].iter().map(|f| &moments[number[f]]).collect();
            let at_points = polynomials[i].iter().map(|orders| {
                [0, 1].map(|order| match graphs[i].kind {
                    Kind::Propagator { sign, powers } => self.propagator(&orders[order], sign, powers, &units),
                    _ => self.sum(&graphs[i], &orders[order], &moments, &bubbles, &units),
                })
            });
            self.series(&graphs[i], &at_points.collect::<Vec<_>>())
        });
        timing.sums = begin.elapsed().as_secs_f64();
        Ok((values.into_iter().flatten().collect(), timing))
    }

    /// The numerators: for every graph and colour structure both Born orders.
    fn polynomials(&self) -> Result<Vec<Vec<[Poly; 2]>>, String> {
        let external = &self.external;
        let substitutions = Substitutions::new(external);
        let mut powers = vec![vec![R::i(1); 8]; 6];
        for (row, x) in powers.iter_mut().zip(external.independent) {
            for n in 1..8 {
                row[n] = row[n - 1] * x;
            }
        }
        let monomial = |key: u32| (0..6).fold(R::i(1), |p, i| match key >> (3 * i) & 7 {
            0 => p,
            n => p * powers[i as usize][n as usize],
        });
        let monomials: Mutex<FastMap<u32, R>> = Mutex::default();
        let known: Mutex<HashMap<(u8, u64), Arc<Vec<(Monomial, R)>>>> = Mutex::default();
        let graphs = &self.package.index.graphs;
        let one = |graph: &Graph| -> Result<Vec<[Poly; 2]>, String> {
            // Numerators are recorded with a factor 2^6.
            let mut tree = R::i(64);
            for Line(mass, q) in &graph.trees {
                tree = tree * (square(&external.products, q) - R::i(*mass));
            }
            if tree.is0() {
                return Err(format!("{}: a tree propagator vanishes at this point", graph.name));
            }
            let tree = tree.recip();
            let mut mine: FastMap<u32, R> = FastMap::default();
            let structures = (0..graph.tables.len()).map(|structure| {
                let mut sum: FastMap<u64, [R; 2]> = FastMap::default();
                for (born, part) in self.package.parts(graph, structure)?.iter().enumerate() {
                    let factor = part.factor * external.born[born] * tree;
                    for head in &part.heads {
                        let mut s = Z;
                        for term in head.terms.chunks_exact(8) {
                            let word = |b: &[u8]| u32::from_le_bytes(b.try_into().expect("four bytes"));
                            let (powers, x) = (word(&term[..4]), word(&term[4..]) as i32);
                            let value = *mine.entry(powers).or_insert_with(|| {
                                *monomials.lock().expect("no panic").entry(powers).or_insert_with(|| monomial(powers))
                            });
                            s += value * R::i(x as i64);
                        }
                        if s.is0() {
                            continue;
                        }
                        let s = s * factor;
                        let entry = sum.entry(head.key).or_insert([Z; 2]);
                        match (self.package.index.channel, born) {
                            (Channel::Quarks, _) | (_, 0..=2) => entry[0] += s,
                            (_, 3..=5) => entry[1] += s,
                            _ => {
                                entry[0] += s;
                                entry[1] -= s;
                            }
                        }
                    }
                }
                Ok(self.expanded(graph, sum, &substitutions, &known))
            });
            structures.collect()
        };
        parallel(graphs.len(), self.threads, |i| one(&graphs[i])).into_iter().collect()
    }

    fn expanded(
        &self,
        graph: &Graph,
        sum: FastMap<u64, [R; 2]>,
        substitutions: &Substitutions,
        known: &Mutex<HashMap<(u8, u64), Arc<Vec<(Monomial, R)>>>>,
    ) -> [Poly; 2] {
        let mut out = [Poly::default(), Poly::default()];
        let kind = match graph.kind {
            Kind::Product { .. } => 0,
            Kind::Insertion { .. } => 1,
            Kind::Propagator { .. } => 2,
        };
        for (head, values) in sum {
            // Loop products and transverse factors only.
            let place = (kind, head & 0x1ff | head & 255 << 51);
            let found = known.lock().expect("no panic").get(&place).cloned();
            let form = found.unwrap_or_else(|| {
                let form = Arc::new(substitutions.head(&graph.kind, head));
                known.lock().expect("no panic").insert(place, form.clone());
                form
            });
            let mut base = tag(head >> 59 & 3);
            for j in 0..4 {
                base += (head >> (9 + 3 * j) & 7) << (4 * j);
                base += (head >> (21 + 3 * j) & 7) << (20 + 4 * j);
            }
            for (monomial, factor) in form.iter() {
                for (out, value) in out.iter_mut().zip(&values) {
                    if !value.is0() {
                        *out.entry(base + monomial).or_insert(Z) += *value * *factor;
                    }
                }
            }
        }
        if let Kind::Insertion { sign, .. } = graph.kind {
            // Average over the bubble; the tag is now the power of D_s plus 3 (4 rank + pairs).
            for p in &mut out {
                let mut next = Poly::default();
                for (k, value) in p.iter() {
                    let powers: [u8; 4] = std::array::from_fn(|i| (k >> (20 + 4 * i) & 15) as u8);
                    let rank = powers.iter().sum::<u8>() as u64;
                    let rest = k & !(0xffff << 20);
                    for (monomial, pairs, factor) in bubble(&self.external, &powers, sign) {
                        let pairs = pairs as u64;
                        let k = rest + monomial + K_SQUARE * pairs + tag(3 * (4 * rank + pairs));
                        *next.entry(k).or_insert(Z) += *value * factor;
                    }
                }
                *p = next;
            }
        }
        out.iter_mut().for_each(|p| p.retain(|_, x| !x.is0()));
        out
    }

    /// Tables of integrals, for every shape and eps, and their errors.
    fn integrals(
        &self,
        shapes: &[((bool, Vec<(i64, [i64; 4])>), Degrees)],
        second: bool,
    ) -> Result<Vec<Vec<HashMap<IntegralKey, (C, f64)>>>, String> {
        let first_setting = Set { n: 210, start: 7, match4: 1 };
        let second_setting = Set { n: 235, start: 5, match4: 1 };
        let one = |job: usize, set: Set| -> Result<Tab, String> {
            let ((host_, lines), (degree, square)) = &shapes[job / POINTS];
            let lines: Vec<Line> = lines.iter().map(|l| Line(l.0, l.1)).collect();
            let y = cayley(&self.external, &lines);
            let e = job % POINTS;
            let d = self.dimension(e);
            let table = if *host_ {
                let shift = square.max(&1) - 1;
                let low = R::i(2 - *square as i64) + self.eps[e];
                host(&y, d - R::i(2 * shift as i64), low, shift + degree, set)
            } else {
                plain(&y, d, *degree, set)
            };
            table.map_err(|e| format!("one-loop integral {lines:?}: {e}"))
        };
        let tables = parallel(shapes.len() * POINTS, self.threads, |job| {
            let first = one(job, first_setting)?;
            let other = if second { Some(one(job, second_setting)?) } else { None };
            let with_error = first.into_iter().map(|(k, x)| {
                let own = size(&x) * 2f64.powi(-235);
                let change = other.as_ref().map_or(0.0, |t| 10.0 * size(&(x - t[&k])));
                (k, (x, own + change))
            });
            Ok(with_error.collect::<HashMap<_, _>>())
        });
        let mut tables = tables.into_iter();
        shapes.iter().map(|_| tables.by_ref().take(POINTS).collect()).collect()
    }

    fn moments(
        &self,
        factor: &Factor,
        need: Degrees,
        calculated: Degrees,
        integrals: &[HashMap<IntegralKey, (C, f64)>],
    ) -> Moments {
        let lines: Vec<Line> = factor.shifts.iter().map(|q| Line(0, *q)).collect();
        let averages = averages(&self.external, &lines, need.0, factor.host);
        let factorial = |n: u8| (1..=n as i64).product::<i64>();
        let count = lines.len();
        let at = |e: usize, square: usize| {
            let beyond = self.dimension(e).mul2(-1) - R::i(2);
            // Average of a power of the square beyond four dimensions.
            let phase = (0..if factor.host { 0 } else { square })
                .fold(R::i(1), |p, j| -(p * (beyond + R::i(j as i64))));
            let integral = |powers: &[u8; 4], pairs: u8| -> (C, f64) {
                let total = powers.iter().sum::<u8>() as usize + pairs as usize;
                let gammas = R::i(powers.iter().map(|p| factorial(*p)).product());
                let mut raised = [0u8; 4];
                let (key, factor) = if factor.host {
                    for q in 1..count {
                        raised[factor.places[q] - 1] = 1 + powers[q - 1];
                    }
                    let shift = calculated.1.max(1) - 1;
                    (((shift + total) as u8, (calculated.1 - square) as i8, raised), gammas)
                } else {
                    for q in 0..count {
                        raised[factor.places[q]] = 1 + powers[q];
                    }
                    (((total + square) as u8, 0, raised), gammas * phase)
                };
                let (value, error) = integrals[e][&key];
                (value.s(factor), error * factor.f().abs())
            };
            let mut known: FastMap<u64, (C, f64)> = FastMap::default();
            let all = averages.iter().map(|(monomial, terms)| {
                let (mut sum, mut error) = (CZ, 0.0);
                for (powers, pairs, x) in terms {
                    let place = key(powers) as u64 | (*pairs as u64) << 16;
                    let z = *known.entry(place).or_insert_with(|| integral(powers, *pairs));
                    sum += z.0.s(*x);
                    error += x.f().abs() * (z.1 + rounding(size(&z.0)));
                }
                (key(monomial) as u32, (sum, error))
            });
            all.collect::<FastMap<u32, (C, f64)>>()
        };
        (0..POINTS).map(|e| (0..=need.1).map(|square| at(e, square)).collect()).collect()
    }

    /// The massless bubble by rank and number of pairs.
    fn bubbles(&self, e: usize) -> Vec<R> {
        let one = |place: i64| {
            let (rank, pairs) = (place / 4, place % 4);
            if 2 * pairs > rank {
                return Z;
            }
            let d = self.dimension(e).mul2(-1) + R::i(rank - pairs);
            let (a, b) = (R::i(1), R::i(1 + rank - 2 * pairs));
            let g = gamma(d - a) * gamma(d - b) * gamma(a + b - d) / gamma(d.mul2(1) - a - b);
            if pairs % 2 == 1 { -g } else { g }
        };
        (0..32).map(one).collect()
    }

    /// Products and insertions.
    fn sum(&self, graph: &Graph, p: &Poly, moments: &[&Moments], bubbles: &[Vec<R>], units: &[R]) -> AtPoints {
        let (inserted, lines) = match &graph.kind {
            Kind::Insertion { host, .. } => (true, host.len() + 3),
            Kind::Product { first, second } => (false, first.len() + second.len()),
            Kind::Propagator { .. } => unreachable!("propagators have their own sum"),
        };
        let mut terms: Vec<(u64, R)> = p.iter().map(|t| (*t.0, *t.1)).collect();
        // Terms with the same first factor stand together.
        terms.sort_unstable_by_key(|t| (t.0 >> 40, t.0 & 0xfffff, t.0));
        let one = |e: usize| {
            let d = self.dimension(e);
            let beyond = d - R::i(4);
            let (mut total, mut error) = (CZ, 0.0);
            for group in terms.chunk_by(|a, b| a.0 >> 40 == b.0 >> 40 && a.0 & 0xfffff == b.0 & 0xfffff) {
                let (mut sum, mut sum_error) = (CZ, 0.0);
                for (k, x) in group {
                    if inserted {
                        sum.re += *x;
                        sum_error += rounding(x.f().abs());
                    } else {
                        let (square, monomial) = ((k >> 36 & 15) as usize, (k >> 20 & 0xffff) as u32);
                        let (value, error) = moments[1][e][square][&monomial];
                        sum += value.s(*x);
                        sum_error += x.f().abs() * (error + rounding(size(&value)));
                    }
                }
                let head = group[0].0;
                let (square, monomial) = ((head >> 16 & 15) as usize, (head & 0xffff) as u32);
                let (spin, rest) = (head >> 40 & 255, 3);
                let mut factor = (0..spin % rest).fold(R::i(1), |f, _| f * d);
                factor = match (inserted, spin / rest) {
                    (true, n) => factor * bubbles[e][n as usize],
                    (false, 0) => factor,
                    (false, 1) => factor * beyond.recip(),
                    (false, _) => factor * R::i(3) / (beyond * (beyond + R::i(2))),
                };
                let (mut value, value_error) = moments[0][e][square][&monomial];
                if inserted && square % 2 == 1 {
                    value = -value;
                }
                error += factor.f().abs() * (size(&sum) * value_error + sum_error * size(&value));
                total += (sum * value).s(factor);
            }
            let unit = if lines % 2 == 1 { -units[e] } else { units[e] };
            (total.s(unit), error * unit.f().abs())
        };
        (0..POINTS).map(one).collect()
    }

    /// Massless propagators by Gamma functions.
    fn propagator(&self, p: &Poly, sign: i64, powers: [i8; 5], units: &[R]) -> AtPoints {
        let g = &self.external.products;
        let s = self.external.s;
        let along: [R; 4] = std::array::from_fn(|j| (g[j][0] + g[j][1]) * R::i(sign) / (s * R::i(2)));
        let total: i64 = powers.iter().map(|x| *x as i64).sum();
        let mut sums: [[BTreeMap<u32, R>; 2]; 3] = Default::default();
        for (k, x) in p {
            let t = k >> 40;
            let four = |shift: u32| std::array::from_fn(|i| (k >> (shift + 4 * i as u32) & 15) as u8);
            let average: [Q; 2] = aver(
                g,
                s,
                &along,
                four(0),
                four(20),
                (k >> 16 & 15) as u32,
                (t / 3) as u32,
                (k >> 36 & 15) as u32,
            );
            for (out, part) in sums[(t % 3) as usize].iter_mut().zip(&average) {
                for (m, y) in part {
                    *out.entry(*m).or_insert(Z) += *y * *x;
                }
            }
        }
        let scale = (0..(4 - total).abs()).fold(R::i(1), |p, _| p * -s);
        let scale = if total > 4 { scale.recip() } else { scale };
        let log = ln(s);
        let one = |e: usize| {
            let d = self.dimension(e);
            let perpendicular = (d - R::i(1)).recip();
            let mut integral = Prop::new(d, false);
            let (mut sum, mut largest) = (Z, 0.0);
            let mut spin = R::i(1);
            for parts in &sums {
                for (part, factor) in parts.iter().zip([spin, spin * perpendicular]) {
                    for (m, x) in part {
                        let index = std::array::from_fn(|i| powers[i] - (m >> (3 * i) & 7) as i8);
                        let term = *x * factor * integral.f(index);
                        largest += term.f().abs();
                        sum += term;
                    }
                }
                spin = spin * d;
            }
            let two = self.eps[e].mul2(1);
            let unit = scale * exp(-(two * log)) * units[e];
            let unit = if total % 2 == 1 { -unit } else { unit };
            (cis(two * pi()).s(sum * unit), largest * unit.f().abs() * 2f64.powi(-200))
        };
        (0..POINTS).map(one).collect()
    }

    /// Colour and Laurent series.
    fn series(&self, graph: &Graph, structures: &[[AtPoints; 2]]) -> Vec<Value> {
        let mut lines: BTreeMap<(i32, usize), AtPoints> = BTreeMap::new();
        for (colour, orders) in graph.colour.iter().zip(structures) {
            for (order, (colour, values)) in colour.iter().zip(orders).enumerate() {
                for (power, x) in colour {
                    let x = R::parse(x);
                    let line = lines.entry((*power, order)).or_insert_with(|| vec![(CZ, 0.0); POINTS]);
                    for (sum, value) in line.iter_mut().zip(values) {
                        sum.0 += value.0.s(x);
                        sum.1 += value.1 * x.f().abs();
                    }
                }
            }
        }
        // What an error of one value does to the coefficients.
        let weights: Vec<Vec<f64>> = (0..POINTS)
            .map(|i| {
                let mut unit = vec![CZ; POINTS];
                unit[i] = C::r(R::i(1));
                laurent(&self.eps, &unit, POINTS)[..ORDERS].iter().map(size).collect()
            })
            .collect();
        let line = |((power_of_n, born_order), points): ((i32, usize), AtPoints)| {
            let values: Vec<C> = points.iter().map(|p| p.0).collect();
            let given = laurent(&self.eps, &values, POINTS);
            let test = laurent(&self.eps, &values, POINTS - 2);
            let error = |k: usize| {
                let inherited: f64 = points.iter().zip(&weights).map(|(p, w)| p.1 * w[k]).sum();
                inherited + size(&(given[k] - test[k]))
            };
            Value {
                graph: graph.name.clone(),
                top_loops: graph.top_loops,
                light_loops: graph.light_loops,
                power_of_n,
                born_order,
                values: std::array::from_fn(|k| given[k]),
                errors: std::array::from_fn(error),
            }
        };
        lines.into_iter().map(line).collect()
    }
}

/// Steps of two in the dimension, power of the host line, powers of the others.
type IntegralKey = (u8, i8, [u8; 4]);
