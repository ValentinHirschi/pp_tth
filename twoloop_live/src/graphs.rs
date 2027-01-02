//! Stored numerators of the two-loop graphs of `q qbar -> t tbar H`, from the list of their
//! edges: Feynman rules, colour, Born projection, and the map to the lines of a family.
//!
//! Graphs may have closed fermion loops of any number and mass, ghost loops and four-gluon
//! vertices. Feynman gauge, closed loops with the factor -1, `tr 1 = 4`. All couplings and the
//! factor `i/(16 pi^2)` of every loop are left out; the word belongs to the real part of
//! `<Born|graph>`, as the other stored numerators do.
//!
//! This is needed once for every graph, to store its numerator.
use crate::colour::{self, InN};
use crate::error::{Error, Result};
use crate::kinematics::Placement;
use crate::traces::{DIMENSION, EXTERNAL, MOST_PRODUCTS, Poly, Sum, TRANSVERSE, Traces, Variables, Vector, add_to};
use rug::{Integer, Rational};
use serde::Deserialize;
use std::collections::{BTreeMap, BTreeSet};

const GLUON: i64 = 21;
const GHOST: i64 = 9000005;
const TOP: i64 = 6;
/// Lorentz index of the gluon of the Born graph. The others are numbers of edges.
const BORN: usize = 40;

/// An edge as the lists of graphs give it: momentum from `source` to `target`.
#[derive(Debug, Clone, Deserialize)]
pub struct Edge {
    pub edge: usize,
    pub pdg: i64,
    pub source: usize,
    pub target: usize,
    pub coeff: Vector,
    pub mass: String,
}

#[derive(Debug, Clone, Deserialize)]
pub struct FermionLine {
    pub edges: Vec<usize>,
    pub external: Vec<usize>,
}

/// A graph of a list (`routes`).
#[derive(Debug, Clone, Deserialize)]
pub struct Graph {
    pub name: String,
    pub edges: Vec<Edge>,
    /// Vertices of `p1, p2, t, tbar, H`.
    pub external_vertices: [usize; 5],
    pub fermions: Vec<FermionLine>,
    /// Ends in `AutG(n)`, `n` the order of the symmetry group.
    pub weight: String,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Letter {
    Index(usize),
    /// Slashed vector plus mass.
    Line(Vector, i32),
}

/// One term of the product of gluon and ghost vertices.
#[derive(Clone, Default)]
struct Tensor {
    metrics: Vec<(usize, usize)>,
    momenta: Vec<(Vector, usize)>,
    /// Number of the colour structure and sign.
    colour: usize,
    sign: i64,
}

fn negative(v: &Vector) -> Vector {
    v.map(|x| -x)
}

fn plus(a: &Vector, b: &Vector) -> Vector {
    std::array::from_fn(|i| a[i] + b[i])
}

/// Overall sign of a momentum taken out.
fn oriented(v: &Vector) -> Vector {
    let sign = v.iter().find(|x| **x != 0).map_or(1, |x| x.signum());
    v.map(|x| x * sign)
}

/// The loop momenta of a graph in those of a family.
struct LoopMap([Vector; 2]);

impl LoopMap {
    fn apply(&self, v: &Vector) -> Vector {
        std::array::from_fn(|i| {
            v[0] * self.0[0][i] + v[1] * self.0[1][i] + if i > 1 { v[i] } else { 0 }
        })
    }

    /// The first map that sends every line of `from` to a line of `to`.
    fn find(from: &[(bool, Vector)], to: &[(bool, Vector)]) -> Option<LoopMap> {
        let known: BTreeSet<(bool, Vector)> = to.iter().map(|l| (l.0, oriented(&l.1))).collect();
        let minor = |a: &Vector, b: &Vector| a[0] * b[1] - a[1] * b[0];
        let (u, v) = from.iter().find_map(|u| {
            from.iter().find(|v| minor(&u.1, &v.1).abs() == 1).map(|v| (u, v))
        })?;
        let determinant = minor(&u.1, &v.1);
        for x in to.iter().filter(|x| x.0 == u.0) {
            for y in to.iter().filter(|y| y.0 == v.0 && minor(&x.1, &y.1).abs() == 1) {
                for (s, t) in [(1, 1), (1, -1), (-1, 1), (-1, -1)] {
                    let outside = |w: &Vector, i: usize| if i > 1 { w[i] } else { 0 };
                    let a: Vector = std::array::from_fn(|i| s * x.1[i] - outside(&u.1, i));
                    let b: Vector = std::array::from_fn(|i| t * y.1[i] - outside(&v.1, i));
                    let map = LoopMap([
                        std::array::from_fn(|i| (v.1[1] * a[i] - u.1[1] * b[i]) / determinant),
                        std::array::from_fn(|i| (u.1[0] * b[i] - v.1[0] * a[i]) / determinant),
                    ]);
                    if from.iter().all(|l| known.contains(&(l.0, oriented(&map.apply(&l.1))))) {
                        return Some(map);
                    }
                }
            }
        }
        None
    }
}

/// The word of one graph with one power of N.
pub struct Word {
    /// Powers of the lines of the family.
    powers: [i32; 11],
    /// Denominators without a loop momentum: masses as bits, momenta.
    trees: (i64, Vec<[i64; 4]>),
    factor: Rational,
    /// For both places of the Higgs boson on the top line of the Born graph: behind the gluon
    /// as seen from the antitop, and before it.
    born: [Poly; 2],
}

impl Graph {
    fn wrong(&self, why: &str) -> Error {
        Error::Data(format!("graph {}: {why}", self.name))
    }

    fn is_fermion(edge: &Edge) -> bool {
        (1..=TOP).contains(&edge.pdg.abs())
    }

    /// Start, end and momentum in the direction of the fermion or ghost number.
    fn flow(edge: &Edge) -> (usize, usize, Vector) {
        if edge.pdg > 0 {
            (edge.source, edge.target, edge.coeff)
        } else {
            (edge.target, edge.source, negative(&edge.coeff))
        }
    }

    fn check_momenta(&self) -> Result<()> {
        let external: [Vector; 5] =
            [[0, 0, 1, 0, 0, 0], [0, 0, 0, 1, 0, 0], [0, 0, 0, 0, -1, 0], [0, 0, 0, 0, 0, -1], [0, 0, -1, -1, 1, 1]];
        let mut balance: BTreeMap<usize, Vector> = BTreeMap::new();
        let mut put = |vertex: usize, v: &Vector| {
            let entry = balance.entry(vertex).or_default();
            *entry = plus(entry, v);
        };
        for (vertex, v) in self.external_vertices.iter().zip(&external) {
            put(*vertex, v);
        }
        for edge in &self.edges {
            put(edge.source, &negative(&edge.coeff));
            put(edge.target, &edge.coeff);
        }
        if balance.values().any(|v| *v != [0; 6]) {
            return Err(self.wrong("momentum is not conserved"));
        }
        Ok(())
    }

    /// The letters of a fermion line against its flow, from vertex `to` back to `from`. A
    /// closed line has `to = None`. The power of `i` of its vertices and propagators is added.
    fn line(&self, from: usize, to: Option<usize>, edges: &[usize], power: &mut u32) -> Result<Vec<Letter>> {
        let mut vertex = from;
        let mut letters = vec![];
        let mut left: Vec<&Edge> = self.edges.iter().filter(|e| edges.contains(&e.edge)).collect();
        loop {
            if vertex == self.external_vertices[4] {
                *power += 3;
            } else {
                let at = |e: &&Edge| e.pdg == GLUON && (e.source == vertex || e.target == vertex);
                let gluons: Vec<&Edge> = self.edges.iter().filter(at).collect();
                let [gluon] = gluons[..] else {
                    return Err(self.wrong("a fermion vertex needs one gluon"));
                };
                letters.push(Letter::Index(gluon.edge));
                *power += 1;
            }
            if Some(vertex) == to {
                break;
            }
            let next = left.iter().position(|e| Self::flow(e).0 == vertex);
            let edge = left.remove(next.ok_or_else(|| self.wrong("a fermion line stops"))?);
            let (_, end, momentum) = Self::flow(edge);
            letters.push(Letter::Line(momentum, (edge.mass == "top") as i32));
            *power += 1;
            vertex = end;
            if to.is_none() && vertex == from {
                break;
            }
        }
        if !left.is_empty() {
            return Err(self.wrong("edges of a fermion line are left"));
        }
        letters.reverse();
        Ok(letters)
    }

    /// Gluon and ghost vertices: terms and structure constants, one list of these for every
    /// colour structure of a four-gluon vertex.
    fn vertices(&self, on_lines: &BTreeSet<usize>, power: &mut u32) -> Result<(Vec<Tensor>, Vec<Vec<[u16; 3]>>)> {
        let mut terms = vec![Tensor { sign: 1, ..Default::default() }];
        let mut structure: Vec<Vec<[u16; 3]>> = vec![vec![]];
        let all: BTreeSet<usize> = self.edges.iter().flat_map(|e| [e.source, e.target]).collect();
        for &vertex in all.difference(on_lines) {
            let at = |e: &&Edge| e.source == vertex || e.target == vertex;
            let incoming = |e: &Edge| if e.target == vertex { e.coeff } else { negative(&e.coeff) };
            let gluons: Vec<&Edge> = self.edges.iter().filter(at).filter(|e| e.pdg == GLUON).collect();
            let ghost: Vec<&Edge> = self.edges.iter().filter(at).filter(|e| e.pdg.abs() == GHOST).collect();
            let label = |e: &Edge| e.edge as u16;
            match (&gluons[..], &ghost[..]) {
                ([gluon], [a, b]) => {
                    let (out, into) = if Self::flow(a).0 == vertex { (a, b) } else { (b, a) };
                    if Self::flow(out).0 != vertex || Self::flow(into).1 != vertex {
                        return Err(self.wrong("the ghost number is not conserved"));
                    }
                    for term in &mut terms {
                        term.sign = -term.sign;
                        term.momenta.push((Self::flow(out).2, gluon.edge));
                    }
                    for list in &mut structure {
                        list.push([label(out), label(gluon), label(into)]);
                    }
                }
                ([a, b, c], []) => {
                    let all = [*a, *b, *c];
                    terms = terms.iter().flat_map(|term| (0..3).map(move |i| {
                        let (x, y, z) = (all[i], all[(i + 1) % 3], all[(i + 2) % 3]);
                        let mut term = term.clone();
                        term.metrics.push((x.edge, y.edge));
                        term.momenta.push((plus(&incoming(x), &negative(&incoming(y))), z.edge));
                        term
                    })).collect();
                    for list in &mut structure {
                        list.push([label(a), label(b), label(c)]);
                    }
                }
                ([a, b, c, d], []) => {
                    if structure.len() != 1 {
                        return Err(self.wrong("two four-gluon vertices"));
                    }
                    *power += 3;
                    let between = 2000 + vertex as u16;
                    let n = [*a, *b, *c, *d];
                    // f(ab.)f(cd.) (ac bd - ad bc) and the two others
                    let pairs = [[0, 1, 2, 3], [0, 2, 1, 3], [0, 3, 1, 2]];
                    let first = [1, 0, 0];
                    let second = [2, 2, 1];
                    structure = pairs.iter().map(|p| {
                        let mut list = structure[0].clone();
                        list.push([label(n[p[0]]), label(n[p[1]]), between]);
                        list.push([label(n[p[2]]), label(n[p[3]]), between]);
                        list
                    }).collect();
                    terms = terms.iter().flat_map(|term| (0..3).flat_map(move |colour| {
                        [(first[colour], 1), (second[colour], -1)].map(|(pair, sign)| {
                            let p = pairs[pair];
                            let mut term = term.clone();
                            term.metrics.push((n[p[0]].edge, n[p[1]].edge));
                            term.metrics.push((n[p[2]].edge, n[p[3]].edge));
                            term.colour = colour;
                            term.sign *= sign;
                            term
                        })
                    })).collect();
                }
                _ => return Err(self.wrong("unknown vertex")),
            }
        }
        // Every closed ghost line.
        let mut left: Vec<&Edge> = self.edges.iter().filter(|e| e.pdg.abs() == GHOST).collect();
        while let Some(first) = left.pop() {
            let (start, mut vertex, _) = Self::flow(first);
            while vertex != start {
                let next = left.iter().position(|e| Self::flow(e).0 == vertex);
                let next = left.remove(next.ok_or_else(|| self.wrong("an open ghost line"))?);
                vertex = Self::flow(next).1;
            }
            terms.iter_mut().for_each(|t| t.sign = -t.sign);
        }
        Ok((terms, structure))
    }

    /// Everything but the lines: contracted traces as polynomials, for both places of the
    /// Higgs boson in the Born graph and every colour structure; colour; common factor.
    fn numerator(&self, traces: &mut Traces, map: &LoopMap) -> Result<Contracted> {
        self.check_momenta()?;
        let mut power = 0;
        let edges = |ends: [usize; 2]| {
            let line = self.fermions.iter().find(|f| f.external.contains(&ends[0]) && f.external.contains(&ends[1]));
            line.map(|l| l.edges.clone()).ok_or_else(|| self.wrong("an open fermion line is missing"))
        };
        let [p1, p2, t, tbar, _] = self.external_vertices;
        let mut light = self.line(p1, Some(p2), &edges([0, 1])?, &mut power)?;
        let top = self.line(tbar, Some(t), &edges([2, 3])?, &mut power)?;
        let mut closed = vec![];
        for line in self.fermions.iter().filter(|f| f.external.is_empty()) {
            let first = self.edges.iter().find(|e| line.edges.contains(&e.edge));
            let first = first.ok_or_else(|| self.wrong("an empty closed line"))?;
            closed.push(self.line(Self::flow(first).0, None, &line.edges, &mut power)?);
        }
        let mut on_lines: BTreeSet<usize> = self.external_vertices.into_iter().collect();
        on_lines.extend(self.edges.iter().filter(|e| Self::is_fermion(e)).flat_map(|e| [e.source, e.target]));
        let (tensors, structure) = self.vertices(&on_lines, &mut power)?;
        for edge in &self.edges {
            power += match edge.pdg.abs() {
                GLUON => 3,
                GHOST => 1,
                _ => 0,
            };
        }

        // Colour. The Born gluon connects the open lines.
        let born_label = 1000;
        let labels = |letters: &[Letter]| -> Vec<u16> {
            let index = |x: &Letter| if let Letter::Index(n) = x { Some(*n as u16) } else { None };
            letters.iter().filter_map(index).collect()
        };
        let mut colours: Vec<Vec<u16>> = vec![labels(&light), labels(&top)];
        colours.iter_mut().for_each(|c| c.push(born_label));
        colours.extend(closed.iter().map(|c| labels(c)));
        let in_n = structure.iter().map(|list| {
            let p = colour::over_born(&colour::factor(&colours, list));
            p.ok_or_else(|| self.wrong("colour factor"))
        });
        let colours = in_n.collect::<Result<Vec<InN>>>()?;
        power += structure[0].len() as u32;
        let sign = match power % 4 {
            1 => -2,
            3 => 2,
            _ => return Err(self.wrong("the numerator is not real")),
        };

        // Traces.
        light.extend([Letter::Line([0, 0, 1, 0, 0, 0], 0), Letter::Index(BORN), Letter::Line([0, 0, 0, 1, 0, 0], 0)]);
        let (t, tbar) = (Letter::Line([0, 0, 0, 0, 1, 0], 1), Letter::Line([0, 0, 0, 0, 0, 1], -1));
        let with_top = Letter::Line([0, 0, 1, 1, 0, -1], 1);
        let with_antitop = Letter::Line([0, 0, -1, -1, 1, 0], 1);
        let gluon = Letter::Index(BORN);
        let born = [[tbar, gluon, with_top, t], [tbar, with_antitop, gluon, t]].map(|end| {
            let mut strings = vec![light.clone(), [&top[..], &end].concat()];
            strings.extend(closed.iter().cloned());
            for letter in strings.iter_mut().flatten() {
                if let Letter::Line(v, _) = letter {
                    *v = map.apply(v);
                }
            }
            let mut sums = vec![Sum::new(); structure.len()];
            for tensor in &tensors {
                let mut tensor = tensor.clone();
                tensor.momenta.iter_mut().for_each(|m| m.0 = map.apply(&m.0));
                let sum = &mut sums[tensor.colour];
                contract(traces, strings.clone(), tensor, sum);
            }
            sums.iter().map(|s| traces.polynomial(s)).collect()
        });

        // All numbers of a trace divided by 4 and multiplied by 2^MOST_PRODUCTS.
        let group = self.weight.split("AutG(").nth(1).and_then(|x| x.trim_end_matches(')').parse::<i64>().ok());
        let group = group.ok_or_else(|| self.wrong("symmetry factor"))?;
        let strings = 2 + closed.len() as u32;
        let factor = Rational::from((4i64.pow(strings), 1i64 << MOST_PRODUCTS));
        let sign = if closed.len() % 2 == 1 { -sign } else { sign };
        Ok(Contracted { factor: factor * Rational::from((sign, group)), colours, born })
    }

    /// The propagators without a loop momentum: masses as bits, momenta.
    pub fn trees(&self) -> (i64, Vec<[i64; 4]>) {
        let trees = self.edges.iter().filter(|e| e.coeff[..2] == [0, 0]).collect::<Vec<_>>();
        let masses = trees.iter().enumerate().map(|(n, e)| ((e.mass == "top") as i64) << n).sum();
        let momenta = trees.iter().map(|e| std::array::from_fn(|i| e.coeff[2 + i] as i64));
        (masses, momenta.collect())
    }

    /// The words of the graph, one for every power of N, in the lines of a family. `lines` are
    /// those of the family; the graph belongs to it after the exchange `placement`.
    pub fn words(&self, lines: &[(bool, Vector)], placement: Placement) -> Result<BTreeMap<i32, Word>> {
        let lines = placed(lines, placement);
        let loops = self.edges.iter().filter(|e| e.coeff[..2] != [0, 0]);
        let loops: Vec<(bool, Vector)> = loops.map(|e| (e.mass == "top", e.coeff)).collect();
        let map = LoopMap::find(&loops, &lines[..crate::equations::PROPAGATORS]);
        let map = map.ok_or_else(|| self.wrong("does not belong to the family"))?;
        let mut powers = [0; 11];
        for (mass, v) in &loops {
            let image = (*mass, oriented(&map.apply(v)));
            let place = lines.iter().position(|l| (l.0, oriented(&l.1)) == image);
            powers[place.ok_or_else(|| self.wrong("a line is missing"))?] += 1;
        }
        let mut traces = Traces::new(Variables::Lines(&lines))?;
        let contracted = self.numerator(&mut traces, &map)?;
        let all: BTreeSet<i32> = contracted.colours.iter().flat_map(|p| p.keys().copied()).collect();
        let words = all.into_iter().map(|n| {
            let numbers = contracted.colours.iter().map(|p| p.get(&n).cloned().unwrap_or_default());
            let numbers: Vec<Rational> = numbers.collect();
            let mut common = Integer::from(1);
            numbers.iter().for_each(|x| common.lcm_mut(x.denom()));
            let born = [0, 1].map(|b| {
                let mut out = traces.zero();
                for (part, x) in contracted.born[b].iter().zip(&numbers) {
                    let x = Rational::from(x * &common).into_numer_denom().0;
                    if x != 0 {
                        let x = x.to_i64().expect("colour factors are small");
                        out = out + part.clone().mul_coeff(symbolica::prelude::Integer::from(x));
                    }
                }
                out
            });
            let factor = Rational::from(&contracted.factor / &common);
            (n, Word { powers, trees: self.trees(), factor, born })
        });
        Ok(words.collect())
    }

    /// The graph as a product of one-loop integrals, or a one-loop integral with a massless
    /// bubble inserted: for every colour structure the powers of N with their coefficients and
    /// the table that `factors` reads. The loop momenta are those of the list; `inserted` is
    /// the sign `s` in `2 k.l = -s k.k` under the integral of the bubble, `l.l = 0`.
    pub fn tables(&self, inserted: Option<i32>) -> Result<Vec<(InN, Vec<u8>)>> {
        let mut traces = Traces::new(Variables::Products { inserted })?;
        let same = LoopMap([[1, 0, 0, 0, 0, 0], [0, 1, 0, 0, 0, 0]]);
        let contracted = self.numerator(&mut traces, &same)?;
        // The reader divides by 2^MOST_PRODUCTS.
        let factor = Rational::from(&contracted.factor * (1 << MOST_PRODUCTS));
        let parts = contracted.colours.iter().enumerate().map(|(n, colour)| {
            let colour = colour.iter().map(|(k, x)| (*k, Rational::from(x * &factor))).collect();
            let mut table = vec![];
            // The places 0 to 5 belong to the Born graphs of the gluons.
            for _ in 0..BORN_PLACES[0] {
                table.extend([1u64, 0].map(u64::to_le_bytes).concat());
            }
            for born in &contracted.born {
                table.extend(factor_table(&born[n])?);
            }
            Ok((colour, table))
        });
        parts.collect()
    }
}

/// Result of [`Graph::numerator`].
struct Contracted {
    factor: Rational,
    colours: Vec<InN>,
    /// For both Born graphs, all colour structures.
    born: [Vec<Poly>; 2],
}

/// One polynomial for `factors`: common divisor, number of heads, heads (powers of the loop
/// products, transverse factors and `D_s`; number of terms), terms (external powers, number).
fn factor_table(p: &Poly) -> Result<Vec<u8>> {
    let too_large = || Error::Data("a stored numerator: a number is too large".into());
    let mut sum: BTreeMap<u64, BTreeMap<u32, i64>> = BTreeMap::new();
    let mut divisor = Integer::new();
    for term in p {
        let e = term.exponents;
        if e.iter().any(|x| *x > 7) || e[DIMENSION] > 3 {
            return Err(too_large());
        }
        let loops: u64 = (0..11).map(|i| (e[i] as u64) << (3 * i)).sum();
        let head = loops | (transverse_factors(e)? as u64) << 51 | (e[DIMENSION] as u64) << 59;
        let external = (0..6).map(|i| (e[EXTERNAL + i] as u32) << (3 * i)).sum();
        let x = term.coefficient.to_i64().ok_or_else(too_large)?;
        divisor.gcd_mut(&Integer::from(x));
        sum.entry(head).or_default().insert(external, x);
    }
    let divisor = divisor.to_i64().ok_or_else(too_large)?.max(1);
    let mut out = [divisor as u64, sum.len() as u64].map(u64::to_le_bytes).concat();
    for (head, terms) in &sum {
        out.extend(head.to_le_bytes());
        out.extend((terms.len() as u32).to_le_bytes());
    }
    for (external, x) in sum.values().flatten() {
        out.extend(external.to_le_bytes());
        out.extend(i32::try_from(x / divisor).map_err(|_| too_large())?.to_le_bytes());
    }
    Ok(out)
}

/// At most two transverse products, 4 bits each.
fn transverse_factors(e: &[u8]) -> Result<u8> {
    let all: Vec<u8> =
        (0..10).flat_map(|i| std::iter::repeat_n(i as u8 + 1, e[TRANSVERSE + i] as usize)).collect();
    match all[..] {
        [] => Ok(0),
        [a] => Ok(a),
        [a, b] => Ok(a | b << 4),
        _ => Err(Error::Data("more than two transverse factors".into())),
    }
}

/// The lines after an exchange of the beams or of the tops.
fn placed(lines: &[(bool, Vector)], placement: Placement) -> Vec<(bool, Vector)> {
    let (beams, tops) = match placement {
        Placement::Identity => (false, false),
        Placement::Beams => (true, false),
        Placement::Tops => (false, true),
        Placement::BeamsAndTops => (true, true),
    };
    let exchanged = lines.iter().map(|(mass, v)| {
        let mut v = *v;
        if beams {
            v.swap(2, 3);
        }
        if tops {
            v.swap(4, 5);
        }
        (*mass, v)
    });
    exchanged.collect()
}

/// Adds one term of the vertices, contracted with the fermion lines.
fn contract(traces: &mut Traces, mut strings: Vec<Vec<Letter>>, mut tensor: Tensor, sum: &mut Sum) {
    let mut factor = tensor.sign;
    let mut dimension = 0;
    while let Some((x, y)) = tensor.metrics.pop() {
        if x == y {
            dimension += 1;
            continue;
        }
        let rename = |n: &mut usize| if *n == y { *n = x };
        tensor.metrics.iter_mut().for_each(|m| {
            rename(&mut m.0);
            rename(&mut m.1);
        });
        tensor.momenta.iter_mut().for_each(|m| rename(&mut m.1));
        for letter in strings.iter_mut().flatten() {
            if let Letter::Index(n) = letter {
                rename(n);
            }
        }
    }
    // Momenta of vertices go into a string or into a scalar product.
    let mut products = vec![];
    while let Some((v, index)) = tensor.momenta.pop() {
        if let Some(other) = tensor.momenta.iter().position(|m| m.1 == index) {
            let (w, _) = tensor.momenta.remove(other);
            let (Some((a, s)), Some((b, u))) = (traces.vector(&v, false), traces.vector(&w, false)) else {
                return;
            };
            factor *= s * u;
            match traces.product(a, b) {
                0 => return,
                number => products.push(number),
            }
        } else {
            let place = strings.iter_mut().flatten().find(|x| **x == Letter::Index(index));
            *place.expect("an index occurs twice") = Letter::Line(v, 0);
        }
    }
    // Every mass is taken or not; a string needs an even number of matrices.
    let masses = strings.iter().flatten().filter(|x| matches!(x, Letter::Line(_, m) if *m != 0)).count();
    for choice in 0u32..1 << masses {
        let mut factor = factor;
        let mut number = 0;
        let mut words: Vec<Vec<u8>> = vec![];
        let mut alive = true;
        for string in &strings {
            let mut word = vec![];
            for letter in string {
                match letter {
                    Letter::Index(n) => word.push(Traces::index(*n, *n == BORN)),
                    Letter::Line(v, mass) => {
                        number += (*mass != 0) as u32;
                        if *mass != 0 && choice >> (number - 1) & 1 == 1 {
                            factor *= *mass as i64;
                            continue;
                        }
                        match traces.vector(v, false) {
                            Some((x, s)) => {
                                word.push(x);
                                factor *= s;
                            }
                            None => alive = false,
                        }
                    }
                }
            }
            alive &= word.len() % 2 == 0;
            words.push(word);
        }
        if alive {
            let all = traces.product_of_traces(&words);
            add_to(sum, &all, factor, dimension, &products);
        }
    }
}

/// The index `0` is stored as this number, see `numerators`.
const BIAS: i32 = 7;
/// Places of both Born denominators in the list of `numerators`.
const BORN_PLACES: [usize; 2] = [6, 7];

/// A sum of words of one family and placement in the form that `Numerator::from_bytes` reads.
pub fn stored(words: &[(&Word, Rational)], lines: &[(bool, Vector)], placement: Placement) -> Result<Vec<u8>> {
    let too_large = || Error::Data("a stored numerator: a number is too large".into());
    let mut common = Integer::from(1);
    for (word, factor) in words {
        common.lcm_mut(Rational::from(&word.factor * factor).denom());
    }
    let mut trees: Vec<&(i64, Vec<[i64; 4]>)> = vec![];
    type Head = (u8, u64, u8);
    let mut sum: BTreeMap<Head, BTreeMap<(u32, u8), i64>> = BTreeMap::new();
    for (word, factor) in words {
        let factor = Rational::from(&word.factor * factor) * &common;
        let factor = factor.numer().to_i64().ok_or_else(too_large)?;
        let tree = trees.iter().position(|t| **t == word.trees).unwrap_or_else(|| {
            trees.push(&word.trees);
            trees.len() - 1
        });
        if tree > 31 {
            return Err(Error::Data("more than 32 sets of tree propagators".into()));
        }
        for (part, place) in word.born.iter().zip(BORN_PLACES) {
            for term in part {
                let e = term.exponents;
                let index = (0..11).map(|i| ((word.powers[i] + BIAS - e[i] as i32) as u64) << (4 * i)).sum();
                let transverse = transverse_factors(e)?;
                if e[DIMENSION] > 2 || e[EXTERNAL..TRANSVERSE].iter().any(|x| *x > 7) {
                    return Err(too_large());
                }
                let external = (0..6).map(|i| (e[EXTERNAL + i] as u32) << (3 * i)).sum();
                let x = term.coefficient.to_i64().ok_or_else(too_large)?;
                let entry = sum.entry((transverse, index, e[DIMENSION])).or_default();
                let entry = entry.entry((external, (8 * tree + place) as u8)).or_insert(0);
                let x = x.checked_mul(factor).and_then(|x| entry.checked_add(x));
                *entry = x.ok_or_else(too_large)?;
            }
        }
    }
    let mut divisor = Integer::new();
    for x in sum.values().flat_map(|v| v.values()) {
        divisor.gcd_mut(&Integer::from(*x));
    }
    let divisor = divisor.to_i64().ok_or_else(too_large)?.max(1);
    let columns: BTreeSet<(u32, u8)> =
        sum.values().flatten().filter(|x| *x.1 != 0).map(|x| *x.0).collect();
    let places: BTreeMap<(u32, u8), usize> = columns.iter().enumerate().map(|(i, c)| (*c, i)).collect();
    if columns.len() > u16::MAX as usize {
        return Err(too_large());
    }
    let (mut heads, mut start, mut terms, mut numbers) = (vec![], vec![], vec![], vec![]);
    let (mut head_count, mut term_count) = (0u32, 0u32);
    start.extend(0u32.to_le_bytes());
    for ((transverse, index, dimension), row) in &sum {
        let before = term_count;
        for (column, x) in row.iter().filter(|x| *x.1 != 0) {
            terms.extend((places[column] as u16).to_le_bytes());
            numbers.extend(i32::try_from(x / divisor).map_err(|_| too_large())?.to_le_bytes());
            term_count += 1;
        }
        if term_count > before {
            heads.extend(index.to_le_bytes());
            heads.extend([*transverse, *dimension]);
            start.extend(term_count.to_le_bytes());
            head_count += 1;
        }
    }
    let header = serde_json::json!({
        "trees": trees,
        "lines": placed(lines, placement).iter().map(|l| (l.0 as i64, l.1)).collect::<Vec<_>>(),
        "scale": Rational::from((Integer::from(divisor), common)).to_string(),
        "heads": head_count,
        "cols": columns.len(),
        "terms": term_count,
    });
    let mut out = serde_json::to_vec(&header).map_err(|e| Error::Internal(e.to_string()))?;
    out.push(b'\n');
    out.extend(heads);
    out.extend(start);
    for (external, place) in &columns {
        out.extend(external.to_le_bytes());
        out.push(*place);
    }
    out.extend(terms);
    out.extend(numbers);
    Ok(out)
}
