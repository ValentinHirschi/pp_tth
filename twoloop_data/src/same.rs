//! Which integrals of different ways are the same function of the event: makes the index
//! ([`Slots`]) that nodes of version 2 need.
//!
//! 1. **Same graph.** An integral without numerators is fixed by the two polynomials `U` and
//!    `F` of its lines and by their powers. The polynomials are compared at one point modulo
//!    `2^61 - 1`, in an order of the lines that does not depend on their names.
//! 2. **Same value.** For integrals with numerators, and for relations between different
//!    graphs, the values decide: they must agree at every node that has both, and that at two
//!    energies at least.
use crate::charts::{Placement, Way};
use crate::error::{Error, Result, data};
use crate::node::{LANES, Node, Number};
use crate::once::{Slots, relative_distance};
use crate::system::{Index, System};
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, HashMap};

/// Lines of a graph; the other three of a system are numerators only.
const LINES: usize = 8;
const PRIME: u64 = (1 << 61) - 1;

fn mul(a: u64, b: u64) -> u64 {
    (u128::from(a) * u128::from(b) % u128::from(PRIME)) as u64
}

fn add(a: u64, b: u64) -> u64 {
    (a + b) % PRIME
}

fn sub(a: u64, b: u64) -> u64 {
    (a + PRIME - b) % PRIME
}

fn small(x: i64) -> u64 {
    x.rem_euclid(PRIME as i64) as u64
}

fn inverse(x: u64) -> u64 {
    let (mut out, mut base, mut power) = (1, x, PRIME - 2);
    while power > 0 {
        if power & 1 == 1 {
            out = mul(out, base);
        }
        base = mul(base, base);
        power >>= 1;
    }
    out
}

/// A positive fraction `a/b`.
fn fraction(text: &str) -> Result<u64> {
    let (a, b) = text.split_once('/').unwrap_or((text, "1"));
    let number = |t: &str| t.parse::<u64>().map(|n| n % PRIME).map_err(|_| data(format!("{text:?} is no positive fraction")));
    Ok(mul(number(a)?, inverse(number(b)?)))
}

/// Scalar products of `p1, p2` and the two tops from `s12, t13, t14, t23, t24`, in units of
/// the squared top mass.
fn products(x: [u64; 5], mh2: u64) -> [[u64; 4]; 4] {
    let half = inverse(2);
    let [a, b, c, d] = [x[1], x[2], x[3], x[4]].map(|t| mul(sub(1, t), half));
    let s = mul(x[0], half);
    let tops = add(sub(mul(sub(mh2, 2), half), s), add(add(a, b), add(c, d)));
    [[0, s, a, b], [s, 0, c, d], [a, c, 1, tops], [b, d, tops, 1]]
}

/// `U` and `F` of eight lines. `U` is the sum of `pairs[i][j] x_i x_j`; `F` is `U` times the
/// sum of the masses, minus the sum over triples with the square of a momentum `q`:
/// `det(j,k) q_i + det(k,i) q_j + det(i,j) q_k`, free of the loop momenta.
struct Graph {
    massive: [bool; LINES],
    pairs: [[i64; LINES]; LINES],
}

/// Square of the momentum of a triple of lines; `None`: no such term.
type Triples = BTreeMap<[usize; 3], Option<u64>>;

impl Graph {
    fn new(system: &System) -> Self {
        let pairs = std::array::from_fn(|i| std::array::from_fn(|j| determinant(system, i, j).pow(2)));
        Self { massive: std::array::from_fn(|i| system.lines[i].0), pairs }
    }
}

fn determinant(system: &System, i: usize, j: usize) -> i64 {
    let k = |l: usize, c: usize| i64::from(system.lines[l].1[c]);
    k(i, 0) * k(j, 1) - k(i, 1) * k(j, 0)
}

fn triples(system: &System, products: &[[u64; 4]; 4]) -> Triples {
    let mut out = Triples::new();
    for (i, j, k) in (0..LINES).flat_map(|i| (i + 1..LINES).flat_map(move |j| (j + 1..LINES).map(move |k| (i, j, k)))) {
        let (x, y, z) = (determinant(system, j, k), determinant(system, k, i), determinant(system, i, j));
        let q: [u64; 4] = std::array::from_fn(|e| {
            let p = |l: usize| i64::from(system.lines[l].1[e + 2]);
            small(x * p(i) + y * p(j) + z * p(k))
        });
        let square = (0..4).flat_map(|a| (0..4).map(move |b| (a, b))).fold(0, |s, (a, b)| add(s, mul(mul(q[a], q[b]), products[a][b])));
        out.insert([i, j, k], ((x, y, z) != (0, 0, 0)).then_some(square));
    }
    out
}

/// The polynomials with the lines in some order.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
struct Form {
    massive: Vec<bool>,
    pairs: Vec<i64>,
    triples: Vec<Option<u64>>,
}

/// The smallest form over all orders of the lines that are worth a try, and the orders that
/// give it.
struct Smallest<'a> {
    graph: &'a Graph,
    triples: &'a Triples,
    lines: &'a [usize],
    best: Option<(Form, Vec<Vec<usize>>)>,
}

impl Smallest<'_> {
    fn pair(&self, a: usize, b: usize) -> i64 {
        self.graph.pairs[self.lines[a]][self.lines[b]]
    }

    fn triple(&self, a: usize, b: usize, c: usize) -> Option<u64> {
        let mut key = [self.lines[a], self.lines[b], self.lines[c]];
        key.sort_unstable();
        self.triples[&key]
    }

    /// Splits the colours of the lines by what stands beside them, until nothing changes.
    fn refine(&self, mut colours: Vec<usize>) -> Vec<usize> {
        let n = self.lines.len();
        loop {
            let seen = |a: usize| {
                let others = || (0..n).filter(move |b| *b != a);
                let mut pairs: Vec<_> = others().map(|b| (self.pair(a, b), colours[b])).collect();
                pairs.sort_unstable();
                let mut triples: Vec<_> = others()
                    .flat_map(|b| others().filter(move |c| *c > b).map(move |c| (b, c)))
                    .map(|(b, c)| (self.triple(a, b, c), colours[b].min(colours[c]), colours[b].max(colours[c])))
                    .collect();
                triples.sort_unstable();
                (colours[a], pairs, triples)
            };
            let all: Vec<_> = (0..n).map(seen).collect();
            let different: BTreeSet<_> = all.iter().collect();
            let before = colours.iter().collect::<BTreeSet<_>>().len();
            let list: Vec<_> = different.into_iter().collect();
            let next = all.iter().map(|x| list.binary_search(&x).expect("one of them")).collect();
            if list.len() == before {
                return next;
            }
            colours = next;
        }
    }

    fn search(&mut self, colours: Vec<usize>) {
        let colours = self.refine(colours);
        let n = colours.len();
        let shared = (0..n).filter(|a| (0..n).any(|b| b != *a && colours[b] == colours[*a])).map(|a| colours[a]).min();
        let Some(shared) = shared else { return self.compare(&colours) };
        for a in (0..n).filter(|a| colours[*a] == shared) {
            self.search((0..n).map(|b| 2 * colours[b] + (colours[b] == shared && b != a) as usize).collect());
        }
    }

    fn compare(&mut self, colours: &[usize]) {
        let n = colours.len();
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by_key(|a| colours[*a]);
        let form = Form {
            massive: order.iter().map(|a| self.graph.massive[self.lines[*a]]).collect(),
            pairs: (0..n).flat_map(|i| (0..i).map(move |j| (i, j))).map(|(i, j)| self.pair(order[i], order[j])).collect(),
            triples: (0..n).flat_map(|i| (0..i).flat_map(move |j| (0..j).map(move |k| (i, j, k)))).map(|(i, j, k)| self.triple(order[i], order[j], order[k])).collect(),
        };
        let order: Vec<usize> = order.iter().map(|a| self.lines[*a]).collect();
        match self.best.as_mut().map(|b| (form.cmp(&b.0), b)) {
            Some((Ordering::Greater, _)) => {}
            Some((Ordering::Equal, best)) => best.1.push(order),
            _ => self.best = Some((form, vec![order])),
        }
    }
}

/// Smallest form of a set of lines, and the orders that give it.
fn smallest(graph: &Graph, triples: &Triples, lines: &[usize]) -> (Form, Vec<Vec<usize>>) {
    let mut search = Smallest { graph, triples, lines, best: None };
    search.search(lines.iter().map(|l| graph.massive[*l] as usize).collect());
    search.best.expect("there is always an order")
}

/// What was found, for the one who makes the index.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Found {
    pub ways: usize,
    pub integrals: usize,
    /// Different graphs with powers, every integral with a numerator counted by itself.
    pub names: usize,
    pub slots: usize,
    /// Pairs of names joined because their values agree.
    pub joined: usize,
    /// Pairs that agree at some node and differ at another one: not joined.
    pub refused: usize,
    /// Pairs that agree, but were seen at one energy only: not joined.
    pub seen_once: usize,
}

/// The values of one name at one node and set of eps, with the largest stated error.
struct Value {
    numbers: [[Number; 2]; LANES],
    error: f64,
}

fn same(a: &Value, b: &Value) -> bool {
    let allowed = (10.0 * (a.error + b.error)).clamp(1e-30, 1e-18);
    a.numbers.iter().zip(&b.numbers).all(|(x, y)| relative_distance(x, y) <= allowed)
}

/// By size, with the sign.
fn order(a: &Number, b: &Number) -> Ordering {
    let sign = |x: &Number| if x.is_zero() { 0 } else if x.negative { -1 } else { 1 };
    let size = a.exponent.cmp(&b.exponent).then_with(|| a.mantissa.iter().rev().cmp(b.mantissa.iter().rev()));
    sign(a).cmp(&sign(b)).then(if a.negative { size.reverse() } else { size })
}

/// Neighbours in size that can be the same integral.
const NEIGHBOURS: usize = 200;

/// The index of `ways`, and of all ways that the nodes have. `systems` must hold the system of
/// each.
pub fn index(ways: &[Way], systems: &HashMap<String, System>, nodes: &[Node]) -> Result<(Slots, Found)> {
    let mut list: BTreeSet<Way> = ways.iter().cloned().collect();
    list.extend(nodes.iter().flat_map(|n| &n.head.ways).map(|w| Way { system: w.system.clone(), placement: w.placement }));
    let ways: Vec<(&System, Placement)> = list
        .iter()
        .map(|w| systems.get(&w.system).map(|s| (s, w.placement)).ok_or_else(|| Error::Input(format!("the system {} is missing", w.system))))
        .collect::<Result<_>>()?;
    let Some((first, _)) = ways.first() else { return Err(Error::Input("no ways for an index".into())) };
    if let Some((other, _)) = ways.iter().find(|(s, _)| s.mh2_over_mt2 != first.mh2_over_mt2) {
        return Err(data(format!("{} and {} belong to other ratios of the masses", first.name, other.name)));
    }
    let names = names(&ways)?;
    let mut found = Found { ways: ways.len(), integrals: names.iter().map(Vec::len).sum(), ..Default::default() };
    found.names = names.iter().flatten().max().map_or(0, |n| n + 1);

    let values = nodes.iter().map(|n| values(n, &ways, &names)).collect::<Result<Vec<_>>>()?;
    let mut classes: Vec<usize> = (0..found.names).collect();
    for (a, b) in candidates(&values) {
        let (mut agree, mut energies) = (true, BTreeSet::new());
        for (node, values) in nodes.iter().zip(&values) {
            for eps in values.values() {
                if let (Some(x), Some(y)) = (eps.get(&a), eps.get(&b)) {
                    agree &= same(x, y);
                    energies.insert(&node.head.invariants[0]);
                }
            }
        }
        match (agree, energies.len()) {
            (false, _) => found.refused += 1,
            (true, 0 | 1) => found.seen_once += 1,
            _ => {
                found.joined += 1;
                let (a, b) = (class(&mut classes, a), class(&mut classes, b));
                classes[a] = b;
            }
        }
    }
    // Classes must agree everywhere, not only from neighbour to neighbour.
    for eps in values.iter().flat_map(|v| v.values()) {
        let mut first: HashMap<usize, &Value> = HashMap::new();
        for (name, value) in eps {
            let other = first.entry(class(&mut classes, *name)).or_insert(value);
            if !same(other, value) {
                return Err(data("integrals that were joined one by one do not all agree"));
            }
        }
    }
    let mut slots: HashMap<usize, u16> = HashMap::new();
    let mut rows = vec![];
    for i in in_order(&ways) {
        let (system, placement) = ways[i];
        let mut row = vec![];
        for name in &names[i] {
            let next = u16::try_from(slots.len()).map_err(|_| data("more different integrals than an index can hold"))?;
            row.push(*slots.entry(class(&mut classes, *name)).or_insert(next));
        }
        rows.push((system.name.as_str(), placement, &system.masters[..], row));
    }
    found.slots = slots.len();
    Ok((Slots::new(&first.mh2_over_mt2, &rows)?, found))
}

/// The order of the ways in the file, in which the slots are numbered.
fn in_order(ways: &[(&System, Placement)]) -> Vec<usize> {
    let mut list: Vec<usize> = (0..ways.len()).collect();
    list.sort_by(|a, b| (&ways[*a].0.name, ways[*a].1.name()).cmp(&(&ways[*b].0.name, ways[*b].1.name())));
    list
}

fn class(classes: &mut [usize], mut a: usize) -> usize {
    while classes[a] != a {
        classes[a] = classes[classes[a]];
        a = classes[a];
    }
    a
}

/// A number for every integral of every way, the same for the same graph with the same powers.
fn names(ways: &[(&System, Placement)]) -> Result<Vec<Vec<usize>>> {
    // Any point will do on which no two different polynomials meet by chance.
    let digest = blake3::hash(b"pp_tth index of the integrals");
    let point: [u64; 5] = std::array::from_fn(|i| u64::from_le_bytes(std::array::from_fn(|k| digest.as_bytes()[5 * i + k])) % PRIME);
    let mut forms: HashMap<Form, usize> = HashMap::new();
    let mut known: HashMap<(usize, Vec<i8>), usize> = HashMap::new();
    let (mut out, mut count) = (vec![], 0);
    for (system, placement) in ways {
        let graph = Graph::new(system);
        let triples = triples(system, &products(placement.order().map(|i| point[i]), fraction(&system.mh2_over_mt2)?));
        let mut sectors: HashMap<Vec<usize>, (usize, Vec<Vec<usize>>)> = HashMap::new();
        let mut name = |master: &Index| {
            let mut new = || {
                count += 1;
                count - 1
            };
            if master.iter().any(|p| *p < 0) {
                return new();
            }
            let lines: Vec<usize> = (0..LINES).filter(|l| master[*l] > 0).collect();
            let (form, orders) = sectors.entry(lines).or_insert_with_key(|lines| {
                let (form, orders) = smallest(&graph, &triples, lines);
                let next = forms.len();
                (*forms.entry(form).or_insert(next), orders)
            });
            let powers = orders.iter().map(|o| o.iter().map(|l| master[*l]).collect::<Vec<_>>()).min().expect("one order or more");
            *known.entry((*form, powers)).or_insert_with(new)
        };
        out.push(system.masters.iter().map(&mut name).collect());
    }
    Ok(out)
}

/// For each set of eps the value of each name, from the copy with the smallest stated error.
fn values(node: &Node, ways: &[(&System, Placement)], names: &[Vec<usize>]) -> Result<BTreeMap<String, HashMap<usize, Value>>> {
    let mut out: BTreeMap<String, HashMap<usize, Value>> = BTreeMap::new();
    for entry in &node.head.ways {
        let way = ways.iter().position(|(s, p)| s.name == entry.system && *p == entry.placement).expect("all ways of the nodes are in the list");
        let all = node.values(entry, &ways[way].0.masters)?;
        let best = out.entry(entry.eps.clone()).or_default();
        for ((name, numbers), errors) in names[way].iter().zip(all.numbers).zip(all.relative_errors) {
            let error = errors.into_iter().fold(0f32, f32::max).into();
            if best.get(name).is_none_or(|v| error < v.error) {
                best.insert(*name, Value { numbers, error });
            }
        }
    }
    Ok(out)
}

/// Pairs of names with nearly the same value somewhere.
fn candidates(values: &[BTreeMap<String, HashMap<usize, Value>>]) -> BTreeSet<(usize, usize)> {
    let mut out = BTreeSet::new();
    for eps in values.iter().flat_map(|v| v.values()) {
        let part = |v: &Value| v.numbers[0][v.numbers[0][0].is_zero() as usize].clone();
        let mut list: Vec<(Number, usize)> = eps.iter().map(|(name, v)| (part(v), *name)).collect();
        list.sort_by(|a, b| order(&a.0, &b.0).then(a.1.cmp(&b.1)));
        for (i, (x, a)) in list.iter().enumerate() {
            for (y, b) in list[i + 1..].iter().take(NEIGHBOURS) {
                if relative_distance(&[x.clone(), Number::ZERO], &[y.clone(), Number::ZERO]) > 2f64.powi(-58) {
                    break;
                }
                if same(&eps[a], &eps[b]) {
                    out.insert((*a.min(b), *a.max(b)));
                }
            }
        }
    }
    out
}
