//! Exact colour for any N: words of generators, Fierz identity, results as Laurent polynomials in N.
//!
//! Gluon channel: basis `T^a T^b, T^b T^a, delta^ab`. Quark channel: octet `T^c x T^c` and singlet
//! `1 x 1` (light line times top line).
use oneloop_live::diagrams::{Current, Kind, Leg, Vertex};
use std::collections::BTreeMap;

fn gcd(a: i128, b: i128) -> i128 { if b == 0 { a.abs() } else { gcd(b, a % b) } }
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Q(pub i128, pub i128);
impl Q {
    pub fn new(a: i128, b: i128) -> Q { let g = gcd(a, b).max(1); let s = if b < 0 { -1 } else { 1 }; Q(s * a / g, s * b / g) }
    pub fn mul(self, o: Q) -> Q { Q::new(self.0 * o.0, self.1 * o.1) }
    pub fn add(self, o: Q) -> Q { Q::new(self.0 * o.1 + o.0 * self.1, self.1 * o.1) }
}
/// Coefficients [real, imaginary] per power of N.
pub type Poly = BTreeMap<i32, [Q; 2]>;
pub fn poly_add(p: &mut Poly, n: i32, c: [Q; 2]) {
    let e = p.entry(n).or_insert([Q(0, 1); 2]);
    for i in 0..2 { e[i] = e[i].add(c[i]); }
    if e[0].0 == 0 && e[1].0 == 0 { p.remove(&n); }
}

/// Indices: 0 and 1 are the outer gluons, larger ones are summed and appear twice.
pub type Word = Vec<u32>;
#[derive(Clone, Debug)]
pub struct Term { pub c: Q, /** power of i */ pub i: u8, pub n: i32, pub open: Option<Word>, pub traces: Vec<Word> }
impl Term {
    pub fn open(w: Word) -> Term { Term { c: Q(1, 1), i: 0, n: 0, open: Some(w), traces: vec![] } }
    pub fn scalar() -> Term { Term { c: Q(1, 1), i: 0, n: 0, open: None, traces: vec![] } }
}
pub type Expr = Vec<Term>;
pub fn times(a: &Expr, b: &Expr) -> Expr {
    let mut r = vec![];
    for x in a { for y in b {
        assert!(x.open.is_none() || y.open.is_none());
        r.push(Term { c: x.c.mul(y.c), i: (x.i + y.i) & 3, n: x.n + y.n, open: x.open.clone().or(y.open.clone()), traces: x.traces.iter().chain(&y.traces).cloned().collect() });
    } }
    r
}
pub fn scaled(a: &Expr, c: Q, i: u8) -> Expr { a.iter().map(|t| Term { c: t.c.mul(c), i: (t.i + i) & 3, ..t.clone() }).collect() }
/// f^xyz = -2i [tr(xyz) - tr(yxz)]
pub fn f(x: u32, y: u32, z: u32) -> Expr {
    vec![Term { c: Q(2, 1), i: 3, traces: vec![vec![x, y, z]], ..Term::scalar() }, Term { c: Q(-2, 1), i: 3, traces: vec![vec![y, x, z]], ..Term::scalar() }]
}
pub fn delta(x: u32, y: u32) -> Expr { vec![Term { c: Q(2, 1), traces: vec![vec![x, y]], ..Term::scalar() }] }

/// Coefficients of T^a T^b, T^b T^a and delta^ab (for an open string).
pub fn reduce(e: &Expr) -> [Poly; 3] { let mut out: [Poly; 3] = Default::default(); for t in e { reduce_term(t.clone(), &mut out); } out }
fn reduce_term(mut t: Term, out: &mut [Poly; 3]) {
    // Empty traces are N, single generators have no trace.
    let mut k = 0;
    while k < t.traces.len() { match t.traces[k].len() { 0 => { t.n += 1; t.traces.swap_remove(k); } 1 => return, _ => k += 1 } }
    let strings: Vec<&Word> = t.open.iter().chain(t.traces.iter()).collect();
    let shift = t.open.is_some() as usize;
    // First contracted pair.
    let mut found = None;
    'o: for (s, w) in strings.iter().enumerate() { for (p, x) in w.iter().enumerate() { if *x > 1 {
        for (s2, w2) in strings.iter().enumerate().skip(s) { for (p2, y) in w2.iter().enumerate() { if x == y && (s2, p2) > (s, p) { found = Some((s, p, s2, p2)); break 'o; } } }
        panic!("open index {x}");
    } } }
    let half = Q(1, 2);
    let Some((s, p, s2, p2)) = found else {
        let phase = |c: Q| match t.i { 0 => [c, Q(0, 1)], 1 => [Q(0, 1), c], 2 => [Q(-c.0, c.1), Q(0, 1)], _ => [Q(0, 1), Q(-c.0, c.1)] };
        let w = t.open.clone().expect("open string");
        match (&w[..], &t.traces[..]) {
            ([0, 1], []) => poly_add(&mut out[0], t.n, phase(t.c)),
            // Quark channel: the one open gluon index of both currents.
            ([0], []) => poly_add(&mut out[0], t.n, phase(t.c)),
            ([1, 0], []) => poly_add(&mut out[1], t.n, phase(t.c)),
            ([], [_]) => poly_add(&mut out[2], t.n, phase(t.c.mul(half))),
            x => panic!("unexpected colour structure {x:?}"),
        }
        return;
    };
    let get = |s: usize| strings[s].clone();
    // -1/(2N): both generators removed
    let mut b = t.clone();
    b.c = t.c.mul(Q(-1, 2)); b.n -= 1;
    let mut a = t.clone();
    a.c = t.c.mul(half);
    let set = |t: &mut Term, s: usize, w: Word| if s < shift { t.open = Some(w) } else { t.traces[s - shift] = w };
    if s == s2 {
        let w = get(s);
        let (x, y, z) = (&w[..p], &w[p + 1..p2], &w[p2 + 1..]);
        set(&mut a, s, [x, z].concat()); a.traces.push(y.to_vec());
        set(&mut b, s, [x, y, z].concat());
    } else {
        let (w, u) = (get(s), get(s2));
        set(&mut a, s, [&w[..p], &u[p2 + 1..], &u[..p2], &w[p + 1..]].concat());
        a.traces.remove(s2 - shift);
        set(&mut b, s, [&w[..p], &w[p + 1..]].concat());
        set(&mut b, s2, [&u[..p2], &u[p2 + 1..]].concat());
    }
    drop(strings);
    reduce_term(a, out);
    reduce_term(b, out);
}

/// Colour of a diagram of the list: the same structure as `Colour` in diagrams.rs, in words.
struct Maker { next: u32 }
impl Maker {
    fn new_index(&mut self) -> u32 { self.next += 1; self.next }
    /// Index that a current couples with, and a factor.
    fn vector(&mut self, c: Current, open: u32) -> (u32, Expr) {
        match c { Current::G1 | Current::Beams => (0, vec![Term::scalar()]), Current::G2 => (1, vec![Term::scalar()]), Current::G12 => { let d = self.new_index(); (d, f(0, 1, d)) } _ => (open, vec![Term::scalar()]) }
    }
    fn string(&mut self, legs: &[Leg], open: u32) -> (Word, Expr) {
        let (mut w, mut e) = (vec![], vec![Term::scalar()]);
        for l in legs { if let Leg::Gluon(c) = l { let (x, k) = self.vector(*c, open); w.insert(0, x); e = times(&e, &k); } }
        (w, e)
    }
    /// Chain from index `i`; returns the end index.
    fn chain(&mut self, v: &[Vertex], i: u32, open: u32) -> (u32, Expr) {
        let (mut at, mut e) = (i, vec![Term::scalar()]);
        for x in v {
            let o = self.new_index();
            match *x {
                Vertex::Three(c) => { let (w, k) = self.vector(c, open); e = times(&times(&e, &k), &f(at, w, o)); }
                Vertex::Four(x, y, q) => {
                    let ((x, k), (y, l), m) = (self.vector(x, open), self.vector(y, open), self.new_index());
                    let k = times(&k, &l);
                    let g = match q { 0 => scaled(&times(&f(at, x, m), &f(o, y, m)), Q(-1, 1), 0), 1 => scaled(&times(&f(at, y, m), &f(o, x, m)), Q(-1, 1), 0), _ => times(&f(at, o, m), &f(x, y, m)) };
                    e = times(&times(&e, &k), &g);
                }
            }
            at = o;
        }
        (at, e)
    }
}
fn with_open(w: Word) -> Expr { vec![Term::open(w)] }
fn rename(e: Expr, from: u32, to: u32) -> Expr { e.into_iter().map(|mut t| { for w in t.open.iter_mut().chain(t.traces.iter_mut()) { for x in w.iter_mut() { if *x == from { *x = to; } } } t }).collect() }

pub fn diagram(k: &Kind) -> [Poly; 3] {
    let mut m = Maker { next: 9 };
    // On the light line the current with the tops carries the open index itself.
    let open = if let Kind::Line { heavy: false, .. } = k { 0 } else { m.new_index() };
    let tops = |m: &mut Maker, cur: Current| -> Expr { match cur {
        Current::Tops | Current::TopsHiggs => with_open(vec![open]),
        Current::TopsGluon(i, k) => { let x = i as u32; match k { 0 => with_open(vec![x, open]), 1 => with_open(vec![open, x]), _ => { let d = m.new_index(); times(&with_open(vec![d]), &f(x, d, open)) } } }
        _ => unreachable!(),
    } };
    let e = match k {
        Kind::Line { before, inside, after, gluons, .. } => {
            let y = m.new_index();
            let (x, g) = m.chain(gluons, y, open);
            let (b, eb) = m.string(before, open);
            let (i, ei) = m.string(inside, open);
            let (a, ea) = m.string(after, open);
            times(&times(&times(&times(&with_open([a, vec![y], i, vec![x], b].concat()), &g), &eb), &ei), &ea)
        }
        Kind::Quarks { legs, .. } => {
            let cur = legs.iter().find_map(|l| if let Leg::Gluon(c) = l { if c.set() & 8 != 0 { return Some(*c); } None } else { None }).unwrap();
            let (w, e) = m.string(legs, open);
            let t = tops(&mut m, cur);
            times(&times(&t, &e), &vec![Term { traces: vec![w], ..Term::scalar() }])
        }
        Kind::Gluons { .. } | Kind::Ghosts { .. } => {
            let v: Vec<Vertex> = match k { Kind::Gluons { vertices } => vertices.clone(), Kind::Ghosts { legs } => legs.iter().map(|c| Vertex::Three(*c)).collect(), _ => unreachable!() };
            let cur = v.iter().flat_map(|v| match v { Vertex::Three(c) => vec![*c], Vertex::Four(a, b, _) => vec![*a, *b] }).find(|c| c.set() & 8 != 0).unwrap();
            let i = m.new_index();
            let (o, e) = m.chain(&v, i, open);
            let t = tops(&mut m, cur);
            times(&t, &rename(e, o, i))
        }
        Kind::Exchange { crossed, .. } => {
            // (T^a T^b) x (T^b T^a), or x (T^a T^b) if the light line runs the other way.
            let real = |v: &[(i32, i128, i128)]| v.iter().map(|(n, a, b)| (*n, [Q::new(*a, *b), Q(0, 1)])).collect::<Poly>();
            let octet = if *crossed { real(&[(-1, -1, 1)]) } else { real(&[(1, 1, 2), (-1, -1, 1)]) };
            return [octet, real(&[(0, 1, 4), (-2, -1, 4)]), Poly::new()];
        }
    };
    reduce(&e)
}

pub fn basis(k: usize) -> Expr { match k { 0 => with_open(vec![0, 1]), 1 => with_open(vec![1, 0]), _ => times(&with_open(vec![]), &delta(0, 1)) } }
/// Colour charge of a leg with index c: gluon x -> (x c) - (c x), top c M, antitop -M c.
pub fn charge(leg: usize, c: u32, e: &Expr) -> Expr {
    let mut out = vec![];
    for t in e {
        match leg {
            0 | 1 => {
                for (sign, order) in [(1, [leg as u32, c]), (-1, [c, leg as u32])] {
                    let r = |w: &Word| -> Word { w.iter().flat_map(|x| if *x == leg as u32 { order.to_vec() } else { vec![*x] }).collect() };
                    out.push(Term { c: t.c.mul(Q(sign, 1)), open: t.open.as_ref().map(r), traces: t.traces.iter().map(r).collect(), ..t.clone() });
                }
            }
            2 => { let mut t = t.clone(); t.open.as_mut().unwrap().insert(0, c); out.push(t); }
            _ => { let mut t = t.clone(); t.open.as_mut().unwrap().push(c); t.c = t.c.mul(Q(-1, 1)); out.push(t); }
        }
    }
    out
}
/// [row][column] in the basis.
pub type Matrix = [[Poly; 3]; 3];
fn matrix(g: impl Fn(usize) -> Expr) -> Matrix { let c: Vec<[Poly; 3]> = (0..3).map(|k| reduce(&g(k))).collect(); std::array::from_fn(|r| std::array::from_fn(|k| c[k][r].clone())) }
pub fn pair(i: usize, j: usize) -> Matrix { matrix(|k| charge(i, 50, &charge(j, 50, &basis(k)))) }
/// i f^abc T_1^a T_3^b T_4^c
pub fn triple() -> Matrix { matrix(|k| scaled(&times(&charge(0, 50, &charge(2, 51, &charge(3, 52, &basis(k)))), &f(50, 51, 52)), Q(1, 1), 1)) }
/// Sum over colours of conj(basis r) times basis c.
pub fn gram() -> Matrix {
    // Trace of the reversed word times the word, as an open string closed by tr(x) = 2 * coefficient ... done by hand:
    // tr(T^b T^a T^a T^b) = N CF^2, tr(T^b T^a T^b T^a) = N CF (CF - N/2), tr(T^a T^a) = N CF, N (N^2 - 1).
    let p = |v: &[(i32, i128, i128)]| -> Poly { v.iter().map(|(n, a, b)| (*n, [Q::new(*a, *b), Q(0, 1)])).collect() };
    let same = p(&[(3, 1, 4), (1, -1, 2), (-1, 1, 4)]);
    let cross = p(&[(1, -1, 4), (-1, 1, 4)]);
    let mixed = p(&[(2, 1, 2), (0, -1, 2)]);
    let unit = p(&[(3, 1, 1), (1, -1, 1)]);
    [[same.clone(), cross.clone(), mixed.clone()], [cross, same, mixed.clone()], [mixed.clone(), mixed, unit]]
}
/// Products of colour charges in the quark channel, `[row][column]` on octet and singlet, for the
/// legs q, qbar, t, tbar in the order 12, 13, 14, 23, 24, 34.
pub fn quark_pairs() -> [Matrix; 6] {
    let p = |v: &[(i32, i128, i128)]| -> Poly { v.iter().map(|(n, a, b)| (*n, [Q::new(*a, *b), Q(0, 1)])).collect() };
    let none = Poly::new;
    let same: Matrix = [
        [p(&[(-1, 1, 2)]), none(), none()],
        [none(), p(&[(1, -1, 2), (-1, 1, 2)]), none()],
        [none(), none(), none()],
    ];
    let mixed = |sign: i128, octet: Poly| -> Matrix {
        [
            [octet, p(&[(0, sign, 1)]), none()],
            [p(&[(0, sign, 4), (-2, -sign, 4)]), none(), none()],
            [none(), none(), none()],
        ]
    };
    let direct = mixed(-1, p(&[(1, -1, 2), (-1, 1, 1)]));
    let crossed = mixed(1, p(&[(-1, -1, 1)]));
    [same.clone(), direct.clone(), crossed.clone(), crossed, direct, same]
}

#[cfg(test)]
mod tests {
    use super::*;
    use oneloop_live::amplitude::process;
    use oneloop_live::diagrams::COLOUR_UNIT;
    use oneloop_live::kinematics::Channel;

    /// At N = 3 every polynomial is the coefficient that the library finds with matrices.
    #[test]
    fn three_colours() {
        for channel in [Channel::Gg, Channel::Qqbar] {
            let list = &process(channel).diagrams;
            assert!(list.len() > 20);
            for d in list {
                for (p, c) in diagram(&d.kind).iter().zip(&d.colour) {
                    for (part, want) in [c.0, c.1].into_iter().enumerate() {
                        let sum = p.iter().fold(Q(0, 1), |s, (n, c)| {
                            let power = if *n < 0 { Q(1, 3i128.pow(-n as u32)) } else { Q(3i128.pow(*n as u32), 1) };
                            s.add(c[part].mul(power))
                        });
                        assert_eq!(sum, Q::new(want as i128, COLOUR_UNIT as i128), "{:?}", d.kind);
                    }
                }
            }
        }
    }

    /// The charges of all legs add up to nothing on every state.
    #[test]
    fn charge_conservation() {
        let gluons = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)].map(|(i, j)| pair(i, j));
        for (pairs, beam, size) in [(gluons, vec![(1, 1, 1)], 3), (quark_pairs(), vec![(1, 1, 2), (-1, -1, 2)], 2)] {
            for (leg, with) in [[0, 1, 2], [0, 3, 4], [1, 3, 5], [2, 4, 5]].into_iter().enumerate() {
                let casimir = if leg < 2 { beam.clone() } else { vec![(1, 1, 2), (-1, -1, 2)] };
                for r in 0..size {
                    for c in 0..size {
                        let mut sum = Poly::new();
                        for k in with {
                            for (n, x) in &pairs[k][r][c] {
                                poly_add(&mut sum, *n, *x);
                            }
                        }
                        if r == c {
                            for (n, a, b) in &casimir {
                                poly_add(&mut sum, *n, [Q::new(*a, *b), Q(0, 1)]);
                            }
                        }
                        assert!(sum.is_empty(), "leg {leg}, {r} {c}: {sum:?}");
                    }
                }
            }
        }
    }
}
