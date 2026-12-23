//! List of all one-loop diagrams, built from ordered sequences of tree currents around the loop,
//! with exact SU(3) colour coefficients. The only input is the content of the process.
use crate::kinematics::Channel;
use crate::num::C;
use crate::scalars::{Set, ALL};
use crate::tensors::{Lines, TensorPlan};

/// Off-shell gluons attached to a loop or to a quark line. Propagators are included.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Current {
    /// External gluon 1, 2 and both joined by a three-gluon vertex.
    G1, G2, G12,
    /// q qbar -> g*.
    Beams,
    /// g* -> t tbar without the Higgs boson, and with it.
    Tops, TopsHiggs,
    /// g* g_i -> t tbar: g_i next to the top, next to the antitop, on the gluon (i = 0, 1).
    TopsGluon(u8, u8),
}
impl Current {
    pub fn set(self) -> Set {
        match self { Current::G1 => 1, Current::G2 => 2, Current::G12 | Current::Beams => 3, Current::Tops => 12, Current::TopsHiggs => 28, Current::TopsGluon(i, _) => 12 | 1 << i }
    }
}

/// What attaches to a quark line.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Leg { Gluon(Current), Higgs }
impl Leg { pub fn set(self) -> Set { match self { Leg::Gluon(c) => c.set(), Leg::Higgs => 16 } } }

/// Vertices along a gluon line; the four-gluon vertex in its three colour parts.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Vertex { Three(Current), Four(Current, Current, u8) }
impl Vertex { pub fn set(self) -> Set { match self { Vertex::Three(c) => c.set(), Vertex::Four(a, b, _) => a.set() | b.set() } } }

#[derive(Clone, Debug)]
pub enum Kind {
    /// The loop gluon starts and ends on the same open quark line. Legs in the order from the column to the row spinor:
    /// before, inside and after the loop; then the vertices of the gluon line.
    Line { heavy: bool, before: Vec<Leg>, inside: Vec<Leg>, after: Vec<Leg>, gluons: Vec<Vertex> },
    /// Two gluons between the light and the top line. `crossed`: the light line runs against the loop.
    Exchange { before: Vec<Leg>, inside: Vec<Leg>, after: Vec<Leg>, crossed: bool },
    Quarks { heavy: bool, legs: Vec<Leg> },
    Gluons { vertices: Vec<Vertex> },
    Ghosts { legs: Vec<Current> },
}

#[derive(Clone, Debug)]
pub struct Diagram {
    pub kind: Kind,
    /// Line i stands before vertex i; line 0 has no offset.
    pub lines: Lines,
    pub rank: usize,
    pub routed: usize,
    /// Power of i, then a rational factor for symmetry and closed loops of fermions.
    pub phase: u8,
    pub factor: (i64, i64),
    /// Colour coefficients in units of 1/COLOUR_UNIT, real and imaginary part.
    pub colour: [(i64, i64); 3],
}
pub const COLOUR_UNIT: i64 = 1296;

/// One gluon line of one diagram with K^mu K^nu instead of its propagator: the line itself is gone.
#[derive(Clone, Debug)]
pub struct Longitudinal { pub diagram: usize, pub position: usize, pub routed: usize, pub rank: usize }

pub struct Process { pub channel: Channel, pub longitudinal: Vec<Longitudinal>, pub longitudinal_tensors: TensorPlan, pub diagrams: Vec<Diagram>, pub tensors: TensorPlan, pub trees: Vec<(Vec<Leg>, [(i64, i64); 3])>, pub scaleless: usize }
impl Process { pub fn colours(&self) -> usize { if self.channel == Channel::Gg { 3 } else { 2 } } }

// ---------------------------------------------------------------- colour

type Z = C<f64>;
type M3 = [[Z; 3]; 3];
const O: Z = C { re: 0.0, im: 0.0 };
fn mul(a: &M3, b: &M3) -> M3 { let mut r = [[O; 3]; 3]; for i in 0..3 { for j in 0..3 { for k in 0..3 { r[i][j] += a[i][k] * b[k][j]; } } } r }
fn trace(a: &M3) -> Z { a[0][0] + a[1][1] + a[2][2] }
fn unit3() -> M3 { let mut r = [[O; 3]; 3]; for i in 0..3 { r[i][i] = C::real(1.0); } r }

struct Colour { t: [M3; 8], f: [[[f64; 8]; 8]; 8] }
impl Colour {
    fn new() -> Self {
        let mut t = [[[O; 3]; 3]; 8];
        for (a, i, j, im) in [(0, 0, 1, false), (3, 0, 2, false), (5, 1, 2, false), (1, 0, 1, true), (4, 0, 2, true), (6, 1, 2, true)] {
            t[a][i][j] = if im { C::new(0.0, -0.5) } else { C::real(0.5) };
            t[a][j][i] = t[a][i][j].conj();
        }
        t[2][0][0] = C::real(0.5);
        t[2][1][1] = C::real(-0.5);
        let r = 0.5 / 3f64.sqrt();
        for (i, v) in [r, r, -2.0 * r].into_iter().enumerate() { t[7][i][i] = C::real(v); }
        let mut f = [[[0.0; 8]; 8]; 8];
        // f^abc = -2 i tr([T^a, T^b] T^c)
        for a in 0..8 { for b in 0..8 { let (x, y) = (mul(&t[a], &t[b]), mul(&t[b], &t[a])); for c in 0..8 { let z = trace(&mul(&x, &t[c])) - trace(&mul(&y, &t[c])); f[a][b][c] = 2.0 * z.im; } } }
        Colour { t, f }
    }
    /// Colour vector of an attached gluon; `open` replaces the currents that end on another quark line.
    fn vector(&self, c: Current, a: usize, b: usize, open: usize) -> [f64; 8] {
        let mut v = [0.0; 8];
        match c { Current::G1 => v[a] = 1.0, Current::G2 => v[b] = 1.0, Current::G12 => v = self.f[a][b], _ => v[open] = 1.0 }
        v
    }
    fn fund(&self, v: &[f64; 8]) -> M3 { let mut r = [[O; 3]; 3]; for (c, x) in v.iter().enumerate() { if *x != 0.0 { for i in 0..3 { for j in 0..3 { r[i][j] += self.t[c][i][j].scale(*x); } } } } r }
    /// Product along a quark line; later legs stand to the left.
    fn string(&self, legs: &[Leg], a: usize, b: usize, open: usize) -> M3 {
        legs.iter().fold(unit3(), |m, l| match l { Leg::Higgs => m, Leg::Gluon(c) => mul(&self.fund(&self.vector(*c, a, b, open)), &m) })
    }
    /// [in][out] matrix of a chain of gluon vertices.
    fn chain(&self, v: &[Vertex], a: usize, b: usize, open: usize) -> [[f64; 8]; 8] {
        let mut m = [[0.0; 8]; 8];
        for (i, r) in m.iter_mut().enumerate() { r[i] = 1.0; }
        for x in v {
            let mut s = [[0.0; 8]; 8];
            match *x {
                Vertex::Three(c) => { let w = self.vector(c, a, b, open); for i in 0..8 { for e in 0..8 { if w[e] != 0.0 { for o in 0..8 { s[i][o] += self.f[i][e][o] * w[e]; } } } } }
                Vertex::Four(x, y, q) => {
                    let (x, y) = (self.vector(x, a, b, open), self.vector(y, a, b, open));
                    let ad = |v: &[f64; 8]| -> [[f64; 8]; 8] { std::array::from_fn(|i| std::array::from_fn(|e| (0..8).map(|c| self.f[i][c][e] * v[c]).sum())) };
                    let (fx, fy) = (ad(&x), ad(&y));
                    for i in 0..8 { for o in 0..8 { s[i][o] = match q {
                        0 => -(0..8).map(|e| fx[i][e] * fy[o][e]).sum::<f64>(),
                        1 => -(0..8).map(|e| fy[i][e] * fx[o][e]).sum::<f64>(),
                        _ => (0..8).map(|e| self.f[i][o][e] * (0..8).map(|c| x[c] * fy[c][e]).sum::<f64>()).sum(),
                    } } }
                }
            }
            let old = m;
            for i in 0..8 { for o in 0..8 { m[i][o] = (0..8).map(|e| old[i][e] * s[e][o]).sum(); } }
        }
        m
    }
    /// Colour string of the top line of a current that contains it, per open index.
    fn tops(&self, cur: Current, a: usize, b: usize) -> Vec<M3> {
        (0..8).map(|c| match cur {
            Current::Tops | Current::TopsHiggs => self.t[c],
            Current::TopsGluon(i, k) => { let x = if i == 0 { a } else { b }; match k {
                0 => mul(&self.t[x], &self.t[c]),
                1 => mul(&self.t[c], &self.t[x]),
                _ => self.fund(&std::array::from_fn(|d| self.f[x][d][c])),
            } }
            _ => unreachable!(),
        }).collect()
    }
    /// Scalar colour factor of a closed loop with one open current.
    fn closed(&self, k: &Kind, a: usize, b: usize, open: usize) -> Z {
        match k {
            Kind::Quarks { legs, .. } => trace(&self.string(legs, a, b, open)),
            Kind::Gluons { vertices } => { let m = self.chain(vertices, a, b, open); C::real((0..8).map(|i| m[i][i]).sum()) }
            Kind::Ghosts { legs } => { let v: Vec<Vertex> = legs.iter().map(|c| Vertex::Three(*c)).collect(); let m = self.chain(&v, a, b, open); C::real((0..8).map(|i| m[i][i]).sum()) }
            _ => unreachable!(),
        }
    }
    fn line(&self, before: &[Leg], inside: &[Leg], after: &[Leg], gluons: &[Vertex], a: usize, b: usize, open: usize) -> M3 {
        let g = self.chain(gluons, a, b, open);
        let mid = self.string(inside, a, b, open);
        let mut m = [[O; 3]; 3];
        for y in 0..8 { let mut s = [[O; 3]; 3]; let mut any = false; for x in 0..8 { if g[y][x] != 0.0 { any = true; for i in 0..3 { for j in 0..3 { s[i][j] += self.t[x][i][j].scale(g[y][x]); } } } } if any { let p = mul(&mul(&self.t[y], &mid), &s); for i in 0..3 { for j in 0..3 { m[i][j] += p[i][j]; } } } }
        mul(&mul(&self.string(after, a, b, open), &m), &self.string(before, a, b, open))
    }

    /// Coefficients in the colour basis of the channel. The fit uses all entries of a set of external colours that fixes
    /// the coefficients; a rest that does not vanish is an error.
    fn project(&self, channel: Channel, k: &Kind) -> [(i64, i64); 3] {
        let mut x = [O; 3];
        match channel {
            Channel::Gg => {
                let (mut gram, mut rhs, mut data) = ([[O; 3]; 3], [O; 3], vec![]);
                for (a, b) in [(0, 0), (0, 1), (0, 3), (3, 7), (2, 7), (5, 5)] {
                    let m = match k {
                        Kind::Line { before, inside, after, gluons, .. } => self.line(before, inside, after, gluons, a, b, 0),
                        _ => {
                            let cur = closed_current(k);
                            let s = self.tops(cur, a, b);
                            let mut m = [[O; 3]; 3];
                            for c in 0..8 { let l = self.closed(k, a, b, c); if l.abs_f64() > 1e-14 { for i in 0..3 { for j in 0..3 { m[i][j] += l * s[c][i][j]; } } } }
                            m
                        }
                    };
                    let mut one = unit3();
                    if a != b { one = [[O; 3]; 3]; }
                    data.push(([mul(&self.t[a], &self.t[b]), mul(&self.t[b], &self.t[a]), one], m));
                }
                for (b, m) in &data { for i in 0..3 { for j in 0..3 { for p in 0..3 { rhs[p] += b[p][i][j].conj() * m[i][j]; for q in 0..3 { gram[p][q] += b[p][i][j].conj() * b[q][i][j]; } } } } }
                x = solve3(gram, rhs);
                for (b, m) in &data { for i in 0..3 { for j in 0..3 { let r = b[0][i][j] * x[0] + b[1][i][j] * x[1] + b[2][i][j] * x[2] - m[i][j]; assert!(r.abs_f64() < 1e-10, "colour factor outside the basis"); } } }
            }
            Channel::Qqbar => match k {
                Kind::Line { before, inside, after, gluons, .. } => {
                    let m = self.line(before, inside, after, gluons, 0, 0, 1);
                    x[0] = trace(&mul(&m, &self.t[1])).scale(2.0);
                    for i in 0..3 { for j in 0..3 { assert!((m[i][j] - x[0] * self.t[1][i][j]).abs_f64() < 1e-10); } }
                }
                Kind::Exchange { crossed, .. } => {
                    // Light [T^x T^y] (direct) times heavy [T^y T^x]; project with tr on (j,i)(k,l).
                    let mut m = vec![[[O; 3]; 3]; 9];
                    for p in 0..8 { for y in 0..8 {
                        let (l, h) = (if *crossed { mul(&self.t[y], &self.t[p]) } else { mul(&self.t[p], &self.t[y]) }, mul(&self.t[y], &self.t[p]));
                        for j in 0..3 { for i in 0..3 { if l[j][i].abs_f64() > 0.0 { for k in 0..3 { for n in 0..3 { m[3 * j + i][k][n] += l[j][i] * h[k][n]; } } } } }
                    } }
                    let basis = |j: usize, i: usize, k: usize, n: usize| -> [Z; 2] { [(0..8).fold(O, |s, c| s + self.t[c][j][i] * self.t[c][k][n]), C::real((i == j && k == n) as u8 as f64)] };
                    for j in 0..3 { for i in 0..3 { for k in 0..3 { for n in 0..3 { let b = basis(j, i, k, n); x[0] += b[0].conj() * m[3 * j + i][k][n].scale(0.5); x[1] += b[1].conj() * m[3 * j + i][k][n].scale(1.0 / 9.0); } } } }
                    for j in 0..3 { for i in 0..3 { for k in 0..3 { for n in 0..3 { let b = basis(j, i, k, n); assert!((b[0] * x[0] + b[1] * x[1] - m[3 * j + i][k][n]).abs_f64() < 1e-10); } } } }
                }
                _ => {
                    // One open index on both currents.
                    let both = |c: usize| match k {
                        Kind::Quarks { legs, .. } => trace(&self.string(legs, 0, 0, c)),
                        _ => self.closed(k, 0, 0, c),
                    };
                    x[0] = both(1);
                    assert!((x[0] - both(6)).abs_f64() < 1e-10);
                }
            },
        }
        x.map(|v| {
            let f = |r: f64| { let y = r * COLOUR_UNIT as f64; assert!((y - y.round()).abs() < 1e-6, "colour factor is not a multiple of 1/{COLOUR_UNIT}"); y.round() as i64 };
            (f(v.re), f(v.im))
        })
    }
}
fn solve3(mut a: [[Z; 3]; 3], mut b: [Z; 3]) -> [Z; 3] {
    for k in 0..3 { let p = a[k][k].recip(); for i in 0..3 { if i != k { let f = a[i][k] * p; for j in 0..3 { let t = a[k][j]; a[i][j] -= f * t; } let t = b[k]; b[i] -= f * t; } } }
    std::array::from_fn(|i| b[i] * a[i][i].recip())
}
fn currents(k: &Kind) -> Vec<Current> {
    let of = |v: &Vertex| match v { Vertex::Three(c) => vec![*c], Vertex::Four(a, b, _) => vec![*a, *b] };
    match k {
        Kind::Quarks { legs, .. } => legs.iter().filter_map(|l| if let Leg::Gluon(c) = l { Some(*c) } else { None }).collect(),
        Kind::Gluons { vertices } => vertices.iter().flat_map(of).collect(),
        Kind::Ghosts { legs } => legs.clone(),
        _ => vec![],
    }
}
/// The attached current that contains the top line.
fn closed_current(k: &Kind) -> Current { currents(k).into_iter().find(|c| c.set() & 8 != 0).expect("closed loop without the top line") }

// ---------------------------------------------------------------- enumeration

fn permutations<X: Clone>(v: &[X]) -> Vec<Vec<X>> {
    if v.is_empty() { return vec![vec![]]; }
    (0..v.len()).flat_map(|i| { let mut r = v.to_vec(); let x = r.remove(i); permutations(&r).into_iter().map(move |mut p| { p.insert(0, x.clone()); p }) }).collect()
}
/// Gluon lines with the given attachments in this order, including four-gluon vertices for neighbours.
fn gluon_lines(order: &[Current]) -> Vec<Vec<Vertex>> {
    if order.is_empty() { return vec![vec![]]; }
    let mut out: Vec<Vec<Vertex>> = gluon_lines(&order[1..]).into_iter().map(|mut v| { v.insert(0, Vertex::Three(order[0])); v }).collect();
    if order.len() > 1 { for q in 0..3 { for mut v in gluon_lines(&order[2..]) { v.insert(0, Vertex::Four(order[0], order[1], q)); out.push(v); } } }
    out
}
/// A four-gluon vertex does not know the order of its two attachments: keep one of them.
fn ordered(v: &[Vertex]) -> bool { v.iter().all(|x| if let Vertex::Four(a, b, _) = x { a.set() < b.set() } else { true }) }

struct Builder { channel: Channel, colour: Colour, tensors: TensorPlan, out: Vec<Diagram>, scaleless: usize }
impl Builder {
    fn push(&mut self, kind: Kind, sets: Vec<Set>, masses: Vec<u8>, rank: usize, phase: usize, factor: (i64, i64)) {
        let mut off = 0;
        let mut lines: Lines = sets.iter().zip(&masses).map(|(s, m)| { off |= s; (off & if off == ALL { 0 } else { ALL }, *m) }).collect();
        let light_like = |s: Set| s.count_ones() == 1 && s < 4 || (ALL ^ s).count_ones() == 1 && (ALL ^ s) < 4;
        if masses.iter().all(|m| *m == 0) && sets.len() == 2 && light_like(sets[0]) { self.scaleless += 1; return; }
        let colour = self.colour.project(self.channel, &kind);
        if colour.iter().all(|c| *c == (0, 0)) { return; }
        lines.sort_by_key(|l| l.0.count_ones());
        let routed = self.tensors.add(&lines, rank);
        self.out.push(Diagram { kind, lines, rank, routed, phase: (phase & 3) as u8, factor, colour });
    }
    /// Loops with a gluon that starts and ends on one open line.
    fn line(&mut self, heavy: bool, ends: (Set, Set), gluons: &[Current], higgs: bool) {
        let n = gluons.len();
        for mask in 0..1usize << n {
            let side: Vec<Current> = (0..n).filter(|i| mask >> i & 1 == 1).map(|i| gluons[i]).collect();
            let mut rest: Vec<Leg> = (0..n).filter(|i| mask >> i & 1 == 0).map(|i| Leg::Gluon(gluons[i])).collect();
            if higgs { rest.push(Leg::Higgs); }
            for order in permutations(&side) { for gl in gluon_lines(&order) {
                if !ordered(&gl) { continue; }
                for legs in permutations(&rest) {
                    for i in 0..=legs.len() { for j in i..=legs.len() {
                        let (b, m, a) = (legs[..i].to_vec(), legs[i..j].to_vec(), legs[j..].to_vec());
                        // Self-energies of external legs are part of the renormalisation.
                        if m.is_empty() && gl.is_empty() && (b.is_empty() || a.is_empty()) { continue; }
                        let union = |v: &[Leg]| v.iter().fold(0, |s, l| s | l.set());
                        let mut sets = vec![ends.0 | union(&b)];
                        sets.extend(m.iter().map(|l| l.set()));
                        sets.push(ends.1 | union(&a));
                        sets.extend(gl.iter().map(|v| v.set()));
                        let q = heavy as u8;
                        let masses: Vec<u8> = (0..=m.len()).map(|_| q).chain((0..=gl.len()).map(|_| 0)).collect();
                        let three = gl.iter().filter(|v| matches!(v, Vertex::Three(_))).count();
                        let four = gl.len() - three;
                        let phase = 2 * (legs.len() + 2) - 1 + 3 * (gl.len() + 1) + 3 * four;
                        self.push(Kind::Line { heavy, before: b, inside: m.clone(), after: a, gluons: gl.clone() }, sets, masses, m.len() + 1 + three, phase, (1, 1));
                    } }
                }
            } }
        }
    }
    fn closed(&mut self, gluons: &[Current], higgs: bool, light: bool, glue: bool) {
        let first = *gluons.last().unwrap();
        let mut legs: Vec<Leg> = gluons[..gluons.len() - 1].iter().map(|c| Leg::Gluon(*c)).collect();
        if higgs { legs.push(Leg::Higgs); }
        for mut p in permutations(&legs) {
            p.insert(0, Leg::Gluon(first));
            let n = p.len();
            let sets: Vec<Set> = p.iter().map(|l| l.set()).collect();
            for heavy in [true, false] { if heavy || light { self.push(Kind::Quarks { heavy, legs: p.clone() }, sets.clone(), vec![heavy as u8; n], n, 2 * n, (-1, 1)); } }
            if glue {
                let cur: Vec<Current> = p.iter().map(|l| if let Leg::Gluon(c) = l { *c } else { unreachable!() }).collect();
                self.push(Kind::Ghosts { legs: cur.clone() }, sets.clone(), vec![0; n], n, n, (-1, 1));
                self.push(Kind::Gluons { vertices: cur.iter().map(|c| Vertex::Three(*c)).collect() }, sets.clone(), vec![0; n], n, 3 * n, (1, 2));
            }
        }
        if glue && gluons.len() == 3 {
            // Bubbles with one four-gluon vertex.
            for single in 0..3 {
                let pair: Vec<Current> = (0..3).filter(|i| *i != single).map(|i| gluons[i]).collect();
                for q in 0..3 {
                    let v = vec![Vertex::Four(pair[0], pair[1], q), Vertex::Three(gluons[single])];
                    let sets: Vec<Set> = v.iter().map(|v| v.set()).collect();
                    self.push(Kind::Gluons { vertices: v }, sets, vec![0; 2], 1, 3 * 3, (1, 2));
                }
            }
        }
    }
}

pub fn build(channel: Channel) -> Process {
    let mut b = Builder { channel, colour: Colour::new(), tensors: TensorPlan::default(), out: vec![], scaleless: 0 };
    use Current::*;
    let trees: Vec<Vec<Leg>> = match channel {
        Channel::Gg => {
            for g in [vec![G1, G2], vec![G12]] { b.line(true, (8, 4), &g, true); }
            b.closed(&[G1, G2, TopsHiggs], false, true, true);
            b.closed(&[G12, TopsHiggs], false, true, true);
            b.closed(&[G1, G2, Tops], true, false, false);
            b.closed(&[G12, Tops], true, false, false);
            for k in 0..3 { b.closed(&[G1, TopsGluon(1, k)], true, false, false); b.closed(&[G2, TopsGluon(0, k)], true, false, false); }
            [vec![Leg::Gluon(G1), Leg::Gluon(G2), Leg::Higgs], vec![Leg::Gluon(G12), Leg::Higgs]].iter().flat_map(|l| permutations(l)).collect()
        }
        Channel::Qqbar => {
            b.line(true, (8, 4), &[Beams], true);
            b.line(false, (1, 2), &[TopsHiggs], false);
            b.closed(&[Beams, TopsHiggs], false, true, true);
            b.closed(&[Beams, Tops], true, false, false);
            for at in 0..3 { for crossed in [false, true] {
                let v = |i: usize| if i == at { vec![Leg::Higgs] } else { vec![] };
                let (before, inside, after) = (v(0), v(1), v(2));
                let h = |i: usize| if i == at { 16 } else { 0 };
                let mut sets = vec![8 | h(0)];
                if at == 1 { sets.push(16); }
                sets.push(4 | h(2));
                sets.extend(if crossed { [2, 1] } else { [1, 2] });
                let n = inside.len();
                let mut masses = vec![1; n + 1];
                masses.extend([0, 0, 0]);
                b.push(Kind::Exchange { before, inside, after, crossed }, sets, masses, n + 2, 5 + 3 + 6, (1, 1));
            } }
            permutations(&[Leg::Gluon(Beams), Leg::Higgs])
        }
    };
    // Trees are lines without a loop; their colour is that of the string.
    let trees = trees.into_iter().map(|t| { let c = tree_colour(channel, &t); (t, c) }).collect();
    // Only for q qbar: the g g diagrams have the Ward identity of the external gluons, and would need tensors of higher rank.
    let (mut longitudinal, mut longitudinal_tensors) = (vec![], b.tensors.sharing());
    if channel == Channel::Qqbar {
        for (diagram, d) in b.out.iter().enumerate() {
            for position in crate::numerators::gluon_positions(d) {
                let mut lines = d.lines.clone();
                lines.remove(position);
                let routed = longitudinal_tensors.add(&lines, d.rank + 2);
                longitudinal.push(Longitudinal { diagram, position, routed, rank: d.rank + 2 });
            }
        }
        assert_eq!(longitudinal_tensors.scalars.nodes.len(), b.tensors.scalars.nodes.len(), "the longitudinal part needs no new integrals");
    }
    Process { channel, longitudinal, longitudinal_tensors, diagrams: b.out, tensors: b.tensors, trees, scaleless: b.scaleless }
}

fn tree_colour(channel: Channel, legs: &[Leg]) -> [(i64, i64); 3] {
    let u = COLOUR_UNIT;
    if channel == Channel::Qqbar { return [(u, 0), (0, 0), (0, 0)]; }
    let g: Vec<Current> = legs.iter().filter_map(|l| if let Leg::Gluon(c) = l { Some(*c) } else { None }).collect();
    match g[..] {
        // The leg next to the row spinor comes last; f^abc T^c = -i [T^a, T^b].
        [Current::G2, Current::G1] => [(u, 0), (0, 0), (0, 0)],
        [Current::G1, Current::G2] => [(0, 0), (u, 0), (0, 0)],
        _ => [(0, -u), (0, u), (0, 0)],
    }
}
