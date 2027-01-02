//! Numerators of the diagrams as polynomials in the loop momentum, for every helicity.
//!
//! Internal gluons have D_s = 4 - 2e components. Five of them (four plus the direction of the extra loop momentum mu) are
//! summed explicitly, with i gamma5 as the fifth Dirac matrix. The other D_s - 5 = -1 - 2e directions are all alike:
//! their Dirac matrices anticommute through the line, which only flips the sign of every slashed vector between them.
use crate::diagrams::{Current, Diagram, Kind, Leg, Vertex};
use crate::kinematics::{cdot, rdot, Channel, Event, Spinor, Vector};
use crate::num::{Real, C};
use crate::poly::{tables, COUNT5};
use std::collections::HashMap;

/// Helicity index: bits 8, 4, 2, 1 for legs 1, 2, top, antitop; set means +1.
pub const LEG_BIT: [u8; 4] = [8, 4, 2, 1];

/// Values for all helicities; `dep` marks the helicity bits they depend on.
#[derive(Clone, Debug)]
pub struct Table<T> { pub v: [[C<T>; 4]; 16], pub dep: u8 }

pub type Poly<T> = Vec<C<T>>;
type SpinorPoly<T> = Vec<Spinor<T>>;
type GluonPoly<T> = Vec<[C<T>; 5]>;

pub fn gamma<T: Real>(mu: usize, x: &Spinor<T>) -> Spinor<T> {
    match mu {
        0 => [x[2], x[3], x[0], x[1]],
        1 => [x[3], x[2], -x[1], -x[0]],
        2 => [x[3].mul_i(3), x[2].mul_i(1), x[1].mul_i(1), x[0].mul_i(3)],
        3 => [x[2], -x[3], -x[0], x[1]],
        _ => [x[0].mul_i(3), x[1].mul_i(3), x[2].mul_i(1), x[3].mul_i(1)], // i gamma5
    }
}
pub fn bilinear<T: Real>(a: &Spinor<T>, b: &Spinor<T>) -> C<T> { a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3] }

/// The slash of a vector as the four different entries of its two off-diagonal blocks.
#[derive(Clone, Copy)]
struct Slash<T> { m: C<T>, p: C<T>, l: C<T>, r: C<T> }
impl<T: Real> Slash<T> {
    fn new(e: &Vector<T>) -> Self { let i2 = e[2].mul_i(1); Slash { m: e[0] - e[3], p: e[0] + e[3], l: e[1] - i2, r: e[1] + i2 } }
    #[inline(always)]
    fn act(&self, x: &Spinor<T>) -> Spinor<T> { [self.m * x[2] - self.l * x[3], self.p * x[3] - self.r * x[2], self.p * x[0] + self.l * x[1], self.r * x[0] + self.m * x[1]] }
}
fn to_c<T: Real>(p: &[T; 4]) -> Vector<T> { p.map(C::real) }
fn add4<T: Real>(a: &Spinor<T>, b: &Spinor<T>) -> Spinor<T> { std::array::from_fn(|i| a[i] + b[i]) }

/// Three-gluon vertex without colour: two incoming vectors, the third index open.
fn join<T: Real>(a: &Vector<T>, p: &[T; 4], b: &Vector<T>, q: &[T; 4]) -> Vector<T> {
    let ab = cdot(a, b);
    let aq = rdot(a, &std::array::from_fn(|m| q[m].mul_pow2(1) + p[m]));
    let bp = rdot(b, &std::array::from_fn(|m| -p[m].mul_pow2(1) - q[m]));
    std::array::from_fn(|m| ab.scale(p[m] - q[m]) + b[m] * aq + a[m] * bp)
}

pub struct Externals<'a, T> { pub ev: &'a Event<T>, currents: HashMap<Current, Table<T>>, lines: HashMap<(bool, bool, Vec<Leg>), Table<T>> }

impl<'a, T: Real> Externals<'a, T> {
    pub fn new(ev: &'a Event<T>) -> Self { Externals { ev, currents: HashMap::new(), lines: HashMap::new() } }

    /// Quark propagator on a column: (p-slash + m) / (p^2 - m^2) for the momentum of a set of legs.
    pub fn propagate(&self, s: u8, mass: u8, x: &Spinor<T>) -> Spinor<T> {
        let y = Slash::new(&to_c(&self.ev.sum[s as usize])).act(x);
        let m = T::line_mass(mass);
        let d = (self.ev.square[s as usize] - m * m).recip();
        std::array::from_fn(|i| (y[i] + x[i].scale(m)).scale(d))
    }

    pub fn current(&mut self, c: Current) -> Table<T> {
        if let Some(t) = self.currents.get(&c) { return t.clone(); }
        let ev = self.ev;
        let st = &ev.states;
        let sq = |s: u8| ev.square[s as usize].recip();
        let mut t = Table { v: [[C::ZERO; 4]; 16], dep: 0 };
        // Vector current of a column and a row.
        let vector = |row: &Spinor<T>, col: &Spinor<T>| -> Vector<T> { std::array::from_fn(|m| bilinear(row, &gamma(m, col))) };
        t.dep = match c { Current::G1 => 8, Current::G2 => 4, Current::G12 | Current::Beams => 12, Current::Tops | Current::TopsHiggs => 3, Current::TopsGluon(i, _) => 3 | LEG_BIT[i as usize] };
        for h in 0..16usize {
            let s = |leg: usize| &st[leg][(h >> (3 - leg)) & 1];
            t.v[h] = match c {
                Current::G1 => *s(0),
                Current::G2 => *s(1),
                Current::G12 => join(s(0), &ev.sum[1], s(1), &ev.sum[2]).map(|x| x.scale(sq(3)).mul_i(3)),
                Current::Beams => if (h >> 3 ^ h >> 2) & 1 == 0 { [C::ZERO; 4] } else { vector(s(1), s(0)).map(|x| x.scale(sq(3))) },
                Current::Tops => vector(s(2), s(3)).map(|x| x.scale(sq(12))),
                Current::TopsHiggs => {
                    let near = self.propagate(8 | 16, 1, s(3));
                    let a = vector(s(2), &near);
                    let b: Vector<T> = std::array::from_fn(|m| bilinear(s(2), &self.propagate(8 | 3, 1, &gamma(m, s(3)))));
                    std::array::from_fn(|m| -(a[m] + b[m]).scale(sq(28)))
                }
                Current::TopsGluon(i, k) => {
                    let g = 1u8 << i;
                    let all = 12 | g;
                    let e = s(i as usize);
                    let sl = Slash::new(e);
                    match k {
                        // Momentum on the inner line: antitop plus the open gluon = -(top + g).
                        0 => std::array::from_fn(|m| { let mut x = self.propagate(31 ^ 4 ^ g, 1, &gamma(m, s(3))); x = sl.act(&x); -bilinear(s(2), &x).scale(sq(all)) }),
                        1 => { let x = self.propagate(8 | g, 1, &sl.act(s(3))); vector(s(2), &x).map(|x| -x.scale(sq(all))) }
                        _ => { let tt = vector(s(2), s(3)).map(|x| x.scale(sq(12))); join(e, &ev.sum[g as usize], &tt, &ev.sum[12]).map(|x| x.scale(sq(all)).mul_i(3)) }
                    }
                }
            };
        }
        self.currents.insert(c, t.clone());
        t
    }

    /// Column (or row) spinor dressed with legs next to it; the last leg is followed by a propagator.
    fn dressed(&mut self, heavy: bool, column: bool, legs: &[Leg]) -> Table<T> {
        let key = (heavy, column, legs.to_vec());
        if let Some(t) = self.lines.get(&key) { return t.clone(); }
        let leg = match (heavy, column) { (true, true) => 3, (true, false) => 2, (false, true) => 0, (false, false) => 1 };
        let start = 1u8 << [0, 1, 2, 3][leg];
        let mut t = Table { v: std::array::from_fn(|h| self.ev.states[leg][(h >> (3 - leg)) & 1]), dep: LEG_BIT[leg] };
        let mut set = start;
        let order: Vec<Leg> = if column { legs.to_vec() } else { legs.iter().rev().copied().collect() };
        for l in order {
            set |= l.set();
            let cur = if let Leg::Gluon(c) = l { Some(self.current(c)) } else { None };
            if let Some(c) = &cur { t.dep |= c.dep; }
            for h in 0..16 {
                let sl = cur.as_ref().map(|c| Slash::new(&c.v[h]));
                let vertex = |x: &Spinor<T>| match &sl { Some(s) => s.act(x), None => *x };
                t.v[h] = if column { self.propagate(set, heavy as u8, &vertex(&t.v[h])) } else {
                    // Fermion flow leaves through the row: momentum on the inner line is minus that of the set.
                    std::array::from_fn(|j| { let mut e = [C::ZERO; 4]; e[j] = C::one(); bilinear(&t.v[h], &vertex(&self.propagate(31 ^ set, heavy as u8, &e))) })
                };
            }
        }
        self.lines.insert(key, t.clone());
        t
    }
}

/// Numerator and its part proportional to D_s - 5.
pub struct Numerator<T> { pub main: Poly<T>, pub extra: Poly<T> }

/// (+-(k + r)-slash + m) on a polynomial.
fn quark_line<T: Real>(x: &SpinorPoly<T>, r: &[T; 4], mass: u8, minus: bool) -> SpinorPoly<T> {
    let t = tables();
    let deg = t.degree5[x.len() - 1] as usize;
    let mut out = vec![[C::ZERO; 4]; COUNT5[deg + 1]];
    let sl = Slash::new(&to_c(&if minus { r.map(|v| -v) } else { *r }));
    for (i, v) in x.iter().enumerate() {
        let mut y = sl.act(v);
        if mass == 1 { let m = T::line_mass(1); y = add4(&y, &std::array::from_fn(|i| v[i].scale(m))); }
        out[i] = add4(&out[i], &y);
        for nu in 0..5 {
            let g = gamma(nu, v);
            let o = &mut out[t.up5[i][nu] as usize];
            // k-slash = k0 g0 - k1 g1 - k2 g2 - k3 g3 - mu g(mu)
            if (nu == 0) != minus { for j in 0..4 { o[j] += g[j]; } } else { for j in 0..4 { o[j] -= g[j]; } }
        }
    }
    out
}

fn gluon_vertex<T: Real>(w: &GluonPoly<T>, g: &Vector<T>, ra: &[T; 4], rb: &[T; 4]) -> GluonPoly<T> {
    let t = tables();
    let deg = t.degree5[w.len() - 1] as usize;
    let mut out = vec![[C::ZERO; 5]; COUNT5[deg + 1]];
    let c1: [T; 4] = std::array::from_fn(|m| ra[m].mul_pow2(1) - rb[m]); // r_in - P
    let c2: [T; 4] = std::array::from_fn(|m| rb[m].mul_pow2(1) - ra[m]); // P + r_out
    let g3 = rdot(g, &std::array::from_fn(|m| ra[m] + rb[m]));
    let two = T::int(2);
    for (i, v) in w.iter().enumerate() {
        let wv = [v[0], v[1], v[2], v[3]];
        let wg = cdot(&wv, g);
        let wc = rdot(&wv, &c2);
        for m in 0..4 { out[i][m] += wg.scale(c1[m]) + g[m] * wc - v[m] * g3; }
        out[i][4] -= v[4] * g3;
        for nu in 0..5 {
            let o = &mut out[t.up5[i][nu] as usize];
            o[nu] += wg;
            let s = |x: C<T>| if nu == 0 { x } else { -x };
            for m in 0..4 { o[m] += s(g[m] * v[nu]); }
            if nu < 4 { let k = s(g[nu]).scale(two); for m in 0..5 { o[m] -= v[m] * k; } }
        }
    }
    out
}
/// k + r as a vector of polynomials, times a polynomial; component m only.
fn add_momentum<T: Real>(out: &mut Poly<T>, p: &[C<T>], m: usize, r: &[T; 4], minus: bool) {
    let t = tables();
    for (i, v) in p.iter().enumerate() {
        let v = if minus { -*v } else { *v };
        if m < 4 { out[i] += v.scale(r[m]); }
        out[t.up5[i][m] as usize] += v;
    }
}
/// Longitudinal part on a gluon line of momentum K = k + r: w -> K (K.w).
fn longitudinal<T: Real>(w: &GluonPoly<T>, r: &[T; 4]) -> GluonPoly<T> {
    let deg = tables().degree5[w.len() - 1] as usize;
    let mut s = vec![C::ZERO; COUNT5[deg + 1]];
    for m in 0..5 { add_momentum(&mut s, &w.iter().map(|v| v[m]).collect::<Vec<_>>(), m, r, minus(m)); }
    let mut out = vec![[C::ZERO; 5]; COUNT5[deg + 2]];
    for m in 0..5 { let mut o = vec![C::ZERO; COUNT5[deg + 2]]; add_momentum(&mut o, &s, m, r, false); for (x, y) in out.iter_mut().zip(o) { x[m] = y; } }
    out
}
fn times_linear<T: Real>(l: &Poly<T>, g: &Vector<T>, r: &[T; 4], factor: i64) -> Poly<T> {
    // factor * k.g + r.g
    let t = tables();
    let deg = t.degree5[l.len() - 1] as usize;
    let mut out = vec![C::ZERO; COUNT5[deg + 1]];
    let c = rdot(g, r);
    let f = T::int(factor);
    for (i, v) in l.iter().enumerate() {
        out[i] += *v * c;
        for nu in 0..4 { out[t.up5[i][nu] as usize] += *v * g[nu].scale(if nu == 0 { f } else { -f }); }
    }
    out
}
fn four_gluon<T: Real>(w: &GluonPoly<T>, x: &Vector<T>, y: &Vector<T>, q: u8) -> GluonPoly<T> {
    let xy = cdot(x, y);
    w.iter().map(|v| {
        let wv = [v[0], v[1], v[2], v[3]];
        let (wx, wy) = (cdot(&wv, x), cdot(&wv, y));
        std::array::from_fn(|m| {
            let (xm, ym) = if m < 4 { (x[m], y[m]) } else { (C::ZERO, C::ZERO) };
            match q { 0 => wy * xm - v[m] * xy, 1 => wx * ym - v[m] * xy, _ => wx * ym - wy * xm }
        })
    }).collect()
}
fn add_product<T: Real>(out: &mut Poly<T>, a: &[C<T>], b: &[C<T>], minus: bool) {
    let t = tables();
    for (i, x) in b.iter().enumerate() {
        if x.is_zero() { continue; }
        let x = if minus { -*x } else { *x };
        for (j, y) in a.iter().enumerate() { if !y.is_zero() { out[t.mul5[j][i] as usize] += x * *y; } }
    }
}

/// The gluon lines of an open-line or exchange diagram, as positions in `lines`.
pub fn gluon_positions(d: &Diagram) -> Vec<usize> {
    let n = d.lines.len();
    match &d.kind {
        Kind::Line { inside, gluons, .. } => (0..=gluons.len()).map(|i| (inside.len() + 2 + i) % n).collect(),
        Kind::Exchange { inside, .. } => vec![0, inside.len() + 2],
        _ => vec![],
    }
}

/// Rows psi-bar gamma^nu.
fn row_gammas<T: Real>(r: &Spinor<T>) -> [Spinor<T>; 5] { std::array::from_fn(|nu| std::array::from_fn(|j| { let mut e = [C::ZERO; 4]; e[j] = C::one(); bilinear(r, &gamma(nu, &e)) })) }

/// Distinct helicity configurations of a dependence mask.
fn representatives(dep: u8) -> impl Iterator<Item = usize> { (0..16usize).filter(move |h| h & !(dep as usize) == 0) }

/// Metric sign of a gluon component.
fn minus(m: usize) -> bool { m > 0 }

impl<T: Real> Externals<'_, T> {
    /// Quark line through the loop: result[start component 0..5, or 5 for the extra directions].
    fn quark_chain(&mut self, heavy: bool, before: &[Leg], inside: &[Leg], offsets: &[[T; 4]]) -> (HashMap<usize, Vec<SpinorPoly<T>>>, u8) {
        let c = self.dressed(heavy, true, before);
        let cur: Vec<Option<Table<T>>> = inside.iter().map(|l| if let Leg::Gluon(c) = l { Some(self.current(*c)) } else { None }).collect();
        let dep = cur.iter().flatten().fold(c.dep, |d, t| d | t.dep);
        let m = heavy as u8;
        let map = representatives(dep).map(|h| (h, (0..6).map(|mu| {
            let flip = mu == 5;
            let mut x: SpinorPoly<T> = vec![if flip { c.v[h] } else { gamma(mu, &c.v[h]) }];
            x = quark_line(&x, &offsets[0], m, flip);
            for (l, r) in cur.iter().zip(&offsets[1..]) {
                if let Some(e) = l { let s = Slash::new(&if flip { e.v[h].map(|v| -v) } else { e.v[h] }); for v in x.iter_mut() { *v = s.act(v); } }
                x = quark_line(&x, r, m, flip);
            }
            x
        }).collect())).collect();
        (map, dep)
    }

    /// `special`: this line of the chain carries K^mu K^nu instead of the metric.
    fn gluon_chain(&mut self, v: &[Vertex], offsets: &[[T; 4]], special: Option<usize>) -> (HashMap<usize, (Vec<GluonPoly<T>>, Poly<T>)>, u8) {
        let cur: Vec<Vec<Table<T>>> = v.iter().map(|x| match x { Vertex::Three(c) => vec![self.current(*c)], Vertex::Four(a, b, _) => vec![self.current(*a), self.current(*b)] }).collect();
        let dep = cur.iter().flatten().fold(0, |d, t| d | t.dep);
        let map = representatives(dep).map(|h| {
            let full = (0..5).map(|nu| {
                let mut w: GluonPoly<T> = vec![[C::ZERO; 5]];
                w[0][nu] = C::one();
                if special == Some(0) { w = longitudinal(&w, &offsets[0]); }
                for (i, x) in v.iter().enumerate() { w = match x { Vertex::Three(_) => gluon_vertex(&w, &cur[i][0].v[h], &offsets[i], &offsets[i + 1]), Vertex::Four(_, _, q) => four_gluon(&w, &cur[i][0].v[h], &cur[i][1].v[h], *q) }; if special == Some(i + 1) { w = longitudinal(&w, &offsets[i + 1]); } }
                w
            }).collect();
            let mut l: Poly<T> = vec![C::one()];
            for (i, x) in v.iter().enumerate() {
                l = match x {
                    Vertex::Three(_) => times_linear(&l, &cur[i][0].v[h], &std::array::from_fn(|m| offsets[i][m] + offsets[i + 1][m]), 2).into_iter().map(|c| -c).collect(),
                    Vertex::Four(_, _, 2) => vec![C::ZERO; l.len()],
                    Vertex::Four(..) => { let xy = -cdot(&cur[i][0].v[h], &cur[i][1].v[h]); l.into_iter().map(|c| c * xy).collect() }
                };
            }
            (h, (full, l))
        }).collect();
        (map, dep)
    }

    /// Numerators for all helicities. `None` where a massless current vanishes.
    pub fn numerators(&mut self, d: &Diagram) -> Vec<Option<Numerator<T>>> {
        let n = d.lines.len();
        let off: Vec<[T; 4]> = (0..=n).map(|i| self.ev.sum[d.lines[i % n].0 as usize]).collect();
        let count = COUNT5[d.rank];
        let used: Vec<usize> = (0..16).filter(|h| self.ev.channel == Channel::Gg || (h >> 3 ^ h >> 2) & 1 == 1).collect();
        let mut out: Vec<Option<Numerator<T>>> = (0..16).map(|_| None).collect();
        let t = tables();
        match &d.kind {
            Kind::Line { heavy, before, inside, after, gluons } => {
                let nq = inside.len() + 1;
                let (chain, cd) = self.quark_chain(*heavy, before, inside, &off[1..=nq]);
                let row = self.dressed(*heavy, false, after);
                let (glue, gd) = self.gluon_chain(gluons, &off[nq + 1..], None);
                for &h in &used {
                    let x = &chain[&(h & cd as usize)];
                    let r = &row.v[h];
                    let rows = row_gammas(r);
                    let (full, l) = &glue[&(h & gd as usize)];
                    let mut main = vec![C::ZERO; count];
                    for mu in 0..5 {
                        if gluons.is_empty() {
                            for (o, v) in main.iter_mut().zip(&x[mu]) { let b = bilinear(&rows[mu], v); if minus(mu) { *o -= b } else { *o += b } }
                        } else {
                            for nu in 0..5 {
                                let q: Poly<T> = x[mu].iter().map(|v| bilinear(&rows[nu], v)).collect();
                                let g: Poly<T> = full[nu].iter().map(|w| w[mu]).collect();
                                add_product(&mut main, &q, &g, minus(mu));
                            }
                        }
                    }
                    let q: Poly<T> = x[5].iter().map(|v| bilinear(r, v)).collect();
                    let mut extra = vec![C::ZERO; count];
                    add_product(&mut extra, &q, l, false);
                    out[h] = Some(Numerator { main, extra });
                }
            }
            Kind::Exchange { before, inside, after, crossed } => {
                let nq = inside.len() + 1;
                let (chain, cd) = self.quark_chain(true, before, inside, &off[1..=nq]);
                let row = self.dressed(true, false, after);
                let light = &off[nq + 2];
                let st = &self.ev.states;
                for &h in &used {
                    let x = &chain[&(h & cd as usize)];
                    let r = &row.v[h];
                    let (u, vb) = (&st[0][h >> 3 & 1], &st[1][h >> 2 & 1]);
                    let mut main = vec![C::ZERO; count];
                    // The gluon with index nu leaves the top line behind the loop and is the first to reach the light line.
                    let first: Vec<SpinorPoly<T>> = (0..5).map(|a| quark_line(&vec![gamma(a, u)], light, 0, *crossed)).collect();
                    for mu in 0..5 { for nu in 0..5 {
                        let odd = (mu == 4) != (nu == 4);
                        let (inner, outer) = if *crossed { (mu, nu) } else { (nu, mu) };
                        let lam: Poly<T> = first[inner].iter().enumerate().map(|(i, v)| if t.odd[i] == odd { bilinear(vb, &gamma(outer, v)) } else { C::ZERO }).collect();
                        let q: Poly<T> = x[mu].iter().enumerate().map(|(i, v)| if t.odd[i] == odd { bilinear(r, &gamma(nu, v)) } else { C::ZERO }).collect();
                        add_product(&mut main, &q, &lam, minus(mu) != minus(nu));
                    } }
                    let even = |x: &SpinorPoly<T>, r: &Spinor<T>| -> Poly<T> { x.iter().enumerate().map(|(i, v)| if t.odd[i] { C::ZERO } else { bilinear(r, v) }).collect() };
                    let lam = even(&quark_line(&vec![*u], light, 0, !*crossed), vb);
                    let mut extra = vec![C::ZERO; count];
                    add_product(&mut extra, &even(&x[5], r), &lam, false);
                    out[h] = Some(Numerator { main, extra });
                }
            }
            Kind::Quarks { heavy, legs } => {
                let cur: Vec<Option<Table<T>>> = legs.iter().map(|l| if let Leg::Gluon(c) = l { Some(self.current(*c)) } else { None }).collect();
                for &h in &used {
                    let mut main = vec![C::ZERO; count];
                    for s in 0..4 {
                        let mut x: SpinorPoly<T> = vec![[C::ZERO; 4]];
                        x[0][s] = C::one();
                        for (i, c) in cur.iter().enumerate() {
                            if let Some(c) = c { let sl = Slash::new(&c.v[h]); for v in x.iter_mut() { *v = sl.act(v); } }
                            x = quark_line(&x, &off[i + 1], *heavy as u8, false);
                        }
                        for (o, v) in main.iter_mut().zip(&x) { *o += v[s]; }
                    }
                    out[h] = Some(Numerator { main, extra: vec![] });
                }
            }
            Kind::Gluons { vertices } => {
                let (glue, gd) = self.gluon_chain(vertices, &off, None);
                for &h in &used {
                    let (full, l) = &glue[&(h & gd as usize)];
                    let mut main = vec![C::ZERO; count];
                    for (nu, w) in full.iter().enumerate() { for (o, v) in main.iter_mut().zip(w) { *o += v[nu]; } }
                    out[h] = Some(Numerator { main, extra: l.clone() });
                }
            }
            Kind::Ghosts { legs } => {
                let cur: Vec<Table<T>> = legs.iter().map(|c| self.current(*c)).collect();
                for &h in &used {
                    let mut l: Poly<T> = vec![C::one()];
                    for (i, c) in cur.iter().enumerate() { l = times_linear(&l, &c.v[h], &off[i + 1], 1); }
                    out[h] = Some(Numerator { main: l, extra: vec![] });
                }
            }
        }
        out
    }

    /// Numerators with K^mu K^nu instead of the metric on one gluon line (`position` in `lines`), K the momentum of the line.
    /// Two powers of the loop momentum more than `numerators`. The directions beyond five do not contribute.
    pub fn longitudinal_numerators(&mut self, d: &Diagram, position: usize) -> Vec<Option<Poly<T>>> {
        let n = d.lines.len();
        let off: Vec<[T; 4]> = (0..=n).map(|i| self.ev.sum[d.lines[i % n].0 as usize]).collect();
        let count = COUNT5[d.rank + 2];
        let used: Vec<usize> = (0..16).filter(|h| self.ev.channel == Channel::Gg || (h >> 3 ^ h >> 2) & 1 == 1).collect();
        let mut out: Vec<Option<Poly<T>>> = (0..16).map(|_| None).collect();
        let t = tables();
        match &d.kind {
            Kind::Line { heavy, before, inside, after, gluons } => {
                let nq = inside.len() + 1;
                let (chain, cd) = self.quark_chain(*heavy, before, inside, &off[1..=nq]);
                let row = self.dressed(*heavy, false, after);
                let special = if position == 0 { gluons.len() } else { position - nq - 1 };
                let (glue, gd) = self.gluon_chain(gluons, &off[nq + 1..], Some(special));
                for &h in &used {
                    let x = &chain[&(h & cd as usize)];
                    let rows = row_gammas(&row.v[h]);
                    let full = &glue[&(h & gd as usize)].0;
                    let mut main = vec![C::ZERO; count];
                    for mu in 0..5 { for nu in 0..5 {
                        let q: Poly<T> = x[mu].iter().map(|v| bilinear(&rows[nu], v)).collect();
                        let g: Poly<T> = full[nu].iter().map(|w| w[mu]).collect();
                        add_product(&mut main, &q, &g, minus(mu));
                    } }
                    out[h] = Some(main);
                }
            }
            Kind::Exchange { before, inside, after, crossed } => {
                let nq = inside.len() + 1;
                let (chain, cd) = self.quark_chain(true, before, inside, &off[1..=nq]);
                let row = self.dressed(true, false, after);
                let light = &off[nq + 2];
                let st = &self.ev.states;
                for &h in &used {
                    let x = &chain[&(h & cd as usize)];
                    let rows = row_gammas(&row.v[h]);
                    let (u, vb) = (&st[0][h >> 3 & 1], &st[1][h >> 2 & 1]);
                    let first: Vec<SpinorPoly<T>> = (0..5).map(|a| quark_line(&vec![gamma(a, u)], light, 0, *crossed)).collect();
                    let mut main = vec![C::ZERO; count];
                    // Free index `a` on the ordinary gluon, sum over `s` with K on the special one.
                    for a in 0..5 {
                        let (mut heavy_line, mut light_line) = (vec![C::ZERO; COUNT5[nq + 1]], vec![C::ZERO; COUNT5[2]]);
                        for s in 0..5 {
                            let (mu, nu) = if position == 0 { (s, a) } else { (a, s) };
                            let odd = (mu == 4) != (nu == 4);
                            let (inner, outer) = if *crossed { (mu, nu) } else { (nu, mu) };
                            let pick = |v: &SpinorPoly<T>, r: &Spinor<T>| -> Poly<T> { v.iter().enumerate().map(|(i, v)| if t.odd[i] == odd { bilinear(r, v) } else { C::ZERO }).collect() };
                            add_momentum(&mut heavy_line, &pick(&x[mu], &rows[nu]), s, &off[position], minus(s));
                            add_momentum(&mut light_line, &pick(&first[inner], &row_gammas(vb)[outer]), s, &off[position], minus(s));
                        }
                        add_product(&mut main, &heavy_line, &light_line, minus(a));
                    }
                    out[h] = Some(main);
                }
            }
            _ => {}
        }
        out
    }

    /// Born amplitude per helicity and tree, and its derivative m d/dm with respect to the mass on internal lines.
    pub fn tree(&mut self, legs: &[Leg]) -> Vec<(C<T>, C<T>)> {
        let cur: Vec<Option<Table<T>>> = legs.iter().map(|l| if let Leg::Gluon(c) = l { Some(self.current(*c)) } else { None }).collect();
        (0..16usize).map(|h| {
            let mut x = self.ev.states[3][h & 1];
            let mut dx = [C::ZERO; 4];
            let mut set = 8;
            for (i, (l, c)) in legs.iter().zip(&cur).enumerate() {
                if let Some(c) = c { let s = Slash::new(&c.v[h]); x = s.act(&x); dx = s.act(&dx); }
                if i + 1 == legs.len() { break; }
                set |= l.set();
                x = self.propagate(set, 1, &x);
                // d/dm of 1/(p-slash - m) is its square.
                dx = self.propagate(set, 1, &add4(&dx, &x));
            }
            let r = &self.ev.states[2][h >> 1 & 1];
            // Powers of i are added by the caller.
            (bilinear(r, &x), bilinear(r, &dx))
        }).collect()
    }
}
