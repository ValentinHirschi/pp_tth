//! External states, Born, tree top current, tensor structures and helicity-summed weights (MPFR complex).
//! Conventions as documented by the archived package (Peskin-Schroeder, chiral representation, helicity spinors,
//! centre-of-mass transverse gluon vectors; B = -i x diagram; g_s = |g_Htt| = 1).
use crate::exact::q;
use crate::num::*;
use std::collections::BTreeMap;
use symbolica::domains::float::{Float, Real, SingleFloat};
use symbolica::domains::rational::Rational;

pub type V4 = [C; 4];
pub type M4 = [[C; 4]; 4];

#[derive(Clone)]
pub struct Event {
    pub p: Vec<[Float; 4]>,
    pub mt: Float,
}

pub fn mdot(a: &V4, b: &V4) -> C {
    a[0].mul(&b[0]).sub(&a[1].mul(&b[1])).sub(&a[2].mul(&b[2])).sub(&a[3].mul(&b[3]))
}
pub fn rdot(a: &[Float; 4], b: &[Float; 4]) -> Float {
    a[0].clone() * &b[0] - a[1].clone() * &b[1] - a[2].clone() * &b[2] - a[3].clone() * &b[3]
}
pub fn cv(p: &[Float; 4]) -> V4 {
    [C::real(p[0].clone()), C::real(p[1].clone()), C::real(p[2].clone()), C::real(p[3].clone())]
}
fn vzero() -> V4 {
    [C::zero(), C::zero(), C::zero(), C::zero()]
}
fn vadd(a: &V4, b: &V4) -> V4 {
    [a[0].add(&b[0]), a[1].add(&b[1]), a[2].add(&b[2]), a[3].add(&b[3])]
}
fn vsub(a: &V4, b: &V4) -> V4 {
    [a[0].sub(&b[0]), a[1].sub(&b[1]), a[2].sub(&b[2]), a[3].sub(&b[3])]
}
fn vscale(a: &V4, s: &C) -> V4 {
    [a[0].mul(s), a[1].mul(s), a[2].mul(s), a[3].mul(s)]
}
fn mzero() -> M4 {
    std::array::from_fn(|_| std::array::from_fn(|_| C::zero()))
}

/// gamma^mu, chiral representation
pub fn gammas() -> [M4; 4] {
    let o = C::one();
    let z = C::zero();
    let i = C::i();
    let s: [[[C; 2]; 2]; 4] = [
        [[o.clone(), z.clone()], [z.clone(), o.clone()]],
        [[z.clone(), o.clone()], [o.clone(), z.clone()]],
        [[z.clone(), i.neg()], [i.clone(), z.clone()]],
        [[o.clone(), z.clone()], [z.clone(), o.neg()]],
    ];
    std::array::from_fn(|mu| {
        let mut g = mzero();
        for a in 0..2 {
            for b in 0..2 {
                g[a][2 + b] = s[mu][a][b].clone();
                g[2 + a][b] = if mu == 0 { s[mu][a][b].clone() } else { s[mu][a][b].neg() };
            }
        }
        g
    })
}

pub struct Kin {
    pub gam: [M4; 4],
}
impl Kin {
    pub fn new() -> Kin {
        Kin { gam: gammas() }
    }
    pub fn slash(&self, p: &V4) -> M4 {
        let sg = [1i64, -1, -1, -1];
        let mut out = mzero();
        for mu in 0..4 {
            let pm = p[mu].scale(&fi(sg[mu]));
            for i in 0..4 {
                for j in 0..4 {
                    if !self.gam[mu][i][j].is_zero() {
                        out[i][j] = out[i][j].add(&self.gam[mu][i][j].mul(&pm));
                    }
                }
            }
        }
        out
    }
}
fn mscale(a: &M4, s: &C) -> M4 {
    std::array::from_fn(|i| std::array::from_fn(|j| a[i][j].mul(s)))
}
fn row_mat(v: &[C; 4], a: &M4) -> [C; 4] {
    std::array::from_fn(|j| {
        let mut s = C::zero();
        for i in 0..4 {
            if !a[i][j].is_zero() && !v[i].is_zero() {
                s = s.add(&v[i].mul(&a[i][j]));
            }
        }
        s
    })
}
fn row_col(v: &[C; 4], u: &[C; 4]) -> C {
    let mut s = C::zero();
    for i in 0..4 {
        s = s.add(&v[i].mul(&u[i]));
    }
    s
}

struct Ang {
    n: Float,
    cth: Float,
    sth: Float,
    cph: Float,
    sph: Float,
}
fn angles(p: &[Float; 4]) -> Ang {
    let n = (p[1].clone() * &p[1] + p[2].clone() * &p[2] + p[3].clone() * &p[3]).sqrt();
    let mut cth = p[3].clone() / &n;
    if cth > fi(1) {
        cth = fi(1);
    }
    if cth < fi(-1) {
        cth = fi(-1);
    }
    let rho = (p[1].clone() * &p[1] + p[2].clone() * &p[2]).sqrt();
    let (cph, sph) = if rho.is_zero() { (fi(1), fzero()) } else { (p[1].clone() / &rho, p[2].clone() / &rho) };
    let sth = rho / &n;
    Ang { n, cth, sth, cph, sph }
}
fn hel2(p: &[Float; 4], h: i64) -> [C; 2] {
    let a = angles(p);
    let c2 = ((fi(1) + &a.cth) / &fi(2)).sqrt();
    let s2 = ((fi(1) - &a.cth) / &fi(2)).sqrt();
    let eip = C::new(a.cph, a.sph);
    if h > 0 { [C::real(c2), eip.scale(&s2)] } else { [eip.conj().scale(&s2).neg(), C::real(c2)] }
}
fn u_spinor(p: &[Float; 4], h: i64) -> [C; 4] {
    let n = angles(p).n;
    let xi = hel2(p, h);
    let wm = (p[0].clone() - &(n.clone() * &fi(h))).sqrt();
    let wp = (p[0].clone() + &(n * &fi(h))).sqrt();
    [xi[0].scale(&wm), xi[1].scale(&wm), xi[0].scale(&wp), xi[1].scale(&wp)]
}
fn v_spinor(p: &[Float; 4], h: i64) -> [C; 4] {
    let n = angles(p).n;
    let eta = hel2(p, -h);
    let a = (p[0].clone() + &(n.clone() * &fi(h))).sqrt();
    let b = -(p[0].clone() - &(n * &fi(h))).sqrt();
    [eta[0].scale(&a), eta[1].scale(&a), eta[0].scale(&b), eta[1].scale(&b)]
}
pub fn eps_in(p: &[Float; 4], h: i64) -> V4 {
    let a = angles(p);
    let e1 = [fzero(), a.cth.clone() * &a.cph, a.cth.clone() * &a.sph, -a.sth.clone()];
    let e2 = [fzero(), -a.sph.clone(), a.cph.clone(), fzero()];
    let r2 = fi(2).sqrt();
    std::array::from_fn(|k| C::new(-(e1[k].clone() * &fi(h)) / &r2, -(e2[k].clone()) / &r2))
}

pub const HEL: [[i64; 4]; 16] = {
    let mut h = [[0i64; 4]; 16];
    let mut i = 0;
    while i < 16 {
        let mut j = 0;
        while j < 4 {
            h[i][j] = 2 * ((i as i64 >> (3 - j)) & 1) - 1;
            j += 1;
        }
        i += 1;
    }
    h
};

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Ref {
    Beam,
    Top,
}
pub struct States {
    pub e1: V4,
    pub e2: V4,
    pub ubar: [C; 4],
    pub v: [C; 4],
}
pub fn states(k: &Kin, ev: &Event, h: &[i64; 4], r: Ref) -> States {
    let p1 = cv(&ev.p[0]);
    let p2 = cv(&ev.p[1]);
    let p3 = cv(&ev.p[2]);
    let mut e1 = eps_in(&ev.p[0], h[0]);
    let mut e2 = eps_in(&ev.p[1], h[1]);
    if r == Ref::Top {
        e1 = vsub(&e1, &vscale(&p1, &mdot(&e1, &p3).div(&mdot(&p1, &p3))));
        e2 = vsub(&e2, &vscale(&p2, &mdot(&e2, &p3).div(&mdot(&p2, &p3))));
    }
    let u = u_spinor(&ev.p[2], h[2]);
    let ubar = row_mat(&std::array::from_fn(|i| u[i].conj()), &k.gam[0]);
    States { e1, e2, ubar, v: v_spinor(&ev.p[3], h[3]) }
}

fn top_prop(k: &Kin, p: &V4, m: &Float) -> M4 {
    let den = mdot(p, p).sub(&C::real(m.clone() * m));
    let mut mm = k.slash(p);
    for i in 0..4 {
        mm[i][i] = mm[i][i].add(&C::real(m.clone()));
    }
    mscale(&mm, &C::i().div(&den))
}

fn ggg_current(ev: &Event, st: &States) -> V4 {
    let p1 = cv(&ev.p[0]);
    let p2 = cv(&ev.p[1]);
    let qv = vadd(&p1, &p2);
    let r = vscale(&qv, &C::ri(-1, 0));
    let kmp = vsub(&p1, &p2);
    let pmr = vsub(&p2, &r);
    let rmk = vsub(&r, &p1);
    let e12 = mdot(&st.e1, &st.e2);
    let a = mdot(&pmr, &st.e1);
    let b = mdot(&rmk, &st.e2);
    std::array::from_fn(|i| e12.mul(&kmp[i]).add(&st.e2[i].mul(&a)).add(&st.e1[i].mul(&b)))
}

#[derive(Clone, Copy, PartialEq)]
pub enum Tok {
    G1,
    G2,
    H,
    G,
}
/// ubar(p3) V1 S V2 S ... v(p4); with 'G' a free Lorentz index sigma -> 4 values
fn chain_one(k: &Kin, ev: &Event, st: &States, order: &[Tok], sig: usize) -> C {
    let p1 = cv(&ev.p[0]);
    let p2 = cv(&ev.p[1]);
    let p5 = cv(&ev.p[4]);
    let qv = vadd(&p1, &p2);
    let mut row = st.ubar.clone();
    let mut mom = cv(&ev.p[2]);
    for (idx, tok) in order.iter().enumerate() {
        let v = match tok {
            Tok::G => {
                mom = vsub(&mom, &qv);
                mscale(&k.gam[sig], &C::i())
            }
            Tok::G1 => {
                mom = vsub(&mom, &p1);
                mscale(&k.slash(&st.e1), &C::i())
            }
            Tok::G2 => {
                mom = vsub(&mom, &p2);
                mscale(&k.slash(&st.e2), &C::i())
            }
            Tok::H => {
                mom = vadd(&mom, &p5);
                let mut m = mzero();
                for i in 0..4 {
                    m[i][i] = C::ri(0, -1);
                }
                m
            }
        };
        row = row_mat(&row, &v);
        if idx + 1 < order.len() {
            row = row_mat(&row, &top_prop(k, &mom, &ev.mt));
        }
    }
    row_col(&row, &st.v)
}
pub fn chain_g(k: &Kin, ev: &Event, st: &States, order: &[Tok]) -> V4 {
    std::array::from_fn(|s| chain_one(k, ev, st, order, s))
}

pub struct BornC {
    pub f: C,
    pub ab: C,
    pub ba: C,
}
pub fn born_coeffs(k: &Kin, ev: &Event, st: &States, s: &Float) -> BornC {
    let u = ggg_current(ev, st);
    let mut cf = C::zero();
    for order in [[Tok::H, Tok::G], [Tok::G, Tok::H]] {
        let j = chain_g(k, ev, st, &order);
        let ms = C::new(fzero(), -(fi(1) / s));
        cf = cf.add(&C::ri(0, -1).mul(&mdot(&u, &j).mul(&ms)));
    }
    let (mut cab, mut cba) = (C::zero(), C::zero());
    let perms = [
        [Tok::G1, Tok::G2, Tok::H],
        [Tok::G1, Tok::H, Tok::G2],
        [Tok::G2, Tok::G1, Tok::H],
        [Tok::G2, Tok::H, Tok::G1],
        [Tok::H, Tok::G1, Tok::G2],
        [Tok::H, Tok::G2, Tok::G1],
    ];
    for o in perms {
        let dg = C::ri(0, -1).mul(&chain_one(k, ev, st, &o, 0));
        let i1 = o.iter().position(|t| *t == Tok::G1).unwrap();
        let i2 = o.iter().position(|t| *t == Tok::G2).unwrap();
        if i1 < i2 { cab = cab.add(&dg) } else { cba = cba.add(&dg) }
    }
    BornC { f: cf, ab: cab, ba: cba }
}

pub const PROJS: [&str; 6] = ["A1", "A2", "B1", "C2", "E211", "E212"];
pub fn structures(ev: &Event, st: &States, j: &V4) -> [C; 6] {
    let p1 = cv(&ev.p[0]);
    let p2 = cv(&ev.p[1]);
    let pp = mdot(&p1, &p2);
    let s = pp.add(&pp);
    let perp = |a: &V4, b: &V4| {
        mdot(a, b).sub(&mdot(a, &p1).mul(&mdot(&p2, b)).add(&mdot(a, &p2).mul(&mdot(&p1, b))).div(&pp))
    };
    let (e1, e2) = (&st.e1, &st.e2);
    let pe = mdot(&p2, e1).mul(&mdot(&p1, e2));
    [
        perp(e1, e2).mul(&mdot(&p1, j)),
        perp(e1, e2).mul(&mdot(&p2, j)),
        perp(e1, j).mul(&mdot(&p1, e2)),
        perp(e2, j).mul(&mdot(&p2, e1)),
        pe.mul(&mdot(&p1, j)).div(&s),
        pe.mul(&mdot(&p2, j)).div(&s),
    ]
}

// ------------------------------------------------------------------ colour (exact SU(3) Gram matrix)
/// basis X = c_AB (T^a T^b) + c_BA (T^b T^a) + c_1 delta^{ab} 1 ; <X|Y> = sum_ab Tr(X_ab^dagger Y_ab)
/// Gram over (AB, BA, 1): [[N C_F^2, -C_F/2, N C_F], [-C_F/2, N C_F^2, N C_F], [N C_F, N C_F, N (N^2-1)]]
pub fn colour_gram() -> [[Rational; 3]; 3] {
    let n = q(3, 1);
    let cf = q(4, 3);
    let ncf2 = &n * &(&cf * &cf);
    let mcf2 = -(&cf / &q(2, 1));
    let ncf = &n * &cf;
    let dd = &n * &q(8, 1);
    [[ncf2.clone(), mcf2.clone(), ncf.clone()], [mcf2, ncf2, ncf.clone()], [ncf.clone(), ncf, dd]]
}
/// coefficient vectors (Gaussian rationals) of F = f^{abc}T^c, AB, BA, D = d^{abc}T^c
pub fn colour_vectors() -> BTreeMap<&'static str, [(Rational, Rational); 3]> {
    let z = || (q(0, 1), q(0, 1));
    let mut m = BTreeMap::new();
    m.insert("F", [(q(0, 1), q(-1, 1)), (q(0, 1), q(1, 1)), z()]);
    m.insert("AB", [(q(1, 1), q(0, 1)), z(), z()]);
    m.insert("BA", [z(), (q(1, 1), q(0, 1)), z()]);
    m.insert("D", [(q(1, 1), q(0, 1)), (q(1, 1), q(0, 1)), (q(-1, 3), q(0, 1))]);
    m
}
pub fn colour_table() -> BTreeMap<(&'static str, &'static str), (Rational, Rational)> {
    let g = colour_gram();
    let v = colour_vectors();
    let mut t = BTreeMap::new();
    for (x, xv) in &v {
        for (y, yv) in &v {
            let (mut re, mut im) = (q(0, 1), q(0, 1));
            for i in 0..3 {
                for j in 0..3 {
                    // conj(x_i) y_j G_ij
                    let (a, b) = (&xv[i].0, -xv[i].1.clone());
                    let (c, d) = (&yv[j].0, &yv[j].1);
                    re += &((a * c - &b * d) * &g[i][j]);
                    im += &((a * d + &b * c) * &g[i][j]);
                }
            }
            t.insert((*x, *y), (re, im));
        }
    }
    t
}
/// numerical cross-check of the colour table with explicit Gell-Mann generators
pub fn gellmann() -> Vec<[[C; 3]; 3]> {
    let z = || C::zero();
    let h = |re: Float, im: Float| C::new(re / &fi(2), im / &fi(2));
    let mut t: Vec<[[C; 3]; 3]> = vec![];
    for a in 0..8 {
        let mut m: [[C; 3]; 3] = std::array::from_fn(|_| std::array::from_fn(|_| z()));
        match a {
            0 => {
                m[0][1] = h(fi(1), fzero());
                m[1][0] = h(fi(1), fzero());
            }
            1 => {
                m[0][1] = h(fzero(), fi(-1));
                m[1][0] = h(fzero(), fi(1));
            }
            2 => {
                m[0][0] = h(fi(1), fzero());
                m[1][1] = h(fi(-1), fzero());
            }
            3 => {
                m[0][2] = h(fi(1), fzero());
                m[2][0] = h(fi(1), fzero());
            }
            4 => {
                m[0][2] = h(fzero(), fi(-1));
                m[2][0] = h(fzero(), fi(1));
            }
            5 => {
                m[1][2] = h(fi(1), fzero());
                m[2][1] = h(fi(1), fzero());
            }
            6 => {
                m[1][2] = h(fzero(), fi(-1));
                m[2][1] = h(fzero(), fi(1));
            }
            _ => {
                let r3 = fi(3).sqrt();
                m[0][0] = h(fi(1) / &r3, fzero());
                m[1][1] = h(fi(1) / &r3, fzero());
                m[2][2] = h(fi(-2) / &r3, fzero());
            }
        }
        t.push(m);
    }
    t
}
pub fn m3mul(a: &[[C; 3]; 3], b: &[[C; 3]; 3]) -> [[C; 3]; 3] {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let mut s = C::zero();
            for k in 0..3 {
                s = s.add(&a[i][k].mul(&b[k][j]));
            }
            s
        })
    })
}
pub fn m3tr(a: &[[C; 3]; 3]) -> C {
    a[0][0].add(&a[1][1]).add(&a[2][2])
}
pub fn colour_table_numeric_dev() -> Float {
    let t = gellmann();
    let tab = colour_table();
    let id: [[C; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| if i == j { C::one() } else { C::zero() }));
    let vecs = colour_vectors();
    let mat = |name: &str, a: usize, b: usize| -> [[C; 3]; 3] {
        let v = &vecs[name];
        let ab = m3mul(&t[a], &t[b]);
        let ba = m3mul(&t[b], &t[a]);
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let c = |k: usize| C::new(fq(&v[k].0), fq(&v[k].1));
                let mut x = c(0).mul(&ab[i][j]).add(&c(1).mul(&ba[i][j]));
                if a == b {
                    x = x.add(&c(2).mul(&id[i][j]));
                }
                x
            })
        })
    };
    let mut worst = fzero();
    for x in ["F", "AB", "BA", "D"] {
        for y in ["F", "AB", "BA", "D"] {
            let mut s = C::zero();
            for a in 0..8 {
                for b in 0..8 {
                    let mx = mat(x, a, b);
                    let my = mat(y, a, b);
                    for i in 0..3 {
                        for j in 0..3 {
                            s = s.add(&mx[i][j].conj().mul(&my[i][j]));
                        }
                    }
                }
            }
            let (re, im) = &tab[&(x, y)];
            let d = s.sub(&C::new(fq(re), fq(im))).abs();
            worst = fmax(worst, &d);
        }
    }
    worst
}

// ------------------------------------------------------------------ weights
pub const SIDES: [&str; 2] = ["H next to t", "H next to tbar"];
pub fn side_order(side: &str) -> [Tok; 2] {
    if side == "H next to t" { [Tok::H, Tok::G] } else { [Tok::G, Tok::H] }
}
#[derive(Clone)]
pub struct HelRec {
    pub born: C,         // sum_col |B|^2 for this helicity
    pub ov: [C; 2],      // <B|COL_f>, <B|COL_d>
    pub t: [[C; 6]; 2],  // structures per Born side
}
pub struct Weights {
    pub born: C,
    pub w: [[[C; 6]; 2]; 2], // [side][c][P]
    pub per_hel: Vec<HelRec>,
    pub s: Float,
}
#[derive(Clone, Default)]
pub struct WOpts {
    pub drop_hel: Option<usize>,
    pub average: bool,
    pub e1_to_p1: bool,
    pub e2_to_p2: bool,
}
pub fn weights(k: &Kin, ev: &Event, r: Ref, o: &WOpts) -> Weights {
    let s = rdot(&ev.p[0], &ev.p[1]) * &fi(2);
    let ct = colour_table();
    let gq = |x: &(Rational, Rational)| C::new(fq(&x.0), fq(&x.1));
    let mut born = C::zero();
    let mut w: [[[C; 6]; 2]; 2] = std::array::from_fn(|_| std::array::from_fn(|_| std::array::from_fn(|_| C::zero())));
    let mut per = vec![];
    for (ih, h) in HEL.iter().enumerate() {
        if o.drop_hel == Some(ih) {
            continue;
        }
        let mut st = states(k, ev, h, r);
        if o.e1_to_p1 {
            st.e1 = cv(&ev.p[0]);
        }
        if o.e2_to_p2 {
            st.e2 = cv(&ev.p[1]);
        }
        let b = born_coeffs(k, ev, &st, &s);
        let bx = [("F", &b.f), ("AB", &b.ab), ("BA", &b.ba)];
        let mut bh = C::zero();
        for (x, cx) in &bx {
            for (y, cy) in &bx {
                bh = bh.add(&cx.conj().mul(cy).mul(&gq(&ct[&(*x, *y)])));
            }
        }
        let mut ov = [C::zero(), C::zero()];
        for (ic, col) in ["F", "D"].iter().enumerate() {
            for (x, cx) in &bx {
                ov[ic] = ov[ic].add(&cx.conj().mul(&gq(&ct[&(*x, *col)])));
            }
        }
        let mut t: [[C; 6]; 2] = std::array::from_fn(|_| std::array::from_fn(|_| C::zero()));
        for (is, side) in SIDES.iter().enumerate() {
            let j = chain_g(k, ev, &st, &side_order(side));
            t[is] = structures(ev, &st, &j);
            for c in 0..2 {
                for p in 0..6 {
                    w[is][c][p] = w[is][c][p].add(&ov[c].mul(&t[is][p]));
                }
            }
        }
        born = born.add(&bh);
        per.push(HelRec { born: bh, ov, t });
    }
    if o.average {
        let f = C::real(fi(1) / &fi(4));
        born = born.mul(&f);
        for a in w.iter_mut() {
            for b in a.iter_mut() {
                for x in b.iter_mut() {
                    *x = x.mul(&f);
                }
            }
        }
    }
    Weights { born, w, per_hel: per, s }
}

pub fn gram_dimless(ev: &Event) -> Float {
    let s = rdot(&ev.p[0], &ev.p[1]) * &fi(2);
    let mut m: Vec<Vec<Float>> = (0..4).map(|i| (0..4).map(|j| rdot(&ev.p[i], &ev.p[j])).collect()).collect();
    let mut det = fi(1);
    for c in 0..4 {
        let piv = (c..4).max_by(|&a, &b| fabs(&m[a][c]).partial_cmp(&fabs(&m[b][c])).unwrap()).unwrap();
        if piv != c {
            m.swap(piv, c);
            det = -det;
        }
        det = det * &m[c][c];
        for r in c + 1..4 {
            let f = m[r][c].clone() / &m[c][c];
            for k in c..4 {
                let x = m[c][k].clone() * &f;
                m[r][k] = m[r][k].clone() - &x;
            }
        }
    }
    det / &s.pow(4)
}
use symbolica::domains::float::FloatLike;
