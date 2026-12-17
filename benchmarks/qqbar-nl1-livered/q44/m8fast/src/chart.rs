//! Tensor moments of the equal-mass triangle on ONE real shear chart (c0p1 shear geometry, extended).
//!
//!   M[P, w, n] = int_simplex dx1 dx2 P(x1, x2) l(x)^n / D(x)^w,  w in {1, 0},  l = log(D - i0),
//!   D = 1 - a x1 - b x2 + a x1^2 + 2 c x1 x2 + b x2^2  (mt^2 units),  P real polynomial of degree <= 3.
//!
//! Shear x1 = t + alpha x2 (a alpha^2 + 2 c alpha + b = 0) makes D linear in x2: D = D_lo + B sigma with
//! sigma = x2 - x_lo(t) in [0, len(t)]. The sigma integral is EXACT (one-coordinate primitives):
//!   closed form, |w| = |B len / D_lo| >= 1/8:
//!     int_0^len sigma^k l^n / D = B^-(k+1) sum_j C(k,j) (-D_lo)^(k-j) [P_{j,n}]_{D_lo}^{D_hi}
//!     int_0^len sigma^k l^n     = B^-(k+1) sum_j C(k,j) (-D_lo)^(k-j) [P_{j+1,n}]_{D_lo}^{D_hi}
//!     P_{0,n} = l^{n+1}/(n+1),  P_{j,0} = y^j/j,  P_{j,n} = (y^j l^n - n P_{j,n-1})/j  (y = D - i0)
//!   series, |w| < 1/8 (D keeps its sign on the slice, log(D - i0) = l_lo + log(1 + w s)):
//!     int sigma^k l^n / D = len^(k+1)/D_lo sum_r C(n,r) l_lo^(n-r) sum_m a_{r,m} w^m/(m+k+1)
//!     int sigma^k l^n     = len^(k+1)      sum_r C(n,r) l_lo^(n-r) sum_m b_{r,m} w^m/(m+k+1)
//!     log^r(1+z) = sum_m b_{r,m} z^m,  log^r(1+z)/(1+z) = sum_m a_{r,m} z^m  (exact rational tables).
//! The outer t integral uses the c0p1 nested tanh-sinh rule, split at the vertices and every real edge zero;
//! per-level partial sums give the resolution estimate from one pass. Geometry code (edges, roots, tagged
//! endpoint distances) is copied from c0p1 c0.rs (pinned b80d2083) with the extension marked here.
use c0p1::c0::{shear_roots, Edge, Mode, NodeT, Tag};
use c0p1::num::*;
use c0p1::quad::Rule;
use numerica::domains::rational::Rational;

const EDGES: [Edge; 3] = [Edge::A, Edge::B, Edge::E];
pub const KMAX: usize = 3; // polynomial degree in sigma
pub const W0_NUM: i64 = 1;
pub const W0_DEN: i64 = 8; // series threshold |w| < 1/8 (frozen)

fn ei(e: Edge) -> usize {
    match e {
        Edge::A => 0,
        Edge::B => 1,
        Edge::E => 2,
    }
}

fn edge_roots(inv: &F, p: u32) -> Result<Option<(F, F)>, String> {
    let four = fi(p, 4);
    let gap = abs(&sub(inv, &four, p));
    if gap < pow2(-((p / 2) as i64), p) {
        return Err("edge invariant at threshold 4 mt^2".into());
    }
    if inv > &four {
        let one = fi(p, 1);
        let sq = sqrt(&sub(&one, &div(&four, inv, p), p), p);
        let lp = div(&add(&one, &sq, p), &fi(p, 2), p);
        let lm = div(&one, &mul(inv, &lp, p), p);
        Ok(Some((lp, lm)))
    } else {
        Ok(None)
    }
}

pub struct Geo {
    p: u32,
    inv: [F; 3],
    pub alpha: F,
    opa: F,
    roots: [Option<(F, F, F, F)>; 3],
    k1: F,
    k0: F,
}

impl Geo {
    pub fn new(a: &F, b: &F, e: &F, root: usize, mode: &Mode, p: u32) -> Result<Geo, String> {
        let two = fi(p, 2);
        let c = div(&sub(&add(a, b, p), e, p), &two, p);
        let rts = shear_roots(a, b, &c, p)?;
        let mut alpha = rts[root].clone();
        if let Some(eps) = &mode.perturb {
            alpha = mul(&alpha, &add(&fi(p, 1), eps, p), p);
        }
        let one = fi(p, 1);
        let opa = add(&one, &alpha, p);
        let lo = pow10(-6, p);
        let hi = pow10(6, p);
        for (nm, x) in [("alpha", abs(&alpha)), ("1+alpha", abs(&opa))] {
            if x < lo || x > hi {
                return Err(format!("chart ill-conditioned: |{nm}| outside [1e-6, 1e6]"));
            }
        }
        let aa = mul(a, &alpha, p);
        let k1 = mul(&two, &add(&aa, &c, p), p);
        let k0 = add(&aa, b, p);
        let mut g = Geo { p, inv: [a.clone(), b.clone(), e.clone()], alpha, opa, roots: [None, None, None], k1, k0 };
        for ed in EDGES {
            if let Some((lp, lm)) = edge_roots(&g.inv[ei(ed)], p)? {
                let tp = g.t_of(ed, &lp);
                let tm = g.t_of(ed, &lm);
                g.roots[ei(ed)] = Some((lp, lm, tp, tm));
            }
        }
        Ok(g)
    }
    fn lam(&self, ed: Edge, t: &F) -> F {
        let p = self.p;
        match ed {
            Edge::A => t.clone(),
            Edge::B => neg(&div(t, &self.alpha, p)),
            Edge::E => div(&sub(&fi(p, 1), t, p), &self.opa, p),
        }
    }
    fn dlam(&self, ed: Edge) -> F {
        let p = self.p;
        match ed {
            Edge::A => fi(p, 1),
            Edge::B => neg(&div(&fi(p, 1), &self.alpha, p)),
            Edge::E => neg(&div(&fi(p, 1), &self.opa, p)),
        }
    }
    fn t_of(&self, ed: Edge, l: &F) -> F {
        let p = self.p;
        match ed {
            Edge::A => l.clone(),
            Edge::B => neg(&mul(&self.alpha, l, p)),
            Edge::E => sub(&fi(p, 1), &mul(&self.opa, l, p), p),
        }
    }
    fn y_on(&self, ed: Edge, t: &F) -> F {
        match ed {
            Edge::A => fi(self.p, 0),
            _ => self.lam(ed, t),
        }
    }
    /// x2 on edge as an affine function of t: (slope, offset)  [extension]
    fn y_affine(&self, ed: Edge) -> (F, F) {
        let p = self.p;
        match ed {
            Edge::A => (fi(p, 0), fi(p, 0)),
            Edge::B => (neg(&div(&fi(p, 1), &self.alpha, p)), fi(p, 0)),
            Edge::E => (neg(&div(&fi(p, 1), &self.opa, p)), div(&fi(p, 1), &self.opa, p)),
        }
    }
    fn span(&self, ed: Edge) -> (F, F) {
        let p = self.p;
        let (u, v) = match ed {
            Edge::A => (fi(p, 0), fi(p, 1)),
            Edge::B => (fi(p, 0), neg(&self.alpha)),
            Edge::E => (fi(p, 1), neg(&self.alpha)),
        };
        if u < v {
            (u, v)
        } else {
            (v, u)
        }
    }
    fn d_edge(&self, ed: Edge, nd: &NodeT) -> F {
        let p = self.p;
        let inv = &self.inv[ei(ed)];
        match &self.roots[ei(ed)] {
            Some((_, _, tp, tm)) => {
                let dl = self.dlam(ed);
                let xp = mul(&dl, &nd.t_minus(tp, Tag::Root(ed, 0), p), p);
                let xm = mul(&dl, &nd.t_minus(tm, Tag::Root(ed, 1), p), p);
                mul(inv, &mul(&xp, &xm, p), p)
            }
            None => {
                let l = self.lam(ed, &nd.t);
                let one = fi(p, 1);
                sub(&one, &mul(inv, &mul(&l, &sub(&one, &l, p), p), p), p)
            }
        }
    }
}

fn sorted_breaks(mut v: Vec<(F, Tag)>, p: u32) -> Result<Vec<(F, Tag)>, String> {
    v.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap_or(std::cmp::Ordering::Equal));
    let range = sub(&v[v.len() - 1].0, &v[0].0, p);
    let tol = mul(&range, &pow2(-((p / 3) as i64), p), p);
    for w in v.windows(2) {
        if sub(&w[1].0, &w[0].0, p) < tol {
            return Err(format!("breakpoints {:?} and {:?} coincide within 2^-(p/3)", w[0].1, w[1].1));
        }
    }
    Ok(v)
}

/// bivariate polynomial, coefficient of x^i y^j at [i][j], total degree <= 3
#[derive(Clone)]
pub struct P2(pub [[F; 4]; 4]);
impl P2 {
    pub fn zero(p: u32) -> P2 {
        P2(std::array::from_fn(|_| std::array::from_fn(|_| fi(p, 0))))
    }
    /// from the m8hpc Poly layout (index i*4+j for x1^i x2^j), rounded to p
    pub fn from_m8(pl: &m8hpc::phys::Poly, p: u32) -> P2 {
        P2(std::array::from_fn(|i| std::array::from_fn(|j| if i + j <= 3 { rp(pl.0[i * 4 + j].clone(), p) } else { fi(p, 0) })))
    }
    fn mul_lin(&self, l: &[F; 3], p: u32) -> P2 {
        // multiply by (l0 + l1 x + l2 y), truncated at total degree 3
        let mut o = P2::zero(p);
        for i in 0..4 {
            for j in 0..4 {
                if i + j > 3 || self.0[i][j].is_zero() {
                    continue;
                }
                let c = &self.0[i][j];
                o.0[i][j] = add(&o.0[i][j], &mul(c, &l[0], p), p);
                if i + j + 1 <= 3 {
                    o.0[i + 1][j] = add(&o.0[i + 1][j], &mul(c, &l[1], p), p);
                    o.0[i][j + 1] = add(&o.0[i][j + 1], &mul(c, &l[2], p), p);
                }
            }
        }
        o
    }
    /// composition P(L1, L2) with affine forms L = l0 + l1 X + l2 Y (exact up to rounding at p)
    pub fn compose(&self, l1: &[F; 3], l2: &[F; 3], p: u32) -> P2 {
        let mut pw1 = vec![P2::one(p)];
        let mut pw2 = vec![P2::one(p)];
        for k in 1..4 {
            pw1.push(pw1[k - 1].mul_lin(l1, p));
            pw2.push(pw2[k - 1].mul_lin(l2, p));
        }
        let mut o = P2::zero(p);
        for i in 0..4 {
            for j in 0..4 {
                if i + j > 3 || self.0[i][j].is_zero() {
                    continue;
                }
                let prod = pw1[i].mul_poly(&pw2[j], p);
                for a in 0..4 {
                    for b in 0..4 {
                        if a + b <= 3 {
                            o.0[a][b] = add(&o.0[a][b], &mul(&self.0[i][j], &prod.0[a][b], p), p);
                        }
                    }
                }
            }
        }
        o
    }
    pub fn one(p: u32) -> P2 {
        let mut o = P2::zero(p);
        o.0[0][0] = fi(p, 1);
        o
    }
    fn mul_poly(&self, q: &P2, p: u32) -> P2 {
        let mut o = P2::zero(p);
        for i in 0..4 {
            for j in 0..4 {
                if i + j > 3 || self.0[i][j].is_zero() {
                    continue;
                }
                for a in 0..4 {
                    for b in 0..4 {
                        if i + j + a + b > 3 || q.0[a][b].is_zero() {
                            continue;
                        }
                        o.0[i + a][j + b] = add(&o.0[i + a][j + b], &mul(&self.0[i][j], &q.0[a][b], p), p);
                    }
                }
            }
        }
        o
    }
    /// swap x <-> y
    pub fn transpose(&self) -> P2 {
        P2(std::array::from_fn(|i| std::array::from_fn(|j| self.0[j][i].clone())))
    }
}

/// event-independent series tables: a_{r,m}, b_{r,m} (r <= RMAX) and 1/(m+k+1)
pub struct Tables {
    pub p: u32,
    pub mmax: usize,
    pub a: Vec<Vec<F>>,
    pub b: Vec<Vec<F>>,
    pub inv: Vec<F>,
}
pub const RMAX: usize = 2;
impl Tables {
    pub fn new(p: u32) -> Tables {
        // |w| < 1/8: |a_{r,m}| <= (1 + ln m)^2 <= 64 for m <= 4000, tail <= 64 * 8^-(m) * 8/7 < 2^-(p+8)
        let mmax = ((p as usize + 8 + 7) / 3) + 4;
        let z = Rational::from((0i64, 1i64));
        let mut b: Vec<Vec<Rational>> = vec![vec![z.clone(); mmax + 1]; RMAX + 1];
        b[0][0] = Rational::from((1i64, 1i64));
        for m in 1..=mmax {
            let sg = if m % 2 == 1 { 1i64 } else { -1i64 };
            b[1][m] = Rational::from((sg, m as i64));
        }
        for r in 2..=RMAX {
            for m in 0..=mmax {
                let mut acc = z.clone();
                for i in 1..m {
                    if b[r - 1][m - i].is_zero() {
                        continue;
                    }
                    acc = &acc + &(&b[1][i] * &b[r - 1][m - i]);
                }
                b[r][m] = acc;
            }
        }
        let mut a: Vec<Vec<Rational>> = vec![vec![z.clone(); mmax + 1]; RMAX + 1];
        for r in 0..=RMAX {
            let mut acc = z.clone();
            for m in 0..=mmax {
                // a_m = sum_i b_i (-1)^(m-i)  <=>  a_m = b_m - a_{m-1}
                acc = &b[r][m] - &acc;
                a[r][m] = acc.clone();
            }
        }
        let wp = p + 16;
        let cv = |x: &Rational| rp(fq(wp, x), p);
        Tables {
            p,
            mmax,
            a: a.iter().map(|v| v.iter().map(cv).collect()).collect(),
            b: b.iter().map(|v| v.iter().map(cv).collect()).collect(),
            inv: (0..=(mmax + KMAX + 2)).map(|m| div(&fi(p, 1), &fi(p, m as i64 + 1), p)).collect(),
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Wt {
    /// weight 1/D
    Inv,
    /// weight 1
    One,
}

pub struct Moments {
    /// cumulative level sums: lev[j][poly][n]
    pub lev: Vec<Vec<Vec<Cx>>>,
    pub nodes: usize,
    pub series_nodes: usize,
    pub nsub: usize,
    pub linres: F,
    pub alpha: F,
}

fn binom(n: usize, k: usize) -> i64 {
    let mut r: i64 = 1;
    for i in 0..k {
        r = r * (n - i) as i64 / (i + 1) as i64;
    }
    r
}

/// Inner exact integrals at one node: q[w][k][n] for k <= KMAX, n <= nmax.
#[allow(clippy::too_many_arguments)]
fn inner(dlo: &F, dhi: &F, bb: &F, len: &F, nmax: usize, mode: &Mode, pi_: &F, tb: &Tables, p: u32, series: &mut bool, force: Option<bool>) -> [Vec<Vec<Cx>>; 2] {
    let lg = |d: &F| ln_real_i0(d, mode.sigma, pi_, p);
    let mut qi: Vec<Vec<Cx>> = vec![vec![Cx::zero(p); nmax + 1]; KMAX + 1];
    let mut q0: Vec<Vec<Cx>> = vec![vec![Cx::zero(p); nmax + 1]; KMAX + 1];
    let blen = mul(bb, len, p);
    let use_series = if let Some(fs) = force {
        fs
    } else if dlo.is_zero() {
        false
    } else {
        let w = abs(&div(&blen, dlo, p));
        w < div(&fi(p, W0_NUM), &fi(p, W0_DEN), p)
    };
    *series = use_series;
    if use_series {
        let w = div(&blen, dlo, p);
        let ll = lg(dlo);
        // number of terms: 64 |w|^(M+1) * 8/7 < 2^-(p+8)
        let wf = w.to_f64().abs();
        let mcut = if wf == 0.0 {
            0
        } else {
            let need = (p as f64 + 8.0 + 7.0) / (-wf.log2());
            (need.ceil() as usize + 1).min(tb.mmax)
        };
        let mut t = vec![vec![fi(p, 0); RMAX + 1]; KMAX + 1];
        let mut u = vec![vec![fi(p, 0); RMAX + 1]; KMAX + 1];
        let mut wm = fi(p, 1);
        for m in 0..=mcut {
            if m > 0 {
                wm = mul(&wm, &w, p);
            }
            for r in 0..=nmax.min(RMAX) {
                let ca = if tb.a[r][m].is_zero() { None } else { Some(mul(&tb.a[r][m], &wm, p)) };
                let cb = if tb.b[r][m].is_zero() { None } else { Some(mul(&tb.b[r][m], &wm, p)) };
                for k in 0..=KMAX {
                    let iv = &tb.inv[m + k];
                    if let Some(x) = &ca {
                        t[k][r] = add(&t[k][r], &mul(x, iv, p), p);
                    }
                    if let Some(x) = &cb {
                        u[k][r] = add(&u[k][r], &mul(x, iv, p), p);
                    }
                }
            }
        }
        // powers of l_lo
        let mut lp = vec![Cx::real(fi(p, 1), p)];
        for n in 1..=nmax {
            lp.push(lp[n - 1].mul(&ll, p));
        }
        let mut lenk = len.clone();
        for k in 0..=KMAX {
            let pre_i = div(&lenk, dlo, p);
            for n in 0..=nmax {
                let mut si = Cx::zero(p);
                let mut s0 = Cx::zero(p);
                for r in 0..=n {
                    let c = fi(p, binom(n, r));
                    let l = lp[n - r].scale(&c, p);
                    si = si.add(&l.scale(&t[k][r], p), p);
                    s0 = s0.add(&l.scale(&u[k][r], p), p);
                }
                qi[k][n] = si.scale(&pre_i, p);
                q0[k][n] = s0.scale(&lenk, p);
            }
            lenk = mul(&lenk, len, p);
        }
    } else {
        let ends = [dlo, dhi];
        // P[e][j][n], j = 0..=KMAX+1
        let mut pt: Vec<Vec<Vec<Cx>>> = vec![];
        for y in ends {
            let l = lg(y);
            let mut lp = vec![Cx::real(fi(p, 1), p)];
            for n in 1..=(nmax + 1) {
                lp.push(lp[n - 1].mul(&l, p));
            }
            let mut tab = vec![vec![Cx::zero(p); nmax + 1]; KMAX + 2];
            for n in 0..=nmax {
                tab[0][n] = lp[n + 1].divr(&fi(p, n as i64 + 1), p);
            }
            let mut yj = fi(p, 1);
            for j in 1..=(KMAX + 1) {
                yj = mul(&yj, y, p);
                let jf = fi(p, j as i64);
                tab[j][0] = Cx::real(div(&yj, &jf, p), p);
                for n in 1..=nmax {
                    let t1 = lp[n].scale(&yj, p);
                    let t2 = tab[j][n - 1].scale(&fi(p, n as i64), p);
                    tab[j][n] = t1.sub(&t2, p).divr(&jf, p);
                }
            }
            pt.push(tab);
        }
        let dp: Vec<Vec<Cx>> = (0..=(KMAX + 1)).map(|j| (0..=nmax).map(|n| pt[1][j][n].sub(&pt[0][j][n], p)).collect()).collect();
        let mdl = neg(dlo);
        let mut mpow = vec![fi(p, 1)];
        for k in 1..=KMAX {
            mpow.push(mul(&mpow[k - 1], &mdl, p));
        }
        let ib = div(&fi(p, 1), bb, p);
        let mut ibk = ib.clone();
        for k in 0..=KMAX {
            for n in 0..=nmax {
                let mut si = Cx::zero(p);
                let mut s0 = Cx::zero(p);
                for j in 0..=k {
                    let c = mul(&fi(p, binom(k, j)), &mpow[k - j], p);
                    si = si.add(&dp[j][n].scale(&c, p), p);
                    s0 = s0.add(&dp[j + 1][n].scale(&c, p), p);
                }
                qi[k][n] = si.scale(&ibk, p);
                q0[k][n] = s0.scale(&ibk, p);
            }
            ibk = mul(&ibk, &ib, p);
        }
    }
    [qi, q0]
}

/// Moments of several polynomials (A-geometry chart invariants a, b, e in mt^2 units).
pub fn moments(a: &F, b: &F, e: &F, root: usize, mode: &Mode, rule: &Rule, tb: &Tables, polys: &[(P2, Wt)], nmax: usize) -> Result<Moments, String> {
    let p = rule.p;
    let g = Geo::new(a, b, e, root, mode, p)?;
    let pi_ = pi(p);
    let two = fi(p, 2);
    let mut br = vec![(fi(p, 0), Tag::V0), (fi(p, 1), Tag::V1), (neg(&g.alpha), Tag::V2)];
    for ed in EDGES {
        if let Some((_, _, tp, tm)) = &g.roots[ei(ed)] {
            br.push((tp.clone(), Tag::Root(ed, 0)));
            br.push((tm.clone(), Tag::Root(ed, 1)));
        }
    }
    let br = sorted_breaks(br, p)?;
    let nl = rule.jmax as usize + 1;
    let np = polys.len();
    let mut acc: Vec<Vec<Vec<Cx>>> = vec![vec![vec![Cx::zero(p); nmax + 1]; np]; nl];
    let mut nodes = 0usize;
    let mut series_nodes = 0usize;
    let mut linres = fi(p, 0);
    let mut nsub = 0usize;
    for w in br.windows(2) {
        let (tl, gl) = (&w[0].0, w[0].1);
        let (tr, gr) = (&w[1].0, w[1].1);
        let width = sub(tr, tl, p);
        let half = div(&width, &two, p);
        let mid = add(tl, &half, p);
        let mut act: Vec<(Edge, F)> = vec![];
        for ed in EDGES {
            let (u, v) = g.span(ed);
            if mid > u && mid < v {
                act.push((ed, g.y_on(ed, &mid)));
            }
        }
        if act.len() != 2 {
            return Err(format!("slice at t-mid has {} active edges", act.len()));
        }
        let (lo, hi) = if act[0].1 <= act[1].1 { (act[0].0, act[1].0) } else { (act[1].0, act[0].0) };
        let len_l = sub(&g.y_on(hi, tl), &g.y_on(lo, tl), p);
        let len_r = sub(&g.y_on(hi, tr), &g.y_on(lo, tr), p);
        let dlen = sub(&len_r, &len_l, p);
        nsub += 1;
        // [extension] per-subinterval composition: x1 = t + alpha (x_lo(t) + sigma), x2 = x_lo(t) + sigma,
        // x_lo = s_lo t + o_lo; polynomial in (t, sigma) -> q_k(t) coefficients
        let (slo, olo) = g.y_affine(lo);
        let one = fi(p, 1);
        let l1 = [mul(&g.alpha, &olo, p), add(&one, &mul(&g.alpha, &slo, p), p), g.alpha.clone()];
        let l2 = [olo.clone(), slo.clone(), one.clone()];
        let comp: Vec<P2> = polys.iter().map(|(pl, _)| pl.compose(&l1, &l2, p)).collect();
        for nd in &rule.nodes {
            let dl = mul(&half, &nd.dl, p);
            let dr = mul(&half, &nd.dr, p);
            let t = if dl <= dr { add(tl, &dl, p) } else { sub(tr, &dr, p) };
            let len = if dl <= dr {
                add(&len_l, &div(&mul(&dlen, &dl, p), &width, p), p)
            } else {
                sub(&len_r, &div(&mul(&dlen, &dr, p), &width, p), p)
            };
            let ndt = NodeT { t: t.clone(), dl, dr, gl, gr };
            let dlo = g.d_edge(lo, &ndt);
            let dhi = g.d_edge(hi, &ndt);
            let bb = sub(&mul(&g.k1, &t, p), &g.k0, p);
            let blen = mul(&bb, &len, p);
            let den = add(&add(&abs(&dlo), &abs(&dhi), p), &abs(&blen), p);
            if !den.is_zero() {
                let r = div(&abs(&sub(&sub(&dhi, &dlo, p), &blen, p)), &den, p);
                if r > linres {
                    linres = r;
                }
            }
            let mut ser = false;
            let q = inner(&dlo, &dhi, &bb, &len, nmax, mode, &pi_, tb, p, &mut ser, None);
            if ser {
                series_nodes += 1;
            }
            let wt = mul(&half, &nd.wb, p);
            // t powers
            let t2 = mul(&t, &t, p);
            let t3 = mul(&t2, &t, p);
            let tp = [fi(p, 1), t.clone(), t2, t3];
            let lv = nd.level as usize;
            for (ip, (_, kind)) in polys.iter().enumerate() {
                let cp = &comp[ip];
                let qq = match kind {
                    Wt::Inv => &q[0],
                    Wt::One => &q[1],
                };
                // coefficients of sigma^k: sum_m cp[m][k] t^m
                for n in 0..=nmax {
                    let mut s = Cx::zero(p);
                    for k in 0..=KMAX {
                        let mut ck = fi(p, 0);
                        let mut any = false;
                        for m in 0..=(3 - k) {
                            if !cp.0[m][k].is_zero() {
                                ck = add(&ck, &mul(&cp.0[m][k], &tp[m], p), p);
                                any = true;
                            }
                        }
                        if any {
                            s = s.add(&qq[k][n].scale(&ck, p), p);
                        }
                    }
                    acc[lv][ip][n] = acc[lv][ip][n].add(&s.scale(&wt, p), p);
                }
            }
            nodes += 1;
        }
    }
    // cumulative level sums times step
    let mut lev = vec![];
    let mut run: Vec<Vec<Cx>> = vec![vec![Cx::zero(p); nmax + 1]; np];
    for j in 0..nl {
        for ip in 0..np {
            for n in 0..=nmax {
                run[ip][n] = run[ip][n].add(&acc[j][ip][n], p);
            }
        }
        let h = rule.step(j as u32);
        lev.push(run.iter().map(|v| v.iter().map(|z| z.scale(&h, p)).collect()).collect());
    }
    Ok(Moments { lev, nodes, series_nodes, nsub, linres, alpha: g.alpha })
}

/// Heavy bubble moments Hd[r] = int_0^1 t(1-t) log^r(1 - a t(1-t) - i0), r <= nmax, per cumulative level.
pub fn heavy(a: &F, mode: &Mode, rule: &Rule, nmax: usize) -> Result<Vec<Vec<Cx>>, String> {
    let p = rule.p;
    let pi_ = pi(p);
    let two = fi(p, 2);
    let one = fi(p, 1);
    let mut br = vec![(fi(p, 0), Tag::V0), (fi(p, 1), Tag::V1)];
    let roots = edge_roots(a, p)?;
    if let Some((lp, lm)) = &roots {
        br.push((lp.clone(), Tag::Root(Edge::A, 0)));
        br.push((lm.clone(), Tag::Root(Edge::A, 1)));
    }
    let br = sorted_breaks(br, p)?;
    let nl = rule.jmax as usize + 1;
    let mut acc = vec![vec![Cx::zero(p); nmax + 1]; nl];
    for w in br.windows(2) {
        let (tl, gl) = (&w[0].0, w[0].1);
        let (tr, gr) = (&w[1].0, w[1].1);
        let width = sub(tr, tl, p);
        let half = div(&width, &two, p);
        for nd in &rule.nodes {
            let dl = mul(&half, &nd.dl, p);
            let dr = mul(&half, &nd.dr, p);
            let t = if dl <= dr { add(tl, &dl, p) } else { sub(tr, &dr, p) };
            let ndt = NodeT { t: t.clone(), dl: dl.clone(), dr: dr.clone(), gl, gr };
            let d = match &roots {
                Some((lp, lm)) => mul(a, &mul(&ndt.t_minus(lp, Tag::Root(Edge::A, 0), p), &ndt.t_minus(lm, Tag::Root(Edge::A, 1), p), p), p),
                None => sub(&one, &mul(a, &mul(&t, &sub(&one, &t, p), p), p), p),
            };
            // t(1-t) with endpoint distances where available
            let tt = if gl == Tag::V0 && dl <= dr {
                mul(&dl, &sub(&one, &dl, p), p)
            } else if gr == Tag::V1 && dr < dl {
                mul(&dr, &sub(&one, &dr, p), p)
            } else {
                mul(&t, &sub(&one, &t, p), p)
            };
            let l = ln_real_i0(&d, mode.sigma, &pi_, p);
            let wt = mul(&mul(&half, &nd.wb, p), &tt, p);
            let mut lpw = Cx::real(wt, p);
            let lv = nd.level as usize;
            for r in 0..=nmax {
                acc[lv][r] = acc[lv][r].add(&lpw, p);
                lpw = lpw.mul(&l, p);
            }
        }
    }
    let mut out = vec![];
    let mut run = vec![Cx::zero(p); nmax + 1];
    for j in 0..nl {
        for r in 0..=nmax {
            run[r] = run[r].add(&acc[j][r], p);
        }
        let h = rule.step(j as u32);
        out.push(run.iter().map(|z| z.scale(&h, p)).collect());
    }
    Ok(out)
}

/// Inner-integral self test helper (validation): returns (closed, series) for a forced branch.
pub fn inner_forced(dlo: &F, dhi: &F, bb: &F, len: &F, nmax: usize, tb: &Tables, p: u32, series: bool) -> [Vec<Vec<Cx>>; 2] {
    let mut s = false;
    inner(dlo, dhi, bb, len, nmax, &Mode::feynman(), &pi(p), tb, p, &mut s, Some(series))
}
