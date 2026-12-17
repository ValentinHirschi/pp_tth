//! Route A kernel (adapted from the project's earlier route-A kernel, a port of its reference sector decomposition) with FAMILY-SHARED evaluation: one sector
//! decomposition, one point set and one contour deformation / F / U / Jacobian evaluation per point serve every
//! member integrand (graph, part, piece, integer-power control) whose Feynman-parameter kinematics agree up to a
//! permutation of lines. Exponents, numerator tables and subtraction subsets stay per member.
//!   I = sum_r (-1/2)^r Gamma(nu - r - D/2)/prod Gamma(nu_i) int dx delta(1-sum x) prod x_i^{nu_i-1}
//!       U^{nu - D - 2r} F^{D/2 - nu + r} N_r(w),  w = x/U.
use crate::cx::*;
use crate::dirac::Table;
use crate::exact::*;
use crate::graph::{Kin, Prop};
use std::collections::BTreeMap;

pub type Poly = BTreeMap<Vec<i32>, f64>;

pub fn fmatrix(q: &[[f64; 4]], m: &[f64]) -> Vec<Vec<f64>> {
    let n = q.len();
    let mut f = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in i..n {
            let c = if i == j {
                m[i] * m[i]
            } else {
                let d = [q[i][0] - q[j][0], q[i][1] - q[j][1], q[i][2] - q[j][2], q[i][3] - q[j][3]];
                m[i] * m[i] + m[j] * m[j] - crate::dirac::mdot(&d, &d)
            };
            f[i][j] = c;
            f[j][i] = c;
        }
    }
    f
}

/// exact kinematic matrix Y_ij = m_i^2 + m_j^2 - (q_i - q_j)^2 (Rational via the exact Gram matrix), rounded once
pub fn fmatrix_x(props: &[Prop], k: &Kin) -> Vec<Vec<f64>> {
    let n = props.len();
    let mut f = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in i..n {
            let c = if i == j {
                round1(&props[i].m2x)
            } else {
                let d = xsub(&props[i].qx, &props[j].qx);
                round1(&(props[i].m2x.clone() + &props[j].m2x - &k.dot(&d, &d)))
            };
            f[i][j] = c;
            f[j][i] = c;
        }
    }
    f
}

/// F polynomial from Y: only EXACT zeros are dropped (the inputs are exact); nonzero entries below tol x max are
/// kept and returned as `tiny` (genuine small virtualities are preserved, never projected onto a shell)
pub fn fpoly(fm: &[Vec<f64>], tol: f64) -> (Poly, Vec<(String, f64)>) {
    let n = fm.len();
    let mut big = 0.0f64;
    for i in 0..n {
        for j in i..n {
            big = big.max(fm[i][j].abs());
        }
    }
    let mut p = Poly::new();
    let mut cleaned = vec![];
    for i in 0..n {
        for j in i..n {
            let v = fm[i][j];
            let mut e = vec![0; n];
            e[i] += 1;
            e[j] += 1;
            if v != 0.0 && v.abs() < tol * big {
                cleaned.push((format!("{e:?}"), v));
            }
            if v != 0.0 {
                p.insert(e, v);
            }
        }
    }
    (p, cleaned)
}

fn primary(p: &Poly, l: usize) -> Poly {
    let mut o = Poly::new();
    for (k, v) in p {
        let kk: Vec<i32> = k.iter().enumerate().filter(|(i, _)| *i != l).map(|(_, x)| *x).collect();
        *o.entry(kk).or_insert(0.0) += v;
    }
    o.retain(|_, v| *v != 0.0);
    o
}

fn pdiff(p: &Poly, j: usize) -> Poly {
    let mut o = Poly::new();
    for (k, v) in p {
        if k[j] > 0 {
            let mut kk = k.clone();
            kk[j] -= 1;
            *o.entry(kk).or_insert(0.0) += v * k[j] as f64;
        }
    }
    o
}

#[derive(Clone, Debug)]
pub struct Sector {
    pub l: usize,
    pub t: Vec<Vec<i32>>, // [ii][j]: old non-primary var ii = prod_j new_j^t[ii][j]
    pub jac: Vec<i32>,
    pub c: Vec<i32>,
    pub pt: Poly,
}

fn combos(nv: usize, size: usize) -> Vec<Vec<usize>> {
    let mut out = vec![];
    let mut cur = vec![];
    fn rec(start: usize, nv: usize, size: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if cur.len() == size {
            out.push(cur.clone());
            return;
        }
        for i in start..nv {
            cur.push(i);
            rec(i + 1, nv, size, cur, out);
            cur.pop();
        }
    }
    rec(0, nv, size, &mut cur, &mut out);
    out
}

pub fn decompose(p: &Poly, nv: usize, strategy_last: bool) -> Result<Vec<(Vec<Vec<i32>>, Vec<i32>, Vec<i32>, Poly)>, String> {
    let mut out = vec![];
    let mut t0 = vec![vec![0; nv]; nv];
    for i in 0..nv {
        t0[i][i] = 1;
    }
    #[allow(clippy::type_complexity)]
    fn rec(p: &Poly, t: Vec<Vec<i32>>, jac: Vec<i32>, cc: Vec<i32>, d: usize, nv: usize, last: bool, out: &mut Vec<(Vec<Vec<i32>>, Vec<i32>, Vec<i32>, Poly)>) -> Result<(), String> {
        let c: Vec<i32> = (0..nv).map(|j| p.keys().map(|k| k[j]).min().unwrap_or(0)).collect();
        let pt: Poly = p.iter().map(|(k, v)| (k.iter().zip(&c).map(|(a, b)| a - b).collect(), *v)).collect();
        let cc: Vec<i32> = cc.iter().zip(&c).map(|(a, b)| a + b).collect();
        if pt.contains_key(&vec![0; nv]) {
            out.push((t, jac, cc, pt));
            return Ok(());
        }
        if d > 12 {
            return Err("sector decomposition does not terminate".into());
        }
        let mut sel = None;
        for size in 1..=nv {
            let hs: Vec<Vec<usize>> = combos(nv, size).into_iter().filter(|s| pt.keys().all(|m| s.iter().any(|j| m[*j] > 0))).collect();
            if !hs.is_empty() {
                sel = Some(if last { hs.last().unwrap().clone() } else { hs[0].clone() });
                break;
            }
        }
        let s = sel.ok_or("no hitting set")?;
        for &k in &s {
            let others: Vec<usize> = s.iter().cloned().filter(|j| *j != k).collect();
            let tr = |e: &[i32]| -> Vec<i32> {
                let mut e = e.to_vec();
                let add: i32 = others.iter().map(|j| e[*j]).sum();
                e[k] += add;
                e
            };
            let mut p2 = Poly::new();
            for (e, v) in &pt {
                *p2.entry(tr(e)).or_insert(0.0) += v;
            }
            let mut t2 = t.clone();
            for row in t2.iter_mut() {
                let add: i32 = others.iter().map(|j| row[*j]).sum();
                row[k] += add;
            }
            let mut j2 = tr(&jac);
            j2[k] += s.len() as i32 - 1;
            let c2 = tr(&cc);
            rec(&p2, t2, j2, c2, d + 1, nv, last, out)?;
        }
        Ok(())
    }
    rec(p, t0, vec![0; nv], vec![0; nv], 0, nv, strategy_last, &mut out)?;
    Ok(out)
}

/// compiled real-coefficient polynomial in nv variables
#[derive(Clone)]
pub struct Cp {
    pub e: Vec<Vec<i32>>,
    pub c: Vec<f64>,
}
impl Cp {
    pub fn new(p: &Poly) -> Cp {
        Cp { e: p.keys().cloned().collect(), c: p.values().cloned().collect() }
    }
    #[inline]
    pub fn eval_r(&self, t: &[f64]) -> f64 {
        let mut s = 0.0;
        for (e, c) in self.e.iter().zip(&self.c) {
            let mut v = *c;
            for (j, k) in e.iter().enumerate() {
                if *k > 0 {
                    v *= t[j].powi(*k);
                }
            }
            s += v;
        }
        s
    }
    #[inline]
    pub fn eval_c(&self, z: &[C]) -> C {
        let mut s = ZERO;
        for (e, c) in self.e.iter().zip(&self.c) {
            let mut v = cr(*c);
            for (j, k) in e.iter().enumerate() {
                for _ in 0..*k {
                    v = cmul(v, z[j]);
                }
            }
            s += v;
        }
        s
    }
}

pub fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    // nodes/weights on [-1,1] by Newton on P_n, then mapped to [0,1]
    let mut x = vec![0.0; n];
    let mut w = vec![0.0; n];
    for i in 0..n {
        let mut z = (std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut pp = 0.0;
        for _ in 0..100 {
            let (mut p1, mut p2) = (1.0, 0.0);
            for j in 0..n {
                let p3 = p2;
                p2 = p1;
                p1 = ((2 * j + 1) as f64 * z * p2 - j as f64 * p3) / (j + 1) as f64;
            }
            pp = n as f64 * (z * p1 - p2) / (z * z - 1.0);
            let z1 = z;
            z = z1 - p1 / pp;
            if (z - z1).abs() < 1e-16 {
                break;
            }
        }
        x[i] = z;
        w[i] = 2.0 / ((1.0 - z * z) * pp * pp);
    }
    let mut out: Vec<(f64, f64)> = x.iter().zip(&w).map(|(a, b)| ((a + 1.0) / 2.0, b / 2.0)).collect();
    out.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    (out.iter().map(|a| a.0).collect(), out.iter().map(|a| a.1).collect())
}

/// quintic node map (pmap 'q')
pub fn nodes_q(n: usize) -> (Vec<f64>, Vec<f64>) {
    let (u, w) = gauss_legendre(n);
    let t = u.iter().map(|u| 10.0 * u.powi(3) - 15.0 * u.powi(4) + 6.0 * u.powi(5)).collect();
    let wt = u.iter().zip(&w).map(|(u, w)| w * 30.0 * u * u * (1.0 - u) * (1.0 - u)).collect();
    (t, wt)
}

#[derive(Clone)]
pub struct Member {
    pub label: String,
    pub nu: Vec<(i32, i32)>, // family order
    pub table: BTreeMap<usize, Vec<(Vec<i32>, Vec<C>)>>, // family order monomials
    pub pref: C,
    pub bfac: bool,
}

pub struct Family {
    pub key: String,
    pub q: Vec<[f64; 4]>,
    pub m: Vec<f64>,
    pub fm: Vec<Vec<f64>>,
    pub f: Poly,
    pub cleaned: Vec<(String, f64)>,
    pub sectors: Vec<Sector>,
    pub sectors_last: Vec<Sector>,
    pub members: Vec<Member>,
    pub m2_exact_rounded: Vec<f64>,
    pub pair_inv: Vec<f64>,
}

pub struct Settings {
    pub n: usize,
    pub k: usize,
    pub rho: f64,
    pub lam: f64,
    pub conj_i0: bool,
    pub threads: usize,
    pub strat_last: bool,
}

pub struct FamResult {
    pub eps: Vec<C>,
    pub vals: Vec<Vec<C>>, // per member, pref * I * [b']
    pub min_abs_f: f64,
    pub max_imf_over_absf: f64,
    pub npoints: usize,
    pub nearest_singular_eps: f64,
    pub geometry_evals: u64,
    pub member_evals: u64,
}

impl Family {
    pub fn new(key: &str, props: &[Prop], k: &Kin) -> Result<Family, String> {
        let q: Vec<[f64; 4]> = props.iter().map(|p| p.q).collect();
        let m: Vec<f64> = props.iter().map(|p| p.m).collect();
        let fm = fmatrix_x(props, k);
        let (f, cleaned) = fpoly(&fm, 1e-9);
        let n = props.len();
        let nv = n - 1;
        let mut sectors = vec![];
        let mut sectors_last = vec![];
        for l in 0..n {
            let fl = primary(&f, l);
            if fl.is_empty() {
                continue;
            }
            for (t, jac, c, pt) in decompose(&fl, nv, false)? {
                sectors.push(Sector { l, t, jac, c, pt });
            }
            for (t, jac, c, pt) in decompose(&fl, nv, true)? {
                sectors_last.push(Sector { l, t, jac, c, pt });
            }
        }
        let m2_exact_rounded = props.iter().map(|p| round1(&p.m2x)).collect();
        let mut pair_inv = vec![];
        for i in 0..n {
            for j in i + 1..n {
                let d = xsub(&props[i].qx, &props[j].qx);
                pair_inv.push(round1(&k.dot(&d, &d)));
            }
        }
        Ok(Family { key: key.into(), q, m, fm, f, cleaned, sectors, sectors_last, members: vec![], m2_exact_rounded, pair_inv })
    }

    /// permutation pi (member line i -> family line pi[i]) with equal kinematic matrices, if any
    /// permutation with EXACTLY equal (once-rounded exact) kinematic matrices and equal masses, if any
    pub fn matches(&self, props: &[Prop], k: &Kin) -> Option<Vec<usize>> {
        let n = props.len();
        if n != self.q.len() {
            return None;
        }
        let fm = fmatrix_x(props, k);
        let mut perm: Vec<usize> = (0..n).collect();
        loop {
            let ok = (0..n).all(|i| (0..n).all(|j| fm[i][j] == self.fm[perm[i]][perm[j]]));
            if ok {
                return Some(perm);
            }
            if !next_perm(&mut perm) {
                return None;
            }
        }
    }

    pub fn add_member(&mut self, label: &str, props: &[Prop], tab: &Table, pref: C, bfac: bool, perm: &[usize]) {
        let n = props.len();
        let mut nu = vec![(0, 0); n];
        for i in 0..n {
            nu[perm[i]] = props[i].nu;
        }
        let mut table = BTreeMap::new();
        for (r, t) in tab {
            let mut v = vec![];
            for (mono, arr) in t {
                let mut mf = vec![0; n];
                for i in 0..n {
                    mf[perm[i]] = mono[i];
                }
                v.push((mf, arr.clone()));
            }
            table.insert(*r, v);
        }
        self.members.push(Member { label: label.into(), nu, table, pref, bfac });
    }

    /// (A_j, B_j) of t_j for member nu and rank r
    pub fn exponents(&self, s: &Sector, nu: &[(i32, i32)], r: usize) -> (Vec<i32>, Vec<i32>) {
        let n = self.q.len();
        let nv = n - 1;
        let nint: i32 = nu.iter().map(|x| x.0).sum();
        let aeps: i32 = nu.iter().map(|x| x.1).sum();
        let idx: Vec<usize> = (0..n).filter(|i| *i != s.l).collect();
        let mut a = vec![0; nv];
        let mut b = vec![0; nv];
        for j in 0..nv {
            a[j] = s.jac[j] + s.c[j] * (2 - nint + r as i32);
            b[j] = -s.c[j] * (1 + aeps);
            for (ii, i) in idx.iter().enumerate() {
                a[j] += s.t[ii][j] * (nu[*i].0 - 1);
                b[j] += s.t[ii][j] * nu[*i].1;
            }
        }
        (a, b)
    }

    pub fn integrate(&self, st: &Settings) -> Result<FamResult, String> {
        let n = self.q.len();
        let nv = n - 1;
        let eps = circle(st.k, st.rho);
        let nm = self.members.len();
        let nk = st.k;
        let sign = if st.conj_i0 { 1.0 } else { -1.0 };
        // members grouped by propagator-power signature: exponents, Gamma factors and all eps-dependent point
        // factors are shared inside a group; only numerator tables (and prefactors) are per member
        let mut sig: Vec<Vec<(i32, i32)>> = vec![];
        let mut gmem: Vec<Vec<usize>> = vec![];
        for (mi, mb) in self.members.iter().enumerate() {
            match sig.iter().position(|x| *x == mb.nu) {
                Some(g) => gmem[g].push(mi),
                None => {
                    sig.push(mb.nu.clone());
                    gmem.push(vec![mi]);
                }
            }
        }
        let ng = sig.len();
        let granks: Vec<Vec<usize>> = gmem.iter().map(|ms| {
            let mut r: Vec<usize> = ms.iter().flat_map(|mi| self.members[*mi].table.keys().cloned()).collect();
            r.sort();
            r.dedup();
            r
        }).collect();
        let rmax_all = granks.iter().flatten().cloned().max().unwrap_or(0);
        // gam[g][r][k]
        let mut gam: Vec<Vec<Vec<C>>> = vec![];
        let mut nearest = f64::INFINITY;
        for g in 0..ng {
            let nu = &sig[g];
            let nint: i32 = nu.iter().map(|x| x.0).sum();
            let aeps: i32 = nu.iter().map(|x| x.1).sum();
            let mut gr = vec![vec![ZERO; nk]; rmax_all + 1];
            for (k, e) in eps.iter().enumerate() {
                let d = cr(4.0) - *e * 2.0;
                let nuv = cr(nint as f64) + *e * aeps as f64;
                let mut g0 = ONE;
                for p in nu {
                    g0 = cmul(g0, cgamma(cr(p.0 as f64) + *e * p.1 as f64));
                }
                for r in &granks[g] {
                    gr[*r][k] = cgamma(nuv - cr(*r as f64) - d * 0.5) / g0 * (-0.5f64).powi(*r as i32);
                }
            }
            gam.push(gr);
            for s in self.sectors.iter().chain(&self.sectors_last) {
                for r in &granks[g] {
                    let (a, b) = self.exponents(s, nu, *r);
                    for (aj, bj) in a.iter().zip(&b) {
                        if *aj <= -2 || (*aj == -1 && *bj == 0) {
                            return Err(format!("{}: unsupported exponent {aj} {bj}", self.key));
                        }
                        if *bj != 0 && aj + 1 != 0 {
                            nearest = nearest.min(((aj + 1) as f64 / *bj as f64).abs());
                        }
                    }
                }
            }
        }
        if nearest <= st.rho * 1.5 {
            return Err(format!("eps circle radius {} too close to a singular eps {nearest}", st.rho));
        }
        // D powers per eps point
        let dmax = 7usize;
        let dpow: Vec<Vec<C>> = eps.iter().map(|e| {
            let d = cr(4.0) - *e * 2.0;
            let mut v = vec![ONE; dmax];
            for p in 1..dmax {
                v[p] = cmul(v[p - 1], d);
            }
            v
        }).collect();
        let (tn, wn) = nodes_q(st.n);
        let npts_sector = st.n.pow(nv as u32);
        let mut total: Vec<Vec<C>> = vec![vec![ZERO; nk]; nm];
        let mut min_abs_f = f64::INFINITY;
        let mut max_imf = f64::NEG_INFINITY;
        let mut geo_evals = 0u64;
        let mut mem_evals = 0u64;
        let secs = if st.strat_last { &self.sectors_last } else { &self.sectors };
        struct GS {
            a: Vec<Option<Vec<i32>>>,
            b: Vec<i32>,
            sset: Vec<usize>,
            nint: i32,
            aeps: i32,
        }
        let mut kbuf = vec![ZERO; nk];
        let mut ebase = vec![ZERO; nk];
        let mut ncoef = vec![ZERO; dmax];
        for s in secs {
            let scale = s.pt.values().fold(0.0f64, |a, x| a.max(x.abs()));
            let fc = Cp::new(&s.pt);
            let df: Vec<Cp> = (0..nv).map(|j| Cp::new(&pdiff(&s.pt, j))).collect();
            let ddf: Vec<Vec<Cp>> = (0..nv).map(|j| (0..nv).map(|k| Cp::new(&pdiff(&pdiff(&s.pt, j), k))).collect()).collect();
            let idx: Vec<usize> = (0..n).filter(|i| *i != s.l).collect();
            let gs: Vec<GS> = (0..ng).map(|g| {
                let mut a = vec![None; rmax_all + 1];
                let mut b = vec![];
                for r in &granks[g] {
                    let (aa, bb) = self.exponents(s, &sig[g], *r);
                    a[*r] = Some(aa);
                    b = bb;
                }
                let mut sset: Vec<usize> = (0..nv).filter(|j| a.iter().flatten().any(|aa| aa[*j] == -1)).collect();
                sset.sort();
                GS { a, b, sset, nint: sig[g].iter().map(|x| x.0).sum(), aeps: sig[g].iter().map(|x| x.1).sum() }
            }).collect();
            let mut union: Vec<usize> = gs.iter().flat_map(|m| m.sset.iter().cloned()).collect();
            union.sort();
            union.dedup();
            let mut subsets: Vec<Vec<usize>> = vec![];
            for mask in 0..(1usize << union.len()) {
                let w: Vec<usize> = union.iter().enumerate().filter(|(i, _)| mask >> i & 1 == 1).map(|(_, j)| *j).collect();
                if gs.iter().any(|m| w.iter().all(|j| m.sset.contains(j))) {
                    subsets.push(w);
                }
            }
            // point-independent tables (per sector): 1/(a_j + 1 + eps_k b_j) per group, rank, line and eps;
            // exp(eps_k b_j ln t_i) per group, line, node and eps
            let inv1: Vec<Vec<Vec<Vec<C>>>> = gs.iter().map(|m| (0..=rmax_all).map(|r| match &m.a[r] {
                Some(a) => (0..nv).map(|j| eps.iter().map(|ek| cinv(cr(a[j] as f64) + *ek * m.b[j] as f64 + ONE)).collect()).collect(),
                None => vec![],
            }).collect()).collect();
            let lnt: Vec<f64> = tn.iter().map(|x| x.ln()).collect();
            let etab: Vec<Vec<Vec<C>>> = gs.iter().map(|m| (0..nv).map(|j| {
                let mut v = Vec::with_capacity(st.n * nk);
                for i in 0..st.n {
                    for ek in &eps {
                        v.push(cexp(*ek * (m.b[j] as f64 * lnt[i])));
                    }
                }
                v
            }).collect()).collect();
            let wmask: Vec<u32> = subsets.iter().map(|w| w.iter().fold(0u32, |a, j| a | (1 << j))).collect();
            let smask: Vec<u32> = gs.iter().map(|m| m.sset.iter().fold(0u32, |a, j| a | (1 << j))).collect();
            let mut tp = [0.0f64; 3];
            let mut ix = [0usize; 3];
            let mut logt = [0.0f64; 3];
            let mut t = [0.0f64; 3];
            let mut x = [ONE; 4];
            let mut gr = [0.0f64; 3];
            let mut z = [ZERO; 3];
            let mut lratio = [ZERO; 3];
            let mut wv = [ZERO; 4];
            for pt in 0..npts_sector {
                let mut rr = pt;
                for j in (0..nv).rev() {
                    ix[j] = rr % st.n;
                    rr /= st.n;
                }
                let mut wp = 1.0;
                for j in 0..nv {
                    tp[j] = tn[ix[j]];
                    wp *= wn[ix[j]];
                    logt[j] = tp[j].ln();
                }
                for (wsi, w) in subsets.iter().enumerate() {
                    let wm = wmask[wsi];
                    t[..nv].copy_from_slice(&tp[..nv]);
                    for j in w {
                        t[*j] = 0.0;
                    }
                    for j in 0..nv {
                        gr[j] = if df[j].e.is_empty() { 0.0 } else { df[j].eval_r(&t[..nv]) / scale };
                        z[j] = c(t[j], sign * st.lam * t[j] * (1.0 - t[j]) * gr[j]);
                    }
                    let mut jm = [[ZERO; 3]; 3];
                    debug_assert!(nv <= 3);
                    for j in 0..nv {
                        for k in 0..nv {
                            let h = if ddf[j][k].e.is_empty() { 0.0 } else { ddf[j][k].eval_r(&t[..nv]) / scale };
                            let dl = if j == k { 1.0 } else { 0.0 };
                            jm[j][k] = c(dl, sign * st.lam * ((1.0 - 2.0 * t[j]) * gr[j] * dl + t[j] * (1.0 - t[j]) * h));
                        }
                    }
                    let det = match nv {
                        1 => jm[0][0],
                        2 => cmul(jm[0][0], jm[1][1]) - cmul(jm[0][1], jm[1][0]),
                        3 => cmul(jm[0][0], cmul(jm[1][1], jm[2][2]) - cmul(jm[1][2], jm[2][1])) - cmul(jm[0][1], cmul(jm[1][0], jm[2][2]) - cmul(jm[1][2], jm[2][0])) + cmul(jm[0][2], cmul(jm[1][0], jm[2][1]) - cmul(jm[1][1], jm[2][0])),
                        _ => return Err("more than four lines".into()),
                    };
                    for j in 0..nv {
                        lratio[j] = clog(c(1.0, sign * st.lam * (1.0 - t[j]) * gr[j]));
                    }
                    let ft = fc.eval_c(&z[..nv]);
                    let lf = if st.conj_i0 {
                        if ft.im == 0.0 && ft.re < 0.0 { c((-ft.re).ln(), std::f64::consts::PI) } else { clog(ft) }
                    } else {
                        clog_m(ft)
                    };
                    if w.is_empty() {
                        let af = cabs(ft);
                        max_imf = max_imf.max(ft.im / af);
                        min_abs_f = min_abs_f.min(af / scale);
                    }
                    geo_evals += 1;
                    for (ii, i) in idx.iter().enumerate() {
                        let mut xi = ONE;
                        for j in 0..nv {
                            for _ in 0..s.t[ii][j] {
                                xi = cmul(xi, z[j]);
                            }
                        }
                        x[*i] = xi;
                    }
                    x[s.l] = ONE;
                    let mut u = ZERO;
                    for xi in &x[..n] {
                        u += *xi;
                    }
                    let lu = clog(u);
                    let iu = cinv(u);
                    for i in 0..n {
                        wv[i] = cmul(x[i], iu);
                    }
                    let base = cmul(det, cr(wp));
                    for (g, m) in gs.iter().enumerate() {
                        if wm & !smask[g] != 0 {
                            continue;
                        }
                        // eps part of the exponent (r independent), shared by the group
                        let mut e1 = lu * (m.aeps + 2) as f64 + lf * (-1 - m.aeps) as f64;
                        for j in 0..nv {
                            e1 += lratio[j] * m.b[j] as f64;
                            if wm >> j & 1 == 0 {
                                e1 += cr(logt[j] * m.b[j] as f64);
                            }
                        }
                        for (k, ek) in eps.iter().enumerate() {
                            ebase[k] = cexp(cmul(*ek, e1));
                        }
                        for r in &granks[g] {
                            let r = *r;
                            let a = m.a[r].as_ref().unwrap();
                            let mut e0 = lu * (m.nint - 4 - 2 * r as i32) as f64 + lf * (2 - m.nint + r as i32) as f64;
                            for j in 0..nv {
                                e0 += lratio[j] * a[j] as f64;
                                if wm >> j & 1 == 0 {
                                    e0 += cr(logt[j] * a[j] as f64);
                                }
                            }
                            let x0 = cmul(cexp(e0), base);
                            for k in 0..nk {
                                kbuf[k] = cmul(x0, ebase[k]);
                            }
                            for j in w {
                                let ta = tp[*j].powi(a[*j]);
                                let iv = &inv1[g][r][*j];
                                let et = &etab[g][*j][ix[*j] * nk..(ix[*j] + 1) * nk];
                                for k in 0..nk {
                                    kbuf[k] = cmul(kbuf[k], iv[k] - et[k] * ta);
                                }
                            }
                            for k in 0..nk {
                                kbuf[k] = cmul(gam[g][r][k], kbuf[k]);
                            }
                            for mi in &gmem[g] {
                                let mb = &self.members[*mi];
                                let Some(tab) = mb.table.get(&r) else { continue };
                                mem_evals += 1;
                                for v in ncoef.iter_mut() {
                                    *v = ZERO;
                                }
                                let mut np = 0usize;
                                for (mono, arr) in tab {
                                    let mut tm = ONE;
                                    for (wi_, e) in wv.iter().zip(mono) {
                                        for _ in 0..*e {
                                            tm = cmul(tm, *wi_);
                                        }
                                    }
                                    for (p, cc) in arr.iter().enumerate() {
                                        if cc.re != 0.0 || cc.im != 0.0 {
                                            ncoef[p] += cmul(*cc, tm);
                                        }
                                    }
                                    np = np.max(arr.len());
                                }
                                let acc = &mut total[*mi];
                                for k in 0..nk {
                                    let mut nv_ = ZERO;
                                    for p in 0..np {
                                        nv_ += cmul(ncoef[p], dpow[k][p]);
                                    }
                                    acc[k] += cmul(kbuf[k], nv_);
                                }
                            }
                        }
                    }
                }
            }
        }
        // prefactor and bubble factor
        let bf: Vec<C> = eps.iter().map(|e| bubble_factor(*e)).collect();
        let vals = self.members.iter().zip(total).map(|(mb, v)| v.iter().enumerate().map(|(k, x)| {
            let y = cmul(mb.pref, *x);
            if mb.bfac { cmul(y, bf[k]) } else { y }
        }).collect()).collect();
        Ok(FamResult { eps, vals, min_abs_f, max_imf_over_absf: max_imf, npoints: npts_sector * secs.len(), nearest_singular_eps: nearest, geometry_evals: geo_evals, member_evals: mem_evals })
    }
}

/// analytic-eps (series) route result: exact Laurent coefficients per member for orders lo..=hi
pub struct SerResult {
    /// per member, orders lo..=hi: pref * I * [b']
    pub lau: Vec<Vec<(i32, C)>>,
    /// per member, orders lo..=hi: transported sum of |terms| (summation/cancellation magnitude), same factors
    pub absmag: Vec<Vec<f64>>,
    /// per member: lowest order any (rank, face) term can reach (structural; lower orders are exact zeros)
    pub reach: Vec<i32>,
    pub max_pole_depth: i32,
    pub taylor_len: usize,
    pub min_abs_f_interior: f64,
    pub min_abs_f_face: f64,
    /// (count, max ratio) of points whose Im F has the wrong sign for the selected branch, interior / faces
    pub wrong_im_interior: (u64, f64),
    pub wrong_im_face: (u64, f64),
    pub max_abs_arg_u: f64,
    pub interior_points: u64,
    pub face_points: u64,
    pub member_evals: u64,
    pub nearest_singular_eps: f64,
    pub t_geometry: f64,
    pub t_accumulate: f64,
    pub t_post: f64,
}

impl Family {
    /// Analytic-eps evaluation of every member on the same sector decomposition, point set and contour as
    /// `integrate`, but (i) the eps dependence is carried exactly: point factors exp(eps E) and the D polynomial as
    /// truncated Taylor series to the explicit pole depth, point-independent Gamma / subtraction / bubble factors as
    /// exact Laurent series; (ii) each subtraction face (t_j = 0, j in w) is evaluated once on its own grid, the
    /// t_j weights contracted exactly: sum_i wn_i (1/(a+1+b eps) - t_i^a e^{eps b ln t_i}) = W/(a+1+b eps) - H(eps).
    pub fn integrate_series(&self, st: &Settings, lo: i32, hi: i32) -> Result<SerResult, String> {
        let n = self.q.len();
        let nv = n - 1;
        if nv > 3 {
            return Err("more than four lines".into());
        }
        let nm = self.members.len();
        let sign = if st.conj_i0 { 1.0 } else { -1.0 };
        let mut sig: Vec<Vec<(i32, i32)>> = vec![];
        let mut gmem: Vec<Vec<usize>> = vec![];
        for (mi, mb) in self.members.iter().enumerate() {
            match sig.iter().position(|x| *x == mb.nu) {
                Some(g) => gmem[g].push(mi),
                None => {
                    sig.push(mb.nu.clone());
                    gmem.push(vec![mi]);
                }
            }
        }
        let ng = sig.len();
        let granks: Vec<Vec<usize>> = gmem.iter().map(|ms| {
            let mut r: Vec<usize> = ms.iter().flat_map(|mi| self.members[*mi].table.keys().cloned()).collect();
            r.sort();
            r.dedup();
            r
        }).collect();
        let rmax_all = granks.iter().flatten().cloned().max().unwrap_or(0);
        let mut nearest = f64::INFINITY;
        // point-independent Gamma ratio per group and rank, exact Laurent: Gamma(nu - r - D/2)/prod Gamma(nu_i) (-1/2)^r
        let hp = hi + 12;
        let mut gam: Vec<Vec<Option<Ls>>> = vec![];
        for g in 0..ng {
            let nu = &sig[g];
            let nint: i32 = nu.iter().map(|x| x.0).sum();
            let aeps: i32 = nu.iter().map(|x| x.1).sum();
            let mut gr = vec![None; rmax_all + 1];
            for r in &granks[g] {
                let mut s = gamma_ls(nint - *r as i32 - 2, (aeps + 1) as f64, hp, false)?;
                for p in nu {
                    s = s.mul(&gamma_ls(p.0, p.1 as f64, hp, true)?);
                }
                gr[*r] = Some(s.scale(cr((-0.5f64).powi(*r as i32))));
            }
            gam.push(gr);
            for s in self.sectors.iter().chain(&self.sectors_last) {
                for r in &granks[g] {
                    let (a, b) = self.exponents(s, nu, *r);
                    for (aj, bj) in a.iter().zip(&b) {
                        if *aj <= -2 || (*aj == -1 && *bj == 0) {
                            return Err(format!("{}: unsupported exponent {aj} {bj}", self.key));
                        }
                        if *bj != 0 && aj + 1 != 0 {
                            nearest = nearest.min(((aj + 1) as f64 / *bj as f64).abs());
                        }
                    }
                }
            }
        }
        let bf = bubble_ls(hp)?;
        let one = Ls::konst(ONE, hp);
        let gbf: Vec<bool> = gmem.iter().map(|ms| ms.iter().any(|mi| self.members[*mi].bfac)).collect();
        let dmax = 7usize;
        // D^p = (4 - 2 eps)^p, exact polynomials
        let mut dser: Vec<Ls> = vec![Ls::konst(ONE, hp)];
        for p in 1..dmax {
            dser.push(dser[p - 1].mul(&Ls::lin(4.0, -2.0, hp)));
        }
        let (tn, wn) = nodes_q(st.n);
        let wsum: f64 = wn.iter().sum();
        let lnt: Vec<f64> = tn.iter().map(|x| x.ln()).collect();
        let secs = if st.strat_last { &self.sectors_last } else { &self.sectors };
        let mut tot: Vec<Ls> = vec![Ls { lo, c: vec![ZERO; (hi - lo + 1) as usize] }; nm];
        let mut tabs: Vec<Vec<f64>> = vec![vec![0.0; (hi - lo + 1) as usize]; nm];
        let mut reach = vec![i32::MAX; nm];
        let mut out = SerResult {
            lau: vec![],
            absmag: vec![],
            reach: vec![],
            max_pole_depth: 0,
            taylor_len: 0,
            min_abs_f_interior: f64::INFINITY,
            min_abs_f_face: f64::INFINITY,
            wrong_im_interior: (0, 0.0),
            wrong_im_face: (0, 0.0),
            max_abs_arg_u: 0.0,
            interior_points: 0,
            face_points: 0,
            member_evals: 0,
            nearest_singular_eps: nearest,
            t_geometry: 0.0,
            t_accumulate: 0.0,
            t_post: 0.0,
        };
        struct GS {
            a: Vec<Option<Vec<i32>>>,
            b: Vec<i32>,
            sset: Vec<usize>,
            nint: i32,
            aeps: i32,
        }
        let mut ncoef = [ZERO; 7];
        for s in secs {
            let tq = std::time::Instant::now();
            let scale = s.pt.values().fold(0.0f64, |a, x| a.max(x.abs()));
            let fc = Cp::new(&s.pt);
            let df: Vec<Cp> = (0..nv).map(|j| Cp::new(&pdiff(&s.pt, j))).collect();
            let ddf: Vec<Vec<Cp>> = (0..nv).map(|j| (0..nv).map(|k| Cp::new(&pdiff(&pdiff(&s.pt, j), k))).collect()).collect();
            let idx: Vec<usize> = (0..n).filter(|i| *i != s.l).collect();
            let gs: Vec<GS> = (0..ng).map(|g| {
                let mut a = vec![None; rmax_all + 1];
                let mut b = vec![];
                for r in &granks[g] {
                    let (aa, bb) = self.exponents(s, &sig[g], *r);
                    a[*r] = Some(aa);
                    b = bb;
                }
                let mut sset: Vec<usize> = (0..nv).filter(|j| a.iter().flatten().any(|aa| aa[*j] == -1)).collect();
                sset.sort();
                GS { a, b, sset, nint: sig[g].iter().map(|x| x.0).sum(), aeps: sig[g].iter().map(|x| x.1).sum() }
            }).collect();
            let mut union: Vec<usize> = gs.iter().flat_map(|m| m.sset.iter().cloned()).collect();
            union.sort();
            union.dedup();
            let mut subsets: Vec<Vec<usize>> = vec![];
            for mask in 0..(1usize << union.len()) {
                let w: Vec<usize> = union.iter().enumerate().filter(|(i, _)| mask >> i & 1 == 1).map(|(_, j)| *j).collect();
                if gs.iter().any(|m| w.iter().all(|j| m.sset.contains(j))) {
                    subsets.push(w);
                }
            }
            let nw = subsets.len();
            let wmask: Vec<u32> = subsets.iter().map(|w| w.iter().fold(0u32, |a, j| a | (1 << j))).collect();
            let smask: Vec<u32> = gs.iter().map(|m| m.sset.iter().fold(0u32, |a, j| a | (1 << j))).collect();
            // explicit pole depth per (group, rank, face) and Taylor length for this sector
            let mut pmax = 0i32;
            for (g, m) in gs.iter().enumerate() {
                let bf_lo = if gbf[g] { bf.lo } else { 0 };
                for r in &granks[g] {
                    let a = m.a[*r].as_ref().unwrap();
                    for (wi, w) in subsets.iter().enumerate() {
                        if wmask[wi] & !smask[g] != 0 {
                            continue;
                        }
                        let p = -(gam[g][*r].as_ref().unwrap().lo) + w.iter().filter(|j| a[**j] + 1 == 0).count() as i32 - bf_lo;
                        pmax = pmax.max(p);
                    }
                }
            }
            let mt = (hi + pmax + 1).max(1) as usize;
            if mt > 24 {
                return Err(format!("{}: series length {mt} beyond supported 24", self.key));
            }
            out.max_pole_depth = out.max_pole_depth.max(pmax);
            out.taylor_len = out.taylor_len.max(mt);
            let hq = hi + pmax + 4;
            // exact prefactor series per (group, rank, face): gam x prod_{j in w} (W/(a_j+1+b_j eps) - H_j(eps))
            // [with b'(eps), without]
            let mut pref: Vec<Vec<Vec<Option<(Ls, Ls)>>>> = vec![vec![vec![None; nw]; rmax_all + 1]; ng];
            for (g, m) in gs.iter().enumerate() {
                for r in &granks[g] {
                    let a = m.a[*r].as_ref().unwrap();
                    let mut fj: Vec<Option<Ls>> = vec![None; nv];
                    for j in union.iter() {
                        let mut h = vec![ZERO; (hq + 1) as usize];
                        for i in 0..st.n {
                            let mut t = wn[i] * tn[i].powi(a[*j]);
                            let bl = m.b[*j] as f64 * lnt[i];
                            for (k, x) in h.iter_mut().enumerate() {
                                *x += cr(t);
                                t *= bl / (k + 1) as f64;
                            }
                        }
                        let hs = Ls { lo: 0, c: h };
                        let iv = Ls::inv((a[*j] + 1) as f64, m.b[*j] as f64, hq)?.scale(cr(wsum));
                        fj[*j] = Some(iv.add(&hs.scale(cr(-1.0))));
                    }
                    for (wi, w) in subsets.iter().enumerate() {
                        if wmask[wi] & !smask[g] != 0 {
                            continue;
                        }
                        let mut p = gam[g][*r].clone().unwrap();
                        for j in w {
                            p = p.mul(fj[*j].as_ref().unwrap());
                        }
                        pref[g][*r][wi] = Some((p.mul(&bf), p.mul(&one)));
                    }
                }
            }
            // accumulators: acc[mi][r][wi][p][k], magnitude absacc[mi][r][wi][k]
            let stride_p = mt;
            let stride_w = dmax * mt;
            let stride_r = nw * stride_w;
            let mut acc: Vec<Vec<C>> = vec![vec![ZERO; (rmax_all + 1) * stride_r]; nm];
            let mut absacc: Vec<Vec<f64>> = vec![vec![0.0; (rmax_all + 1) * nw * mt]; nm];
            let mut used: Vec<Vec<bool>> = vec![vec![false; (rmax_all + 1) * nw]; nm];
            let mut epow = vec![ZERO; mt];
            let mut xs = vec![ZERO; mt];
            let mut ax = vec![0.0f64; mt];
            let mut tp = [0.0f64; 3];
            let mut logt = [0.0f64; 3];
            let mut t = [0.0f64; 3];
            let mut x = [ONE; 4];
            let mut gr = [0.0f64; 3];
            let mut z = [ZERO; 3];
            let mut lratio = [ZERO; 3];
            let mut wv = [ZERO; 4];
            let p6: [f64; 7] = [1.0, 6.0, 36.0, 216.0, 1296.0, 7776.0, 46656.0];
            out.t_post += tq.elapsed().as_secs_f64();
            for (wi, w) in subsets.iter().enumerate() {
                let wm = wmask[wi];
                let free: Vec<usize> = (0..nv).filter(|j| wm >> j & 1 == 0).collect();
                let npts = st.n.pow(free.len() as u32);
                let face = !w.is_empty();
                for pt in 0..npts {
                    let tg = std::time::Instant::now();
                    let mut rr = pt;
                    let mut wp = 1.0;
                    for j in 0..nv {
                        t[j] = 0.0;
                        tp[j] = 0.0;
                        logt[j] = 0.0;
                    }
                    for &j in free.iter().rev() {
                        let i = rr % st.n;
                        rr /= st.n;
                        tp[j] = tn[i];
                        t[j] = tn[i];
                        wp *= wn[i];
                        logt[j] = lnt[i];
                    }
                    for j in 0..nv {
                        gr[j] = if df[j].e.is_empty() { 0.0 } else { df[j].eval_r(&t[..nv]) / scale };
                        z[j] = c(t[j], sign * st.lam * t[j] * (1.0 - t[j]) * gr[j]);
                    }
                    let mut jm = [[ZERO; 3]; 3];
                    for j in 0..nv {
                        for k in 0..nv {
                            let h = if ddf[j][k].e.is_empty() { 0.0 } else { ddf[j][k].eval_r(&t[..nv]) / scale };
                            let dl = if j == k { 1.0 } else { 0.0 };
                            jm[j][k] = c(dl, sign * st.lam * ((1.0 - 2.0 * t[j]) * gr[j] * dl + t[j] * (1.0 - t[j]) * h));
                        }
                    }
                    let det = match nv {
                        1 => jm[0][0],
                        2 => cmul(jm[0][0], jm[1][1]) - cmul(jm[0][1], jm[1][0]),
                        _ => cmul(jm[0][0], cmul(jm[1][1], jm[2][2]) - cmul(jm[1][2], jm[2][1])) - cmul(jm[0][1], cmul(jm[1][0], jm[2][2]) - cmul(jm[1][2], jm[2][0])) + cmul(jm[0][2], cmul(jm[1][0], jm[2][1]) - cmul(jm[1][1], jm[2][0])),
                    };
                    for j in 0..nv {
                        lratio[j] = clog(c(1.0, sign * st.lam * (1.0 - t[j]) * gr[j]));
                    }
                    let ft = fc.eval_c(&z[..nv]);
                    let lf = if st.conj_i0 {
                        if ft.im == 0.0 && ft.re < 0.0 { c((-ft.re).ln(), std::f64::consts::PI) } else { clog(ft) }
                    } else {
                        clog_m(ft)
                    };
                    let af = cabs(ft);
                    let viol = -sign * ft.im / af;
                    if face {
                        out.face_points += 1;
                        out.min_abs_f_face = out.min_abs_f_face.min(af / scale);
                        if viol > 1e-12 {
                            out.wrong_im_face.0 += 1;
                        }
                        out.wrong_im_face.1 = out.wrong_im_face.1.max(viol);
                    } else {
                        out.interior_points += 1;
                        out.min_abs_f_interior = out.min_abs_f_interior.min(af / scale);
                        if viol > 1e-12 {
                            out.wrong_im_interior.0 += 1;
                        }
                        out.wrong_im_interior.1 = out.wrong_im_interior.1.max(viol);
                    }
                    for (ii, i) in idx.iter().enumerate() {
                        let mut xi = ONE;
                        for j in 0..nv {
                            for _ in 0..s.t[ii][j] {
                                xi = cmul(xi, z[j]);
                            }
                        }
                        x[*i] = xi;
                    }
                    x[s.l] = ONE;
                    let mut u = ZERO;
                    for xi in &x[..n] {
                        u += *xi;
                    }
                    out.max_abs_arg_u = out.max_abs_arg_u.max(u.im.atan2(u.re).abs());
                    let lu = clog(u);
                    let iu = cinv(u);
                    for i in 0..n {
                        wv[i] = cmul(x[i], iu);
                    }
                    let base = cmul(det, cr(wp));
                    let ta = std::time::Instant::now();
                    out.t_geometry += (ta - tg).as_secs_f64();
                    for (g, m) in gs.iter().enumerate() {
                        if wm & !smask[g] != 0 {
                            continue;
                        }
                        let mut e1 = lu * (m.aeps + 2) as f64 + lf * (-1 - m.aeps) as f64;
                        for j in 0..nv {
                            e1 += lratio[j] * m.b[j] as f64 + cr(logt[j] * m.b[j] as f64);
                        }
                        epow[0] = ONE;
                        for k in 1..mt {
                            epow[k] = cmul(epow[k - 1], e1) * (1.0 / k as f64);
                        }
                        for r in &granks[g] {
                            let r = *r;
                            let a = m.a[r].as_ref().unwrap();
                            let mut e0 = lu * (m.nint - 4 - 2 * r as i32) as f64 + lf * (2 - m.nint + r as i32) as f64;
                            for j in 0..nv {
                                e0 += lratio[j] * a[j] as f64 + cr(logt[j] * a[j] as f64);
                            }
                            let x0 = cmul(cexp(e0), base);
                            for k in 0..mt {
                                xs[k] = cmul(x0, epow[k]);
                                ax[k] = xs[k].re.abs() + xs[k].im.abs();
                            }
                            for mi in &gmem[g] {
                                let mb = &self.members[*mi];
                                let Some(tab) = mb.table.get(&r) else { continue };
                                out.member_evals += 1;
                                for v in ncoef.iter_mut() {
                                    *v = ZERO;
                                }
                                let mut np = 0usize;
                                for (mono, arr) in tab {
                                    let mut tm = ONE;
                                    for (wi_, e) in wv.iter().zip(mono) {
                                        for _ in 0..*e {
                                            tm = cmul(tm, *wi_);
                                        }
                                    }
                                    for (p, cc) in arr.iter().enumerate() {
                                        if cc.re != 0.0 || cc.im != 0.0 {
                                            ncoef[p] += cmul(*cc, tm);
                                        }
                                    }
                                    np = np.max(arr.len());
                                }
                                if np > dmax {
                                    return Err(format!("{}: numerator D power {np} beyond {dmax}", self.key));
                                }
                                let base_i = r * stride_r + wi * stride_w;
                                let accm = &mut acc[*mi];
                                let mut nmag = 0.0;
                                for p in 0..np {
                                    let cp = ncoef[p];
                                    nmag += (cp.re.abs() + cp.im.abs()) * p6[p];
                                    let row = &mut accm[base_i + p * stride_p..base_i + p * stride_p + mt];
                                    for k in 0..mt {
                                        row[k] += cmul(cp, xs[k]);
                                    }
                                }
                                let arow = &mut absacc[*mi][(r * nw + wi) * mt..(r * nw + wi + 1) * mt];
                                for k in 0..mt {
                                    arow[k] += nmag * ax[k];
                                }
                                used[*mi][r * nw + wi] = true;
                            }
                        }
                    }
                    out.t_accumulate += ta.elapsed().as_secs_f64();
                }
            }
            // post: D^p convolution, exact prefactors, member totals
            let tq = std::time::Instant::now();
            for (g, _) in gs.iter().enumerate() {
                for mi in &gmem[g] {
                    for r in &granks[g] {
                        for wi in 0..nw {
                            if !used[*mi][*r * nw + wi] {
                                continue;
                            }
                            let pp = pref[g][*r][wi].as_ref().unwrap();
                            let pr = if self.members[*mi].bfac { &pp.0 } else { &pp.1 };
                            let base_i = *r * stride_r + wi * stride_w;
                            let mut sum = Ls { lo: 0, c: vec![ZERO; mt] };
                            for p in 0..dmax {
                                let row = &acc[*mi][base_i + p * stride_p..base_i + p * stride_p + mt];
                                if row.iter().all(|v| *v == ZERO) {
                                    continue;
                                }
                                sum = sum.add(&dser[p].mul(&Ls { lo: 0, c: row.to_vec() }));
                            }
                            let l = pr.mul(&sum);
                            if l.hi() < hi {
                                return Err(format!("{}: series exact only to eps^{} < {hi}", self.key, l.hi()));
                            }
                            reach[*mi] = reach[*mi].min(pr.lo);
                            let am = Ls { lo: 0, c: absacc[*mi][(*r * nw + wi) * mt..(*r * nw + wi + 1) * mt].iter().map(|v| cr(*v)).collect() };
                            let la = pr.absc().mul(&am);
                            for o in lo..=hi {
                                let k = (o - lo) as usize;
                                tot[*mi].c[k] += l.at(o);
                                tabs[*mi][k] += la.at(o).re;
                            }
                        }
                    }
                }
            }
            out.t_post += tq.elapsed().as_secs_f64();
        }
        for (mi, mb) in self.members.iter().enumerate() {
            let ap = cabs(mb.pref);
            out.lau.push((lo..=hi).map(|o| (o, cmul(mb.pref, tot[mi].at(o)))).collect());
            out.absmag.push(tabs[mi].iter().map(|v| v * ap).collect());
            out.reach.push(reach[mi]);
        }
        Ok(out)
    }
}

fn next_perm(p: &mut [usize]) -> bool {
    let n = p.len();
    if n < 2 {
        return false;
    }
    let mut i = n - 1;
    while i > 0 && p[i - 1] >= p[i] {
        i -= 1;
    }
    if i == 0 {
        return false;
    }
    let mut j = n - 1;
    while p[j] <= p[i - 1] {
        j -= 1;
    }
    p.swap(i - 1, j);
    p[i..].reverse();
    true
}
