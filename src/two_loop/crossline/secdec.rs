//! Route A: one-loop integrals with propagator powers ν_i = n_i + a_i ε,
//! any numerator table, soft/collinear endpoints and physical thresholds.
//!
//!   I = Σ_r (−1/2)^r Γ(ν − r − D/2)/Π Γ(ν_i) ∫ dx δ(1 − Σx) Π x_i^{ν_i − 1}
//!         U^{ν − D − 2r} F^{D/2 − ν + r} N_r(w),     w = x/U,
//!
//! measure dᴰk/(iπ^{D/2}), D_i = −(k+q_i)² + m_i² − i0, U = Σx,
//! F = Σ_{i<j} x_i x_j (m_i² + m_j² − (q_i − q_j)²) + Σ x_i² m_i² (− i0).
//! N_r is the pairing sum of the l^{2r} coefficient of the numerator after
//! k = l − Σ w_t q_t (numerator tables, `engine`).
//!
//! Primary sectors, iterated sector decomposition of F (minimal hitting sets),
//! endpoint treatment of every direction t_j^{A_j + B_j ε} with A_j ∈ {−1, −2}.
//! Up to two singular directions per sector (second order first) are
//! integrated by parts, which has no floating-point cancellation near t = 0:
//!   A_j = −1: ∫t^e H = H(1)/(e+1) − ∫t^{e+1} H'/(e+1),
//!   A_j = −2: ∫t^e H = H(1)/(e+1) − H'(1)/((e+1)(e+2)) + ∫t^{e+2} H''/((e+1)(e+2));
//! further first-order directions use the subtraction (1 − S0_j), and a
//! further second-order one (1 − S0_j − S1_j), S1_j = t_j ∂_j|_{t_j=0} (counted
//! in the diagnostics: it loses digits to cancellation). The derivatives are
//! exact (bivariate truncated Taylor numbers `T2` through the deformed
//! integrand). Contour
//! deformation z_j = t_j − iλ t_j(1 − t_j) ∂_jF̃/scale with exact Jacobian.
//! A_j ≤ −3, or A_j ∈ {−1, −2} with B_j = 0, is refused.

use super::cx::{C, Num, T2, circle, gamma};
use std::collections::BTreeMap;

/// Numerator table: rank r → list of (w-monomial over the propagators,
/// coefficients of D^0, D^1, ...).
pub type Table = BTreeMap<usize, Vec<(Vec<u8>, Vec<C>)>>;

#[derive(Clone, Debug)]
pub struct Prop {
    /// D = −(k + q)² + m² − i0.
    pub q: [f64; 4],
    pub m2: f64,
    /// Power n + a ε.
    pub nu: (i32, f64),
    pub label: String,
}

pub fn mdot(a: &[f64; 4], b: &[f64; 4]) -> f64 {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}

#[derive(Clone, Debug, PartialEq)]
pub struct Poly {
    pub nv: usize,
    pub terms: Vec<(Vec<i32>, f64)>,
}

impl Poly {
    fn normalise(nv: usize, mut map: BTreeMap<Vec<i32>, f64>) -> Self {
        map.retain(|_, v| *v != 0.0);
        Poly { nv, terms: map.into_iter().collect() }
    }
    pub fn diff(&self, j: usize) -> Poly {
        let mut m = BTreeMap::new();
        for (e, v) in &self.terms {
            if e[j] > 0 {
                let mut e2 = e.clone();
                e2[j] -= 1;
                *m.entry(e2).or_insert(0.0) += v * e[j] as f64;
            }
        }
        Poly::normalise(self.nv, m)
    }
    pub fn max_exp(&self) -> Vec<i32> {
        let mut m = vec![0; self.nv];
        for (e, _) in &self.terms {
            for j in 0..self.nv {
                m[j] = m[j].max(e[j]);
            }
        }
        m
    }
    pub fn eval<T: Num>(&self, pw: &[Vec<T>]) -> T {
        let mut out = T::re(0.0);
        for (e, v) in &self.terms {
            let mut term = T::re(*v);
            for (j, &k) in e.iter().enumerate() {
                if k > 0 {
                    term = term * pw[j][k as usize];
                }
            }
            out = out + term;
        }
        out
    }
    pub fn scale(&self) -> f64 {
        self.terms.iter().map(|(_, v)| v.abs()).fold(0.0, f64::max)
    }
}

fn powers<T: Num>(z: &[T], maxe: usize) -> Vec<Vec<T>> {
    z.iter()
        .map(|&x| {
            let mut v = vec![T::re(1.0), x];
            for _ in 2..=maxe.max(1) {
                let l = *v.last().unwrap();
                v.push(l * x);
            }
            v
        })
        .collect()
}

/// U is implicit (Σx); F with coefficients below tol·max set to zero.
pub fn symanzik_f(props: &[Prop], tol: f64) -> (Poly, Vec<String>) {
    let n = props.len();
    let mut m = BTreeMap::new();
    for i in 0..n {
        for j in i..n {
            let mut e = vec![0; n];
            e[i] += 1;
            e[j] += 1;
            let cf = if i == j {
                props[i].m2
            } else {
                let d: [f64; 4] = std::array::from_fn(|k| props[i].q[k] - props[j].q[k]);
                props[i].m2 + props[j].m2 - mdot(&d, &d)
            };
            m.insert(e, cf);
        }
    }
    // relative to the kinematic scale as well, so that a round-off invariant
    // (e.g. p² of a light-like leg) is recognised as zero even when it is
    // the only coefficient
    let mut kin = 0.0f64;
    for i in 0..n {
        kin = kin.max(props[i].q.iter().map(|x| x * x).sum::<f64>() + props[i].m2.abs());
        for j in 0..n {
            kin = kin.max((0..4).map(|k| (props[i].q[k] - props[j].q[k]).powi(2)).sum::<f64>());
        }
    }
    let big = m.values().fold(kin, |a, v| a.max(v.abs()));
    let mut cleaned = vec![];
    for (k, v) in m.iter_mut() {
        if *v != 0.0 && v.abs() < tol * big {
            cleaned.push(format!("{k:?}:{v:e}"));
            *v = 0.0;
        }
    }
    (Poly::normalise(n, m), cleaned)
}

fn primary(p: &Poly, l: usize) -> Poly {
    let mut m = BTreeMap::new();
    for (e, v) in &p.terms {
        let e2: Vec<i32> = e.iter().enumerate().filter(|(i, _)| *i != l).map(|(_, x)| *x).collect();
        *m.entry(e2).or_insert(0.0) += v;
    }
    Poly::normalise(p.nv - 1, m)
}

#[derive(Clone, Debug)]
pub struct Sector {
    pub primary: usize,
    /// Non-primary variable ii = Π_j t_j^{t[ii][j]}.
    pub t: Vec<Vec<i32>>,
    pub jac: Vec<i32>,
    pub cfac: Vec<i32>,
    pub ft: Poly,
}

fn decompose(p: &Poly, last: bool) -> Result<Vec<(Vec<Vec<i32>>, Vec<i32>, Vec<i32>, Poly)>, String> {
    let nv = p.nv;
    let mut out = vec![];
    fn rec(
        p: &Poly,
        t: Vec<Vec<i32>>,
        jac: Vec<i32>,
        cacc: Vec<i32>,
        depth: usize,
        last: bool,
        out: &mut Vec<(Vec<Vec<i32>>, Vec<i32>, Vec<i32>, Poly)>,
    ) -> Result<(), String> {
        let nv = p.nv;
        let cmin: Vec<i32> = (0..nv).map(|j| p.terms.iter().map(|(e, _)| e[j]).min().unwrap_or(0)).collect();
        let pt = Poly {
            nv,
            terms: p.terms.iter().map(|(e, v)| (e.iter().zip(&cmin).map(|(a, b)| a - b).collect(), *v)).collect(),
        };
        let cacc: Vec<i32> = cacc.iter().zip(&cmin).map(|(a, b)| a + b).collect();
        if pt.terms.iter().any(|(e, _)| e.iter().all(|&x| x == 0)) {
            out.push((t, jac, cacc, pt));
            return Ok(());
        }
        if depth > 12 {
            return Err("sector decomposition does not terminate".into());
        }
        // minimal hitting sets
        let mut sets = vec![];
        for size in 1..=nv {
            for s in combinations(nv, size) {
                if pt.terms.iter().all(|(e, _)| s.iter().any(|&j| e[j] > 0)) {
                    sets.push(s);
                }
            }
            if !sets.is_empty() {
                break;
            }
        }
        let s = if last { sets.last().unwrap().clone() } else { sets[0].clone() };
        for &k in &s {
            let others: Vec<usize> = s.iter().copied().filter(|&j| j != k).collect();
            let tr = |e: &Vec<i32>| {
                let mut e = e.clone();
                e[k] += others.iter().map(|&j| e[j]).sum::<i32>();
                e
            };
            let mut m = BTreeMap::new();
            for (e, v) in &pt.terms {
                *m.entry(tr(e)).or_insert(0.0) += v;
            }
            let p2 = Poly::normalise(nv, m);
            let mut t2 = t.clone();
            for row in t2.iter_mut() {
                row[k] += others.iter().map(|&j| row[j]).sum::<i32>();
            }
            let mut j2 = tr(&jac);
            j2[k] += s.len() as i32 - 1;
            let c2 = tr(&cacc);
            rec(&p2, t2, j2, c2, depth + 1, last, out)?;
        }
        Ok(())
    }
    let t0: Vec<Vec<i32>> = (0..nv).map(|i| (0..nv).map(|j| i32::from(i == j)).collect()).collect();
    rec(p, t0, vec![0; nv], vec![0; nv], 0, last, &mut out)?;
    Ok(out)
}

fn combinations(n: usize, k: usize) -> Vec<Vec<usize>> {
    let mut out = vec![];
    let mut cur = vec![];
    fn go(start: usize, n: usize, k: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if cur.len() == k {
            out.push(cur.clone());
            return;
        }
        for i in start..n {
            cur.push(i);
            go(i + 1, n, k, cur, out);
            cur.pop();
        }
    }
    go(0, n, k, &mut cur, &mut out);
    out
}

/// Gauss–Legendre nodes and weights on [0, 1].
pub fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut x = vec![0.0; n];
    let mut w = vec![0.0; n];
    for i in 0..n.div_ceil(2) {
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
        x[i] = (1.0 - z) / 2.0;
        x[n - 1 - i] = (1.0 + z) / 2.0;
        w[i] = 1.0 / ((1.0 - z * z) * pp * pp);
        w[n - 1 - i] = w[i];
    }
    (x, w)
}

#[derive(Clone, Copy, Debug)]
pub enum NodeMap {
    /// t = 10u³ − 15u⁴ + 6u⁵.
    Quintic,
    /// t = u^p.
    Power(f64),
}

pub fn nodes(n: usize, map: NodeMap) -> (Vec<f64>, Vec<f64>) {
    let (u, w) = gauss_legendre(n);
    match map {
        NodeMap::Quintic => u
            .iter()
            .zip(&w)
            .map(|(&u, &w)| {
                (10.0 * u.powi(3) - 15.0 * u.powi(4) + 6.0 * u.powi(5), w * 30.0 * u * u * (1.0 - u) * (1.0 - u))
            })
            .unzip(),
        NodeMap::Power(p) => u.iter().zip(&w).map(|(&u, &w)| (u.powf(p), w * p * u.powf(p - 1.0))).unzip(),
    }
}

#[derive(Clone, Debug)]
pub struct Settings {
    pub npts: usize,
    pub map: NodeMap,
    pub lam: f64,
    /// Negative control: anti-causal contour (+i0).
    pub conj_i0: bool,
    /// Negative control: drop the analytically integrated subtraction terms.
    pub drop_integrated: bool,
    /// 0: no subtraction (only where every exponent is integrable),
    /// 1: first order only (refuses A = −2), 2: up to second order.
    pub max_order: i32,
    /// Sector strategy: last instead of first minimal hitting set.
    pub last_set: bool,
    /// Demonstration only: cap the subtraction order without refusing.
    pub force_order: Option<i32>,
    /// Use the S1 subtraction instead of integration by parts for a single
    /// second-order direction (cancels in floating point near t = 0).
    pub s1_subtraction: bool,
}

impl Default for Settings {
    fn default() -> Self {
        Settings { npts: 64, map: NodeMap::Quintic, lam: 8.0, conj_i0: false, drop_integrated: false, max_order: 2, last_set: false, force_order: None, s1_subtraction: false }
    }
}

#[derive(Clone, Debug, Default, serde::Serialize)]
pub struct Diagnostics {
    pub sectors: usize,
    pub max_im_f_over_abs_f: f64,
    pub min_abs_f_over_scale: f64,
    pub points: usize,
    pub second_order_directions: usize,
    pub first_order_directions: usize,
    /// Sector evaluations that used the S1 subtraction (two second-order
    /// directions in one sector, or forced).
    pub s1_subtraction_sectors: usize,
    pub cleaned_f_coefficients: Vec<String>,
}

pub struct SectorIntegrator {
    pub props: Vec<Prop>,
    pub tables: Table,
    pub sectors: Vec<Sector>,
    pub cleaned: Vec<String>,
    nint: i32,
    aeps: f64,
}

impl SectorIntegrator {
    pub fn new(props: Vec<Prop>, tables: Table, last_set: bool) -> Result<Self, String> {
        let n = props.len();
        let (f, cleaned) = symanzik_f(&props, 1e-9);
        let mut sectors = vec![];
        for l in 0..n {
            let fl = primary(&f, l);
            if fl.terms.is_empty() {
                continue;
            }
            for (t, jac, cfac, ft) in decompose(&fl, last_set)? {
                sectors.push(Sector { primary: l, t, jac, cfac, ft });
            }
        }
        let nint = props.iter().map(|p| p.nu.0).sum();
        let aeps = props.iter().map(|p| p.nu.1).sum();
        Ok(SectorIntegrator { props, tables, sectors, cleaned, nint, aeps })
    }

    /// (A_j, B_j) of t_j in a sector for rank r.
    pub fn exponents(&self, s: &Sector, r: usize) -> (Vec<i32>, Vec<f64>) {
        let n = self.props.len();
        let idx: Vec<usize> = (0..n).filter(|&i| i != s.primary).collect();
        let nv = n - 1;
        let (mut a, mut b) = (vec![0; nv], vec![0.0; nv]);
        for j in 0..nv {
            a[j] = s.jac[j] + s.cfac[j] * (2 - self.nint + r as i32);
            b[j] = -(s.cfac[j] as f64) * (1.0 + self.aeps);
            for (ii, &i) in idx.iter().enumerate() {
                a[j] += s.t[ii][j] * (self.props[i].nu.0 - 1);
                b[j] += s.t[ii][j] as f64 * self.props[i].nu.1;
            }
        }
        (a, b)
    }

    /// Nearest |ε| at which an integrated subtraction term is singular, other
    /// than ε = 0.
    pub fn singular_eps(&self) -> f64 {
        let mut best = f64::INFINITY;
        for s in &self.sectors {
            for &r in self.tables.keys() {
                let (a, b) = self.exponents(s, r);
                for (a, b) in a.iter().zip(&b) {
                    for shift in [1, 2] {
                        if *b != 0.0 && a + shift != 0 {
                            best = best.min(((a + shift) as f64 / b).abs());
                        }
                    }
                }
            }
        }
        best
    }

    pub fn integrate(&self, eps: &[C], st: &Settings) -> Result<(Vec<C>, Diagnostics), String> {
        let n = self.props.len();
        let nv = n - 1;
        let mut diag = Diagnostics {
            sectors: self.sectors.len(),
            max_im_f_over_abs_f: f64::NEG_INFINITY,
            min_abs_f_over_scale: f64::INFINITY,
            cleaned_f_coefficients: self.cleaned.clone(),
            ..Default::default()
        };
        let ranks: Vec<usize> = self.tables.keys().copied().collect();
        // Γ weights per (eps, r)
        let mut gam = vec![vec![C::new(0.0, 0.0); ranks.len()]; eps.len()];
        for (k, &e) in eps.iter().enumerate() {
            let d = 4.0 - 2.0 * e;
            let nu = self.nint as f64 + self.aeps * e;
            let mut g0 = C::new(1.0, 0.0);
            for p in &self.props {
                g0 *= gamma(p.nu.0 as f64 + p.nu.1 * e);
            }
            for (ri, &r) in ranks.iter().enumerate() {
                gam[k][ri] = (-0.5f64).powi(r as i32) * gamma(nu - r as f64 - d / 2.0) / g0;
            }
        }
        let (tn, tw) = nodes(st.npts, st.map);
        let npts_total = st.npts.pow(nv as u32);
        let mut res = vec![C::new(0.0, 0.0); eps.len()];
        let maxw: usize = self
            .tables
            .values()
            .flat_map(|t| t.iter().flat_map(|(m, _)| m.iter().map(|&x| x as usize)))
            .max()
            .unwrap_or(0);
        for s in &self.sectors {
            let idx: Vec<usize> = (0..n).filter(|&i| i != s.primary).collect();
            let scale = s.ft.scale();
            let df: Vec<Poly> = (0..nv).map(|j| s.ft.diff(j)).collect();
            let ddf: Vec<Vec<Poly>> = (0..nv).map(|j| (0..nv).map(|k| df[j].diff(k)).collect()).collect();
            let maxe = s.ft.max_exp().into_iter().max().unwrap_or(1).max(2) as usize;
            let maxt: usize = s.t.iter().flat_map(|r| r.iter().map(|&x| x as usize)).max().unwrap_or(1);
            let ab: Vec<(Vec<i32>, Vec<f64>)> = ranks.iter().map(|&r| self.exponents(s, r)).collect();
            let mut order = vec![0i32; nv];
            for (a, b) in &ab {
                for j in 0..nv {
                    if a[j] <= -1 {
                        if b[j] == 0.0 {
                            return Err(format!("unregulated endpoint t^{} in sector {:?}", a[j], s.t));
                        }
                        if -a[j] > st.max_order.max(0) && st.max_order > 0 {
                            return Err(format!(
                                "exponent t^({}{:+}eps) needs subtraction order {} > {} (sector {:?})",
                                a[j], b[j], -a[j], st.max_order, s.t
                            ));
                        }
                        if a[j] <= -3 {
                            return Err(format!("power-like exponent t^{} unsupported", a[j]));
                        }
                        order[j] = order[j].max(-a[j]);
                    }
                }
            }
            if st.max_order == 0 {
                order = vec![0; nv];
            }
            diag.first_order_directions += order.iter().filter(|&&o| o == 1).count();
            diag.second_order_directions += order.iter().filter(|&&o| o == 2).count();
            if let Some(cap) = st.force_order {
                for o in order.iter_mut() {
                    *o = (*o).min(cap);
                }
            }
            // Per-direction choices. Subtraction: 0 = regular t^e H(t),
            // 1 = S0 (1/(e+1) − t^e) H(0), 2 = S1 (1/(e+2) − t^{e+1}) H'(0).
            // Integration by parts (no cancellation near t = 0), used for up
            // to two singular directions per sector, second order first:
            //   first order:  ∫t^e H = H(1)/(e+1) − ∫t^{e+1} H'/(e+1)
            //                 → 3 (boundary), 6 (interior H')
            //   second order: ∫t^e H = H(1)/(e+1) − H'(1)/((e+1)(e+2))
            //                 + ∫t^{e+2} H''/((e+1)(e+2)) → 3, 4, 5.
            let mut sing: Vec<usize> = (0..nv).filter(|&j| order[j] > 0).collect();
            sing.sort_by_key(|&j| -order[j]);
            let ibp_dirs: Vec<usize> = if st.s1_subtraction { vec![] } else { sing.iter().take(2).copied().collect() };
            if sing.iter().any(|&j| order[j] == 2 && !ibp_dirs.contains(&j)) {
                diag.s1_subtraction_sectors += 1;
            }
            let mut choices: Vec<Vec<u8>> = vec![vec![]];
            for j in 0..nv {
                let opts: Vec<u8> = if ibp_dirs.contains(&j) {
                    if order[j] == 2 { vec![3, 4, 5] } else { vec![3, 6] }
                } else {
                    (0..=order[j] as u8).collect()
                };
                let mut next = vec![];
                for ch in &choices {
                    for &o in &opts {
                        let mut c2 = ch.clone();
                        c2.push(o);
                        next.push(c2);
                    }
                }
                choices = next;
            }
            let deriv_order = |o: u8| -> usize {
                match o {
                    2 | 4 | 6 => 1,
                    5 => 2,
                    _ => 0,
                }
            };
            for ch in &choices {
                if ch.iter().filter(|&&o| deriv_order(o) > 0).count() > 2 {
                    return Err(format!("more than two derivative directions in one term (sector {:?})", s.t));
                }
            }
            let sign = if st.conj_i0 { 1.0 } else { -1.0 };
            let ctx = SectorCtx {
                s,
                idx: &idx,
                scale,
                df: &df,
                ddf: &ddf,
                maxe,
                maxt,
                maxw,
                sign,
                lam: st.lam,
                conj_i0: st.conj_i0,
                ranks: &ranks,
                tables: &self.tables,
                n,
                nint: self.nint as f64,
                aeps: self.aeps,
            };
            for p in 0..npts_total {
                // multi-index
                let mut rem = p;
                let mut tp = vec![0.0; nv];
                let mut wp = 1.0;
                for j in 0..nv {
                    let i = rem % st.npts;
                    rem /= st.npts;
                    tp[j] = tn[i];
                    wp *= tw[i];
                }
                let logt: Vec<f64> = tp.iter().map(|t| t.ln()).collect();
                for ch in choices.iter() {
                    if st.drop_integrated && ch.iter().any(|&o| o == 3 || o == 4) {
                        continue;
                    }
                    let tval = |j: usize| -> f64 {
                        match ch[j] {
                            0 | 5 | 6 => tp[j],
                            3 | 4 => 1.0,
                            _ => 0.0,
                        }
                    };
                    let treal: Vec<f64> = (0..nv).map(tval).collect();
                    let dirs: Vec<usize> = (0..nv).filter(|&j| deriv_order(ch[j]) > 0).collect();
                    // per (rank, eps): H value or the required derivative
                    let hv: Vec<Vec<C>> = if dirs.is_empty() {
                        let t: Vec<C> = treal.iter().map(|&x| C::new(x, 0.0)).collect();
                        let h = ctx.eval::<C>(&t, &treal, eps, &gam, &ab, &mut diag, ch.iter().all(|&o| o == 0));
                        h.into_iter().map(|row| row.into_iter().map(|x| x.value()).collect()).collect()
                    } else {
                        let t: Vec<T2> = (0..nv)
                            .map(|j| T2::var(treal[j], dirs.iter().position(|&d| d == j).unwrap_or(9)))
                            .collect();
                        let o0 = deriv_order(ch[dirs[0]]);
                        let o1 = dirs.get(1).map(|&d| deriv_order(ch[d])).unwrap_or(0);
                        let h = ctx.eval::<T2>(&t, &treal, eps, &gam, &ab, &mut diag, false);
                        h.into_iter().map(|row| row.into_iter().map(|x| x.deriv(o0, o1)).collect()).collect()
                    };
                    for (k, &e) in eps.iter().enumerate() {
                        let mut acc = C::new(0.0, 0.0);
                        for ri in 0..ranks.len() {
                            let (a, b) = &ab[ri];
                            let mut fac = C::new(wp, 0.0);
                            for j in 0..nv {
                                let ej = a[j] as f64 + b[j] * e;
                                fac *= match ch[j] {
                                    0 => (ej * logt[j]).exp(),
                                    1 => {
                                        let integ = if st.drop_integrated { C::new(0.0, 0.0) } else { 1.0 / (ej + 1.0) };
                                        integ - (ej * logt[j]).exp()
                                    }
                                    2 => {
                                        let integ = if st.drop_integrated { C::new(0.0, 0.0) } else { 1.0 / (ej + 2.0) };
                                        integ - ((ej + 1.0) * logt[j]).exp()
                                    }
                                    3 => 1.0 / (ej + 1.0),
                                    4 => -1.0 / ((ej + 1.0) * (ej + 2.0)),
                                    5 => ((ej + 2.0) * logt[j]).exp() / ((ej + 1.0) * (ej + 2.0)),
                                    _ => -((ej + 1.0) * logt[j]).exp() / (ej + 1.0),
                                };
                            }
                            acc += fac * hv[ri][k];
                        }
                        res[k] += acc;
                    }
                }
            }
            diag.points += npts_total;
        }
        Ok((res, diag))
    }
}

struct SectorCtx<'a> {
    s: &'a Sector,
    idx: &'a [usize],
    scale: f64,
    df: &'a [Poly],
    ddf: &'a [Vec<Poly>],
    maxe: usize,
    maxt: usize,
    maxw: usize,
    sign: f64,
    lam: f64,
    conj_i0: bool,
    ranks: &'a [usize],
    tables: &'a Table,
    n: usize,
    nint: f64,
    aeps: f64,
}

impl SectorCtx<'_> {
    /// H(t) per (rank, eps), without the t_j^{A_j + B_j ε} factors.
    #[allow(clippy::too_many_arguments)]
    fn eval<T: Num>(
        &self,
        t: &[T],
        treal: &[f64],
        eps: &[C],
        gam: &[Vec<C>],
        ab: &[(Vec<i32>, Vec<f64>)],
        diag: &mut Diagnostics,
        record: bool,
    ) -> Vec<Vec<T>> {
        let nv = t.len();
        let isg = C::new(0.0, self.sign * self.lam);
        let pw_t = powers(t, self.maxe);
        let gr: Vec<T> = (0..nv)
            .map(|j| if self.df[j].terms.is_empty() { T::re(0.0) } else { self.df[j].eval(&pw_t).real().scale(C::new(1.0 / self.scale, 0.0)) })
            .collect();
        let one = T::re(1.0);
        let z: Vec<T> = (0..nv).map(|j| t[j] + (t[j] * (one - t[j]) * gr[j]).scale(isg)).collect();
        // Jacobian
        let mut jm = vec![vec![T::re(0.0); nv]; nv];
        for j in 0..nv {
            for k in 0..nv {
                let h = if self.ddf[j][k].terms.is_empty() {
                    T::re(0.0)
                } else {
                    self.ddf[j][k].eval(&pw_t).real().scale(C::new(1.0 / self.scale, 0.0))
                };
                let mut v = (t[j] * (one - t[j]) * h).scale(isg);
                if j == k {
                    v = v + one + ((one - t[j] - t[j]) * gr[j]).scale(isg);
                }
                jm[j][k] = v;
            }
        }
        let det = det(&jm);
        let lratio: Vec<T> = (0..nv).map(|j| (one + ((one - t[j]) * gr[j]).scale(isg)).log()).collect();
        let pw_z = powers(&z, self.maxe.max(self.maxt));
        let ft = self.s.ft.eval(&pw_z);
        let lf = if self.conj_i0 {
            let v = ft.value();
            if v.im == 0.0 && v.re < 0.0 {
                // +i0 side
                let base = ft.log();
                base + T::cst(C::new(0.0, 2.0 * std::f64::consts::PI))
            } else {
                ft.log()
            }
        } else {
            ft.log()
        };
        if record {
            let v = ft.value();
            diag.max_im_f_over_abs_f = diag.max_im_f_over_abs_f.max(v.im / v.norm());
            diag.min_abs_f_over_scale = diag.min_abs_f_over_scale.min(v.norm() / self.scale);
        }
        let _ = treal;
        // x_i
        let mut x = vec![one; self.n];
        for (ii, &i) in self.idx.iter().enumerate() {
            let mut xi = one;
            for j in 0..nv {
                let e = self.s.t[ii][j];
                if e > 0 {
                    xi = xi * pw_z[j][e as usize];
                }
            }
            x[i] = xi;
        }
        let mut u = T::re(0.0);
        for xi in &x {
            u = u + *xi;
        }
        let lu = u.log();
        let w: Vec<T> = x.iter().map(|&xi| xi / u).collect();
        let pw_w = powers(&w, self.maxw.max(1));
        let mut out = vec![];
        for (ri, &r) in self.ranks.iter().enumerate() {
            let tab = &self.tables[&r];
            let dmax = tab.iter().map(|(_, c)| c.len()).max().unwrap_or(1);
            let mut ncoef = vec![T::re(0.0); dmax];
            for (mono, cs) in tab {
                let mut term = one;
                for (i, &e) in mono.iter().enumerate() {
                    if e > 0 {
                        term = term * pw_w[i][e as usize];
                    }
                }
                for (p, cf) in cs.iter().enumerate() {
                    if *cf != C::new(0.0, 0.0) {
                        ncoef[p] = ncoef[p] + term.scale(*cf);
                    }
                }
            }
            let (a, b) = &ab[ri];
            let mut row = vec![];
            for (k, &e) in eps.iter().enumerate() {
                let d = 4.0 - 2.0 * e;
                let nu = self.nu_total(e);
                let mut ex = lu.scale(nu - d - 2.0 * r as f64) + lf.scale(d / 2.0 - nu + r as f64);
                for j in 0..nv {
                    ex = ex + lratio[j].scale(a[j] as f64 + b[j] * e);
                }
                let mut nv_ = T::re(0.0);
                let mut dp = C::new(1.0, 0.0);
                for c in &ncoef {
                    nv_ = nv_ + c.scale(dp);
                    dp *= d;
                }
                row.push((det * ex.exp() * nv_).scale(gam[k][ri]));
            }
            out.push(row);
        }
        out
    }

    fn nu_total(&self, e: C) -> C {
        self.nint + self.aeps * e
    }
}

fn det<T: Num>(m: &[Vec<T>]) -> T {
    match m.len() {
        0 => T::re(1.0),
        1 => m[0][0],
        2 => m[0][0] * m[1][1] - m[0][1] * m[1][0],
        n => {
            let mut out = T::re(0.0);
            for c in 0..n {
                let minor: Vec<Vec<T>> =
                    (1..n).map(|r| (0..n).filter(|&k| k != c).map(|k| m[r][k]).collect()).collect();
                let term = m[0][c] * det(&minor);
                out = if c % 2 == 0 { out + term } else { out - term };
            }
            out
        }
    }
}

impl SectorIntegrator {
    /// Values on the ε points, with the total power cached for the workers.
    pub fn run(&self, eps: &[C], st: &Settings) -> Result<(Vec<C>, Diagnostics), String> {
        self.integrate(eps, st)
    }
}

/// Convenience: values on a circle.
pub fn circle_values(si: &SectorIntegrator, k: usize, rho: f64, st: &Settings) -> Result<(Vec<C>, Vec<C>, Diagnostics), String> {
    let e = circle(k, rho);
    let (v, d) = si.run(&e, st)?;
    Ok((e, v, d))
}

/// Unit numerator table (rank 0, monomial 1).
pub fn unit_table(n: usize) -> Table {
    let mut t = Table::new();
    t.insert(0, vec![(vec![0u8; n], vec![C::new(1.0, 0.0)])]);
    t
}

/// Reference: massless triangle with legs p1 = (1,0,0,1), p2 = (∓1,0,0,1)
/// (s = ∓4) and props k, k+p1, k+p1+p2; closed form for any powers.
pub fn triangle_closed(nu: [C; 3], s: f64, e: C) -> C {
    let d = 4.0 - 2.0 * e;
    let nt = nu[0] + nu[1] + nu[2];
    let beta = |a: C, b: C| gamma(a) * gamma(b) / gamma(a + b);
    let ms = C::new(-s, if s > 0.0 { -0.0 } else { 0.0 });
    let pw = if s > 0.0 {
        // (−s − i0)^a = s^a e^{−iπa}
        let a = d / 2.0 - nt;
        C::new(s, 0.0).powc(a) * (C::new(0.0, -std::f64::consts::PI) * a).exp()
    } else {
        ms.powc(d / 2.0 - nt)
    };
    gamma(nt - d / 2.0) / (gamma(nu[0]) * gamma(nu[1]) * gamma(nu[2]))
        * pw
        * beta(nu[0] + d / 2.0 - nt, nu[2] + d / 2.0 - nt)
        * beta(nu[1], d - nt - nu[1])
}

pub fn triangle_props(nu: [(i32, f64); 3], s_sign: f64) -> (Vec<Prop>, f64) {
    let p1 = [1.0, 0.0, 0.0, 1.0];
    let p2 = if s_sign < 0.0 { [-1.0, 0.0, 0.0, 1.0] } else { [1.0, 0.0, 0.0, -1.0] };
    let p12: [f64; 4] = std::array::from_fn(|i| p1[i] + p2[i]);
    let s = mdot(&p12, &p12);
    let qs = [[0.0; 4], p1, p12];
    let props = (0..3)
        .map(|i| Prop { q: qs[i], m2: 0.0, nu: nu[i], label: format!("L{i}") })
        .collect();
    (props, s)
}


#[cfg(test)]
mod tests {
    use super::*;

    fn check(nu: [(i32, f64); 3], s_sign: f64, tol: f64) {
        let (props, s) = triangle_props(nu, s_sign);
        let si = SectorIntegrator::new(props, unit_table(3), false).unwrap();
        let eps = circle(8, 0.15);
        let st = Settings { npts: 160, ..Default::default() };
        let (v, _) = si.run(&eps, &st).unwrap();
        for (e, x) in eps.iter().zip(&v) {
            let nuc = nu.map(|(n, a)| C::new(n as f64, 0.0) + a * e);
            let want = triangle_closed(nuc, s, *e);
            assert!((x - want).norm() < tol * want.norm(), "nu {nu:?} s {s} eps {e}: {x} vs {want}");
        }
    }

    #[test]
    fn massless_triangle_integer_and_dressed_powers() {
        check([(1, 0.0), (1, 0.0), (1, 0.0)], -1.0, 1e-10);
        check([(1, 0.0), (1, 1.0), (1, 0.0)], -1.0, 1e-9);
        check([(1, 1.0), (1, 0.0), (1, 0.0)], -1.0, 1e-9);
        check([(1, 0.0), (1, 0.0), (1, 0.0)], 1.0, 1e-10);
        check([(1, 1.0), (1, 0.0), (1, 0.0)], 1.0, 1e-9);
    }

    #[test]
    fn second_order_subtraction_power_like_direction() {
        // line 0 at 2 + ε: the sector x_2 → 0 has t^(−2−2ε)
        let (props, _) = triangle_props([(2, 1.0), (1, 0.0), (1, 0.0)], -1.0);
        let si = SectorIntegrator::new(props, unit_table(3), false).unwrap();
        let first = Settings { max_order: 1, ..Default::default() };
        assert!(si.run(&circle(4, 0.1), &first).is_err(), "first order must refuse t^-2");
        check([(2, 1.0), (1, 0.0), (1, 0.0)], -1.0, 3e-9);
        check([(2, 1.0), (1, 0.0), (1, 0.0)], 1.0, 3e-9);
        // two second-order directions in one sector (middle line at 2 + ε)
        check([(1, 0.0), (2, 1.0), (1, 0.0)], -1.0, 3e-9);
    }

    #[test]
    fn subtraction_order_by_order() {
        // t^(−2−2ε): order 0 integrable for Re ε < −1/2, order 1 for Re ε < 0
        let (props, s) = triangle_props([(2, 1.0), (1, 0.0), (1, 0.0)], -1.0);
        let si = SectorIntegrator::new(props, unit_table(3), false).unwrap();
        let want = |e: C| triangle_closed([C::new(2.0, 0.0) + e, C::new(1.0, 0.0), C::new(1.0, 0.0)], s, e);
        let at = |e: C, cap: i32| {
            // a capped order leaves t^(−0.6) or t^(−0.4) endpoints: a strong
            // power map (no contour deformation in this Euclidean triangle)
            let map = NodeMap::Power(6.0);
            let st = if cap == 0 { Settings { max_order: 0, npts: 128, map, ..Default::default() } } else { Settings { force_order: Some(cap), npts: 128, map, ..Default::default() } };
            si.run(&[e], &st).unwrap().0[0]
        };
        let e = C::new(-0.7, 0.05);
        for cap in 0..=2 {
            let r = (at(e, cap) - want(e)).norm() / want(e).norm();
            assert!(r < 1e-8, "order {cap} at {e}: {r}");
        }
        let e = C::new(-0.3, 0.05);
        assert!((at(e, 1) - want(e)).norm() < 1e-9 * want(e).norm());
        assert!((at(e, 2) - want(e)).norm() < 1e-9 * want(e).norm());
        let e = C::new(0.1, 0.05);
        assert!((at(e, 2) - want(e)).norm() < 1e-8 * want(e).norm());
        assert!((at(e, 1) - want(e)).norm() > 1e-4 * want(e).norm(), "first order cannot be right at Re ε > 0");
        // negative control: integrated (boundary) terms dropped
        let st = Settings { drop_integrated: true, npts: 128, ..Default::default() };
        assert!((si.run(&[e], &st).unwrap().0[0] - want(e)).norm() > 1e-3 * want(e).norm());
    }
}
