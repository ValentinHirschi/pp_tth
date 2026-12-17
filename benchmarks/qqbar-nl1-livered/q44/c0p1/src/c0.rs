//! Equal-mass scalar triangle in mt^2 units,
//!   I_k = int_{x1,x2>=0, x1+x2<=1} dx1 dx2 log^k(D - i0) / (D - i0),  k = 0, 1,
//!   D = 1 - a x1 - b x2 + a x1^2 + 2 c x1 x2 + b x2^2,  c = (a + b - e)/2,
//! by the shear x1 = t + alpha x2 (a alpha^2 + 2 c alpha + b = 0) that makes D linear in x2:
//!   D = A(t) + B(t) x2,  A = 1 - a t (1 - t),  B = 2 (a alpha + c) t - (a alpha + b).
//! The x2 integral is done exactly ([L]/B and [L^2]/(2B)); the t integral by tanh-sinh, split at
//! the triangle vertices and at every real zero of D on the triangle edges.
use crate::num::*;
use crate::quad::Rule;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Edge {
    /// x2 = 0, D = 1 - a l (1 - l), l = x1 = t
    A,
    /// x1 = 0, D = 1 - b l (1 - l), l = x2 = -t/alpha
    B,
    /// x1 + x2 = 1, D = 1 - e l (1 - l), l = x2 = (1 - t)/(1 + alpha)
    E,
}
const EDGES: [Edge; 3] = [Edge::A, Edge::B, Edge::E];

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Tag {
    V0,
    V1,
    V2,
    Root(Edge, u8),
    Other(u8),
}

/// Evaluation mode. `sigma`: sign of the infinitesimal imaginary part (-1 Feynman, +1 wrong sheet).
/// `eta`: if set, finite imaginary part added to D (regulator ladder, principal complex logs).
#[derive(Clone)]
pub struct Mode {
    pub sigma: i32,
    pub eta: Option<F>,
    /// multiply the shear coefficient by (1 + perturb) -- wrong-chart control only
    pub perturb: Option<F>,
}
impl Mode {
    pub fn feynman() -> Mode {
        Mode { sigma: -1, eta: None, perturb: None }
    }
}

pub struct ChartOut {
    pub alpha: F,
    /// per level j = 0..=J: S_j for I0 and I1
    pub s0: Vec<Cx>,
    pub s1: Vec<Cx>,
    pub nsub: usize,
    pub nodes: usize,
    pub series_nodes: usize,
    /// max relative linearity residual |D_hi - D_lo - B len| / (|D_hi| + |D_lo| + |B len|)
    pub linres: F,
}

struct Geo {
    p: u32,
    inv: [F; 3],
    alpha: F,
    opa: F,
    /// (lambda+, lambda-, t+, t-) per edge if the edge has real zeros
    roots: [Option<(F, F, F, F)>; 3],
    k1: F,
    k0: F,
}

fn ei(e: Edge) -> usize {
    match e {
        Edge::A => 0,
        Edge::B => 1,
        Edge::E => 2,
    }
}

/// shear roots of a z^2 + 2 c z + b = 0 (stable form): returns [q/a, b/q]
pub fn shear_roots(a: &F, b: &F, c: &F, p: u32) -> Result<[F; 2], String> {
    let d = sub(&mul(c, c, p), &mul(a, b, p), p);
    if is_neg(&d) || d.is_zero() {
        return Err("shear: c^2 - a b <= 0 (lambda <= 0)".into());
    }
    let sd = sqrt(&d, p);
    let q = if is_neg(c) { sub(&sd, c, p) } else { neg(&add(c, &sd, p)) };
    if q.is_zero() || a.is_zero() {
        return Err("shear: degenerate root".into());
    }
    Ok([div(&q, a, p), div(b, &q, p)])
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

impl Geo {
    fn new(a: &F, b: &F, e: &F, root: usize, mode: &Mode, p: u32) -> Result<Geo, String> {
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
    /// x2 on the edge (x2 = 0 on A, x2 = lambda on B and E)
    fn y_on(&self, ed: Edge, t: &F) -> F {
        match ed {
            Edge::A => fi(self.p, 0),
            _ => self.lam(ed, t),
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
    /// D on an edge at node t; factorised through tagged distances near edge zeros
    fn d_edge(&self, ed: Edge, nd: &NodeT) -> F {
        let p = self.p;
        let inv = &self.inv[ei(ed)];
        match &self.roots[ei(ed)] {
            Some((lp, lm, tp, tm)) => {
                let dl = self.dlam(ed);
                let xp = mul(&dl, &nd.t_minus(tp, Tag::Root(ed, 0), p), p);
                let xm = mul(&dl, &nd.t_minus(tm, Tag::Root(ed, 1), p), p);
                let _ = (lp, lm);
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

/// a quadrature node mapped into a subinterval, with tagged endpoint distances
pub struct NodeT {
    pub t: F,
    pub dl: F,
    pub dr: F,
    pub gl: Tag,
    pub gr: Tag,
}
impl NodeT {
    /// t - t_r computed from the endpoint distance when t_r is an endpoint of the subinterval
    pub fn t_minus(&self, tr: &F, tag: Tag, p: u32) -> F {
        if tag == self.gl {
            self.dl.clone()
        } else if tag == self.gr {
            neg(&self.dr)
        } else {
            sub(&self.t, tr, p)
        }
    }
}

fn lg(d: &F, mode: &Mode, pi_: &F, p: u32) -> Cx {
    match &mode.eta {
        None => ln_real_i0(d, mode.sigma, pi_, p),
        Some(eta) => Cx::new(d.clone(), eta.clone()).ln_principal(p),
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

/// One chart: invariants (a, b, e) in mt^2 units, shear root index 0/1.
pub fn chart(a: &F, b: &F, e: &F, root: usize, mode: &Mode, rule: &Rule) -> Result<ChartOut, String> {
    let p = rule.p;
    let g = Geo::new(a, b, e, root, mode, p)?;
    let pi_ = pi(p);
    let two = fi(p, 2);
    let quarter = div(&fi(p, 1), &fi(p, 4), p);
    let mut br = vec![(fi(p, 0), Tag::V0), (fi(p, 1), Tag::V1), (neg(&g.alpha), Tag::V2)];
    for ed in EDGES {
        if let Some((_, _, tp, tm)) = &g.roots[ei(ed)] {
            br.push((tp.clone(), Tag::Root(ed, 0)));
            br.push((tm.clone(), Tag::Root(ed, 1)));
        }
    }
    let br = sorted_breaks(br, p)?;
    let nl = rule.jmax as usize + 1;
    let mut acc0 = vec![Cx::zero(p); nl];
    let mut acc1 = vec![Cx::zero(p); nl];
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
            // linearity residual (diagnostic of the chart)
            let den = add(&add(&abs(&dlo), &abs(&dhi), p), &abs(&blen), p);
            if !den.is_zero() {
                let r = div(&abs(&sub(&sub(&dhi, &dlo, p), &blen, p)), &den, p);
                if r > linres {
                    linres = r;
                }
            }
            let dlo_c = match &mode.eta {
                None => Cx::real(dlo.clone(), p),
                Some(eta) => Cx::new(dlo.clone(), eta.clone()),
            };
            let wv = Cx::real(blen.clone(), p).div(&dlo_c, p);
            let (f0, f1) = if wv.abs(p) < quarter {
                series_nodes += 1;
                let gs = g0_series(&wv, p);
                let llo = lg(&dlo, mode, &pi_, p);
                let pre = Cx::real(len.clone(), p).div(&dlo_c, p);
                let f0 = pre.mul(&gs, p);
                let half_w_g2 = wv.mul(&gs, p).mul(&gs, p).divr(&two, p);
                let f1 = pre.mul(&llo.mul(&gs, p).add(&half_w_g2, p), p);
                (f0, f1)
            } else {
                let llo = lg(&dlo, mode, &pi_, p);
                let lhi = lg(&dhi, mode, &pi_, p);
                let dif = lhi.sub(&llo, p);
                let f0 = dif.divr(&bb, p);
                let f1 = dif.mul(&lhi.add(&llo, p), p).divr(&mul(&two, &bb, p), p);
                (f0, f1)
            };
            let wt = mul(&half, &nd.wb, p);
            let c0 = f0.scale(&wt, p);
            let c1 = f1.scale(&wt, p);
            for j in (nd.level as usize)..nl {
                acc0[j] = acc0[j].add(&c0, p);
                acc1[j] = acc1[j].add(&c1, p);
            }
            nodes += 1;
        }
    }
    let mut s0 = vec![];
    let mut s1 = vec![];
    for j in 0..nl {
        let h = rule.step(j as u32);
        s0.push(acc0[j].scale(&h, p));
        s1.push(acc1[j].scale(&h, p));
    }
    Ok(ChartOut { alpha: g.alpha, s0, s1, nsub, nodes, series_nodes, linres })
}

/// Cut measure D = int dx delta(D(x)) in ORIGINAL coordinates (x1 outer, roots in x2):
/// D = int_0^1 dx1 N(x1) / sqrt(disc(x1)); Im I0 = pi D for the -i0 sheet.
pub fn cut_measure(a: &F, b: &F, e: &F, rule: &Rule) -> Result<Vec<F>, String> {
    let p = rule.p;
    let one = fi(p, 1);
    let two = fi(p, 2);
    let four = fi(p, 4);
    if b.is_zero() {
        return Err("cut: b = 0".into());
    }
    let c = div(&sub(&add(a, b, p), e, p), &two, p);
    let dd = sub(&mul(&c, &c, p), &mul(a, b, p), p);
    // disc(x1) = qa x1^2 + qb x1 + qc
    let qa = mul(&four, &dd, p);
    let qb = mul(&mul(&four, b, p), &sub(a, &c, p), p);
    let qc = sub(&mul(b, b, p), &mul(&four, b, p), p);
    let dq = sub(&mul(&qb, &qb, p), &mul(&mul(&four, &qa, p), &qc, p), p);
    let mut br: Vec<(F, Tag)> = vec![(fi(p, 0), Tag::V0), (fi(p, 1), Tag::V1)];
    let mut droots: Option<(F, F)> = None;
    if !is_neg(&dq) && !dq.is_zero() {
        let sdq = sqrt(&dq, p);
        let q = if is_neg(&qb) { div(&sub(&sdq, &qb, p), &two, p) } else { neg(&div(&add(&qb, &sdq, p), &two, p)) };
        let r1 = div(&q, &qa, p);
        let r2 = div(&qc, &q, p);
        for (i, r) in [&r1, &r2].iter().enumerate() {
            if **r > fi(p, 0) && **r < one {
                br.push(((*r).clone(), Tag::Other(i as u8)));
            }
        }
        droots = Some((r1, r2));
    }
    for (k, inv) in [(10u8, a), (20u8, e)] {
        if let Some((lp, lm)) = edge_roots(inv, p)? {
            br.push((lp, Tag::Other(k)));
            br.push((lm, Tag::Other(k + 1)));
        }
    }
    let br = sorted_breaks(br, p)?;
    let nl = rule.jmax as usize + 1;
    let mut acc = vec![fi(p, 0); nl];
    let disc_at = |x: &F, nd: Option<&NodeT>| -> F {
        match (&droots, nd) {
            (Some((r1, r2)), Some(n)) => {
                let a1 = n.t_minus(r1, Tag::Other(0), p);
                let a2 = n.t_minus(r2, Tag::Other(1), p);
                mul(&qa, &mul(&a1, &a2, p), p)
            }
            _ => add(&add(&mul(&qa, &mul(x, x, p), p), &mul(&qb, x, p), p), &qc, p),
        }
    };
    for w in br.windows(2) {
        let (tl, gl) = (&w[0].0, w[0].1);
        let (tr, gr) = (&w[1].0, w[1].1);
        let width = sub(tr, tl, p);
        let half = div(&width, &two, p);
        let mid = add(tl, &half, p);
        let dm = disc_at(&mid, None);
        if is_neg(&dm) || dm.is_zero() {
            continue;
        }
        let beta = sub(&mul(&mul(&two, &c, p), &mid, p), b, p);
        let sdm = sqrt(&dm, p);
        let mut n = 0i64;
        let ub = sub(&one, &mid, p);
        for sg in [1i64, -1] {
            let r = div(&add(&neg(&beta), &mul(&fi(p, sg), &sdm, p), p), &mul(&two, b, p), p);
            if !is_neg(&r) && r <= ub {
                n += 1;
            }
        }
        if n == 0 {
            continue;
        }
        let nf = fi(p, n);
        for nd in &rule.nodes {
            let dl = mul(&half, &nd.dl, p);
            let dr = mul(&half, &nd.dr, p);
            let x = if dl <= dr { add(tl, &dl, p) } else { sub(tr, &dr, p) };
            let ndt = NodeT { t: x.clone(), dl, dr, gl, gr };
            let d = disc_at(&x, Some(&ndt));
            if is_neg(&d) || d.is_zero() {
                continue;
            }
            let f = div(&nf, &sqrt(&d, p), p);
            let c0 = mul(&mul(&half, &nd.wb, p), &f, p);
            for j in (nd.level as usize)..nl {
                acc[j] = add(&acc[j], &c0, p);
            }
        }
    }
    Ok((0..nl).map(|j| mul(&acc[j], &rule.step(j as u32), p)).collect())
}
