//! Primary route: Gamma(1+eps)/eps times the Feynman-parameter integral
//!   J(eps) = int_0^1 (F(x) - i0)^(-eps) dx,  F = m0 x + m1 (1-x) - q x (1-x),
//! expanded through the cubic log moments int_0^1 log^k(F - i0) dx, k = 0..3.
//! F is factorised exactly at its real roots; [0,1] is split at the interior roots and every
//! sub-interval is integrated with a tanh-sinh rule whose nodes carry t, 1-t and their logarithms,
//! so endpoint log singularities are evaluated without cancellation. On a sub-interval where
//! F < 0 the -i0 prescription gives log(F - i0) = log|F| - i pi.
use crate::keys::Kind;
use crate::mp::*;
use numerica::domains::float::{FloatLike, Real};
use numerica::domains::rational::Rational;
use std::sync::OnceLock;

pub struct Node {
    pub t: F,
    pub v: F,
    pub lt: F,
    pub lv: F,
    pub w: F,
}

/// tanh-sinh resolutions (nodes per unit of the transformed variable); range |u| <= 5
pub const LEVELS: [i64; 7] = [8, 16, 32, 64, 128, 256, 512];

pub struct NodeCache {
    pub prec: u32,
    levels: Vec<OnceLock<Vec<Node>>>,
}

impl NodeCache {
    pub fn new(prec: u32) -> NodeCache {
        NodeCache { prec, levels: (0..LEVELS.len()).map(|_| OnceLock::new()).collect() }
    }
    pub fn get(&self, li: usize) -> &[Node] {
        self.levels[li].get_or_init(|| build_nodes(self.prec, LEVELS[li]))
    }
}

fn build_nodes(prec: u32, d: i64) -> Vec<Node> {
    let one = fi(1, prec);
    let pi = one.pi();
    let dd = fi(d, prec);
    let two = fi(2, prec);
    let mut out = Vec::with_capacity((10 * d + 1) as usize);
    for i in -5 * d..=5 * d {
        let u = fi(i, prec) / &dd;
        let eu = u.exp();
        let emu = eu.inv();
        let sinh = (eu.clone() - &emu) / &two;
        let cosh = (eu + &emu) / &two;
        let w = (-(pi.clone() * &abs(&sinh))).exp();
        let lo = w.clone() / &(one.clone() + &w);
        let hi = one.clone() / &(one.clone() + &w);
        let (t, v) = if i < 0 { (lo, hi) } else { (hi, lo) };
        let weight = pi.clone() * &cosh * &t * &v / &dd;
        let lt = t.log();
        let lv = v.log();
        out.push(Node { t, v, lt, lv, w: weight });
    }
    out
}

/// Exact factorisation data of F for one key at one precision.
pub struct Integrand {
    pub m0: i64,
    pub m1: i64,
    pub q: F,
    pub prec: u32,
    /// J(eps) exactly when q = 0 (scaleless or constant F)
    pub special: Option<Ser>,
    pub roots: Vec<F>,
    pub splits: Vec<F>,
    pub log_abs_q: F,
}

pub fn masses(kind: Kind) -> (i64, i64) {
    match kind {
        Kind::Massless => (0, 0),
        Kind::Mixed => (0, 1),
        Kind::Equal => (1, 1),
        Kind::Tadpole => panic!("tadpole has no Feynman-parameter integral here"),
    }
}

impl Integrand {
    pub fn new(kind: Kind, q: &Rational, prec: u32) -> Integrand {
        let (m0, m1) = masses(kind);
        let qf = fr(q, prec);
        let zero = fi(0, prec);
        let one = fi(1, prec);
        if q.is_zero() {
            let special = match kind {
                // scaleless: J = 0 identically in dimensional regularisation (cell = 0)
                Kind::Massless => Ser::zero(prec),
                // F = 1 - x: int (1-x)^(-eps) = 1/(1-eps)
                Kind::Mixed => Ser::lin_inv(&one, &fi(-1, prec)),
                // F = 1
                _ => Ser::one(prec),
            };
            return Integrand { m0, m1, q: qf, prec, special: Some(special), roots: vec![], splits: vec![zero, one], log_abs_q: fi(0, prec) };
        }
        let roots: Vec<F> = if m1 == 0 {
            // F = m0 x - q x (1-x) = q x (x - (1 - m0/q))
            vec![zero.clone(), one.clone() - &(fi(m0, prec) / &qf)]
        } else if m0 == 0 {
            // F = (1-x)(m1 - q x)
            vec![one.clone(), fi(m1, prec) / &qf]
        } else {
            let disc = one.clone() - &(fi(4, prec) / &qf);
            if !(disc < zero) {
                let d = disc.sqrt();
                vec![(one.clone() - &d) / &fi(2, prec), (one.clone() + &d) / &fi(2, prec)]
            } else {
                vec![]
            }
        };
        let mut splits = vec![zero.clone(), one.clone()];
        for r in &roots {
            if *r > zero && *r < one && !splits.iter().any(|s| s == r) {
                splits.push(r.clone());
            }
        }
        splits.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let log_abs_q = abs(&qf).log();
        Integrand { m0, m1, q: qf, prec, special: None, roots, splits, log_abs_q }
    }

    /// F = 1 - x written with an exact root at x = 1 (no q = 0 shortcut): int (1-x)^(-eps) = 1/(1-eps),
    /// used as an independent quadrature of the tadpole Gamma(1+eps)/(eps(1-eps)).
    pub fn tadpole_factor(prec: u32) -> Integrand {
        Integrand {
            m0: 0,
            m1: 1,
            q: fi(0, prec),
            prec,
            special: None,
            roots: vec![fi(1, prec)],
            splits: vec![fi(0, prec), fi(1, prec)],
            log_abs_q: fi(0, prec),
        }
    }

    fn f_at(&self, x: &F) -> F {
        let one = fi(1, self.prec);
        let y = one - x;
        fi(self.m0, self.prec) * x + &(fi(self.m1, self.prec) * &y) - &(self.q.clone() * x * &y)
    }

    /// Measure of {x in [0,1] : F(x) < 0} from the sub-interval signs (used by the exact branch identity).
    pub fn negative_measure(&self) -> F {
        let mut m = fi(0, self.prec);
        for win in self.splits.windows(2) {
            let mid = (win[0].clone() + &win[1]) / &fi(2, self.prec);
            if self.f_at(&mid) < fi(0, self.prec) {
                m = m + &(win[1].clone() - &win[0]);
            }
        }
        m
    }

    /// J(eps) through eps^3 at one tanh-sinh resolution.
    pub fn j_series(&self, nodes: &[Node]) -> Ser {
        if let Some(s) = &self.special {
            return s.clone();
        }
        let p = self.prec;
        let one = fi(1, p);
        let zero = fi(0, p);
        let pi = one.pi();
        let mut logs: Vec<C> = vec![C::zero(p); NS];
        for win in self.splits.windows(2) {
            let (start, end) = (&win[0], &win[1]);
            let width = end.clone() - start;
            let mid = (start.clone() + end) / &fi(2, p);
            let phi = if self.f_at(&mid) < zero { -pi.clone() } else { zero.clone() };
            let lw = width.log();
            let mut s = [zero.clone(), zero.clone(), zero.clone(), zero.clone()];
            for nd in nodes {
                let a = if !self.roots.is_empty() {
                    let mut val = self.log_abs_q.clone();
                    for r in &self.roots {
                        val = if r == start {
                            val + &lw + &nd.lt
                        } else if r == end {
                            val + &lw + &nd.lv
                        } else if r < start {
                            val + &(start.clone() - r + &(width.clone() * &nd.t)).log()
                        } else {
                            val + &(r.clone() - end + &(width.clone() * &nd.v)).log()
                        };
                    }
                    val
                } else {
                    let x = start.clone() + &(width.clone() * &nd.t);
                    let y = one.clone() - end + &(width.clone() * &nd.v);
                    (fi(self.m0, p) * &x + &(fi(self.m1, p) * &y) - &(self.q.clone() * &x * &y)).log()
                };
                let wt = width.clone() * &nd.w;
                let a2 = a.clone() * &a;
                s[0] = s[0].clone() + &wt;
                s[1] = s[1].clone() + &(wt.clone() * &a);
                s[2] = s[2].clone() + &(wt.clone() * &a2);
                s[3] = s[3].clone() + &(wt * &a2 * &a);
            }
            // (A + i phi)^k expanded
            let phi2 = phi.clone() * &phi;
            let three = fi(3, p);
            let m = [
                C::new(s[0].clone(), zero.clone()),
                C::new(s[1].clone(), phi.clone() * &s[0]),
                C::new(s[2].clone() - &(phi2.clone() * &s[0]), fi(2, p) * &phi * &s[1]),
                C::new(
                    s[3].clone() - &(three.clone() * &phi2 * &s[1]),
                    three * &phi * &s[2] - &(phi2 * &phi * &s[0]),
                ),
            ];
            for k in 0..NS {
                logs[k] = logs[k].add(&m[k]);
            }
        }
        // J_k = (-1)^k / k! * int log^k
        let fact = [1i64, 1, 2, 6];
        Ser((0..NS)
            .map(|k| {
                let c = logs[k].scale(&fq(if k % 2 == 0 { 1 } else { -1 }, fact[k], p));
                c
            })
            .collect())
    }
}

/// Result of the resolution and precision ladders for one key.
pub struct QuadResult {
    /// Laurent coefficients eps^-1 .. eps^2 at the higher precision and finest converged resolution
    pub cell: Vec<C>,
    /// |cell(res) - cell(res/2)| at the working precision
    pub res_diff: Vec<C>,
    /// |cell(p1) - cell(p2)| at the converged resolution
    pub prec_diff: Vec<C>,
    pub level: i64,
    pub converged: bool,
    pub negative_measure: F,
}

pub fn ladder(make: &dyn Fn(u32) -> Integrand, caches: [&NodeCache; 2], consts: [&Consts; 2], tol_bits: u32) -> QuadResult {
    let p1 = caches[0].prec;
    let ig1 = make(p1);
    let tol = pow2m(tol_bits, p1);
    let mut prev = consts[0].cell_from_j(&ig1.j_series(caches[0].get(0)));
    let mut conv: Option<(usize, Vec<C>, Vec<C>)> = None;
    let mut last = (0usize, prev.clone(), prev.clone());
    for li in 1..LEVELS.len() {
        let cur = consts[0].cell_from_j(&ig1.j_series(caches[0].get(li)));
        let diff: Vec<C> = cur.iter().zip(&prev).map(|(a, b)| a.sub(b)).collect();
        let ok = li >= 2
            && cur.iter().zip(&diff).all(|(c, d)| d.mag() <= tol.clone() * &maxf(fi(1, p1), c.mag()));
        last = (li, cur.clone(), diff.clone());
        if ok {
            conv = Some((li, cur, diff));
            break;
        }
        prev = cur;
    }
    let converged = conv.is_some();
    let (li, c1, diff) = conv.unwrap_or(last);
    let ig2 = make(caches[1].prec);
    let c2 = consts[1].cell_from_j(&ig2.j_series(caches[1].get(li)));
    let prec_diff: Vec<C> = c2
        .iter()
        .zip(&c1)
        .map(|(a, b)| {
            let mut bb = b.clone();
            bb.set_prec(caches[1].prec);
            a.sub(&bb)
        })
        .collect();
    QuadResult { cell: c2, res_diff: diff, prec_diff, level: LEVELS[li], converged, negative_measure: ig1.negative_measure() }
}
