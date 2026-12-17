//! Nested tanh-sinh (double-exponential) rule on [-1, 1] with node-to-endpoint distances kept
//! explicitly, so that integrands with logarithmic or inverse-square-root endpoint singularities can
//! be evaluated without cancellation. Level j uses step 2^-j; all levels <= J share the nodes of J.
use crate::num::*;

#[derive(Clone)]
pub struct Node {
    /// 1 + x (distance from the left end of [-1,1])
    pub dl: F,
    /// 1 - x (distance from the right end)
    pub dr: F,
    /// weight without the step factor: (pi/2) cosh(k h) / cosh^2((pi/2) sinh(k h))
    pub wb: F,
    /// coarsest level containing this node (0 for k = 0)
    pub level: u32,
}

pub struct Rule {
    pub p: u32,
    pub jmax: u32,
    pub nodes: Vec<Node>,
}

fn level_of(k: i64, jmax: u32) -> u32 {
    if k == 0 {
        return 0;
    }
    let tz = k.unsigned_abs().trailing_zeros().min(jmax);
    jmax - tz
}

impl Rule {
    /// Nodes for levels up to `jmax`, truncated where wb < 2^-(p+24).
    pub fn new(p: u32, jmax: u32) -> Rule {
        let wp = p + 32;
        let pi_ = pi(wp);
        let half_pi = div(&pi_, &fi(wp, 2), wp);
        let h = pow2(-(jmax as i64), wp);
        let cut = pow2(-(p as i64) - 24, wp);
        let one = fi(wp, 1);
        let two = fi(wp, 2);
        let mut nodes = vec![Node { dl: fi(p, 1), dr: fi(p, 1), wb: rp(half_pi.clone(), p), level: 0 }];
        let mut k: i64 = 1;
        loop {
            let kh = mul(&fi(wp, k), &h, wp);
            let u = mul(&half_pi, &sinh(&kh, wp), wp);
            let e = exp(&neg(&mul(&two, &u, wp)), wp); // e^{-2u}
            let ope = add(&one, &e, wp);
            let dr = div(&mul(&two, &e, wp), &ope, wp); // 1 - tanh u
            let dl = div(&two, &ope, wp); // 1 + tanh u
            // sech^2 u = 4 e / (1+e)^2
            let sech2 = div(&mul(&fi(wp, 4), &e, wp), &mul(&ope, &ope, wp), wp);
            let wb = mul(&mul(&half_pi, &cosh(&kh, wp), wp), &sech2, wp);
            if wb < cut {
                break;
            }
            let lv = level_of(k, jmax);
            nodes.push(Node { dl: rp(dl.clone(), p), dr: rp(dr.clone(), p), wb: rp(wb.clone(), p), level: lv });
            nodes.push(Node { dl: rp(dr, p), dr: rp(dl, p), wb: rp(wb, p), level: lv });
            k += 1;
            if k > 1_000_000 {
                break;
            }
        }
        Rule { p, jmax, nodes }
    }
    /// step of level j
    pub fn step(&self, j: u32) -> F {
        pow2(-(j as i64), self.p)
    }
}
