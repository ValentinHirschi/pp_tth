//! Scalar one-loop integrals with unit powers, up to five lines, any rational masses, from a common shift m_i^2 -> m_i^2 + x.
//! J_N = (-1)^N int [dk] 1/(D_1..D_N) in d = 4 + 2 dd - 2 eps obeys
//!   (x - x*) J_N' = sum_i g_i J'_{N-1,i} - ((N-3)/2 - dd + eps) J_N ,  S g = -x* 1, sum g = 1/2, S_ij = m_i^2+m_j^2-(r_i-r_j)^2.
//! Transport from x = -i infinity to 0. Sectors at x = 0: 0: x^n, 1: x^(n-eps), 2: x^(n+1/2-eps), 3: x^(n-eps) ln x (collinear triangles).
//! The value returned is the constant of sector 0.
use crate::lower::exact::*;
use crate::lower::fl::*;
use crate::lower::red::{vdot, vlin, Ln, V};

pub const ME: usize = 9; pub const OFF: usize = 2; // orders eps^-2 .. eps^6
pub type S9<const N: usize> = Ser<N, ME>;
pub struct Topo { pub mask: u8, pub n: usize, pub xs: Q, pub gam: Vec<(u8, Q)> }

pub fn topologies(sq: &V, l: &[Ln]) -> Vec<Topo> {
    let nl = l.len(); let mut ms: Vec<u8> = (1u8..1 << nl).collect(); ms.sort_by_key(|m| (m.count_ones(), *m));
    ms.into_iter().map(|mask| {
        let ix: Vec<usize> = (0..nl).filter(|i| mask >> i & 1 == 1).collect(); let n = ix.len();
        let s: Vec<Vec<Q>> = ix.iter().map(|&i| ix.iter().map(|&j| { let d = vlin(&l[i].r, 1, &l[j].r, -1); &(&l[i].m2 + &l[j].m2) - &vdot(sq, &d, &d) }).collect()).collect();
        if n > 1 && s.iter().all(|r| r.iter().all(|x| x.is_zero())) { // scaleless: any g with sum 1/2, x* = 0
            assert!(n == 2); return Topo { mask, n, xs: Q::zero(), gam: ix.iter().map(|i| (mask & !(1 << i), q(1, 4))).collect() }; }
        let mut a: Vec<Vec<Q>> = s.into_iter().map(|mut r| { r.push(qi(1)); r }).collect(); let mut last = vec![qi(1); n]; last.push(qi(0)); a.push(last);
        let inv = inverse(&a); let sol: Vec<Q> = inv.iter().map(|r| &r[n] * &q(1, 2)).collect();
        let gam = if n == 1 { vec![] } else { (0..n).filter(|&i| !sol[i].is_zero()).map(|i| (mask & !(1 << ix[i]), sol[i].clone())).collect() };
        Topo { mask, n, xs: sol[n].clone(), gam }
    }).collect()
}
