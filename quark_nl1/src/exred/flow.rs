//! The scalar integrals: common
//! J_N = (-1)^N I_N obeys (x-x*) J_N' = sum_i g_i J_{N-1,i}' - ((N-3)/2 + eps) J_N with S g = -x* 1, sum g = 1/2,
//! S_ij = m_i^2+m_j^2-(r_i-r_j)^2.  At x=0 the exponents 0, -eps, 1/2-eps are separated and only the
//! first (the dimensionally regulated value) is returned.
use crate::exred::exact::*;
use crate::exred::fl::*;

pub const ME: usize = 8; pub const OFF: usize = 2; // orders eps^-2 .. eps^5
pub type S8<const N: usize> = Ser<N, ME>;
pub const NAMES: [char; 6] = ['G', 'Q', 'A', 'B', 'C', 'D'];

pub fn mask_of(s: &str) -> u8 { s.chars().map(|c| 1u8 << NAMES.iter().position(|x| *x == c).unwrap()).sum() }

pub fn smat(k: &Kin, idx: &[usize]) -> Vec<Vec<Q>> {
    idx.iter().map(|&i| idx.iter().map(|&j| { let (a, b) = (&k.lines[&NAMES[i]], &k.lines[&NAMES[j]]); let d = vadd(&a.r, &b.r, &qi(-1)); &(&a.m2 + &b.m2) - &dot(&d, &d) }).collect()).collect()
}
