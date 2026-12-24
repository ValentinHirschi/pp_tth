//! Geometry of the lines 1,2,A,B and the ordinary one-loop integrals K_S in d and d-2 at numerical eps.
use crate::tri6::exact::{dot, inverse, qi, vadd, Q, V4};
use crate::tri6::fpx::*;
use crate::tri6::graphs::Event;

pub struct Geo<const N: usize> { pub r: [V4; 4], pub m2: [i64; 4], pub y: Vec<Vec<Fp<N>>>, pub gram: Vec<Vec<Fp<N>>>, pub ginv: Vec<Vec<Fp<N>>>, pub r2: [Fp<N>; 4], pub rq: [Fp<N>; 4], pub s: Fp<N>, pub qp: [Fp<N>; 4] }
/// call after use_event (the metric of the thread is the Gram matrix)
pub fn geometry<const N: usize>(e: &Event) -> Geo<N> {
    let v = |a: [i64; 4]| -> V4 { a.map(qi) }; let r = [v([0, 0, 0, 0]), v([-1, -1, 0, 0]), v([0, 0, -1, 0]), v([-1, -1, 0, 1])]; let m2 = [0, 0, 1, 1]; let f = |x: &Q| Fp::<N>::from_rat(x);
    let y = (0..4).map(|i| (0..4).map(|j| { let d = vadd(&r[i], &r[j], &qi(-1)); f(&(&qi(m2[i] + m2[j]) - &dot(&d, &d))) }).collect()).collect();
    let g: Vec<Vec<Q>> = e.gram.iter().map(|x| x.to_vec()).collect(); let gi = inverse(&g); let qq = v([1, 1, 0, 0]);
    Geo { y, gram: g.iter().map(|x| x.iter().map(f).collect()).collect(), ginv: gi.iter().map(|x| x.iter().map(f).collect()).collect(),
        r2: std::array::from_fn(|i| f(&dot(&r[i], &r[i]))), rq: std::array::from_fn(|i| f(&dot(&r[i], &qq))), s: f(&e.s), qp: std::array::from_fn(|i| { let mut u = v([0; 4]); u[i] = qi(1); f(&dot(&u, &qq)) }), r, m2 }
}
pub fn bits(m: usize) -> Vec<usize> { (0..4).filter(|i| m >> i & 1 == 1).collect() }
pub fn order() -> Vec<usize> { let mut v: Vec<usize> = (0..16).collect(); v.sort_by_key(|m| m.count_ones()); v }
