//! Reconstruction of rational functions of d, their Laurent expansion at d = 4-2e, and the Gamma-function masters of the q36 family.
use crate::exred::exact::{qi, q_to_fl, Q}; use crate::exred::fl::*; use crate::exred::twoloop::*;  use std::collections::BTreeMap;
pub const M: usize = 10;
/// numerator and denominator in d, exact
#[derive(Clone, Debug, PartialEq)] pub struct Rf { pub n: Vec<Q>, pub d: Vec<Q> }
// ---------- Laurent series ----------
#[derive(Clone, Copy, Debug)] pub struct La<const N: usize> { pub lo: i32, pub s: Ser<N, M> }
impl<const N: usize> La<N> {
    pub fn zero() -> Self { La { lo: 0, s: Ser::ZERO } }
    pub fn mul(&self, o: &Self) -> Self { La { lo: self.lo + o.lo, s: self.s.mul(&o.s) } }
    pub fn add(&self, o: &Self) -> Self { let lo = self.lo.min(o.lo); La { lo, s: self.s.shift(self.lo - lo) + o.s.shift(o.lo - lo) } }
    pub fn scale(&self, k: Fl<N>) -> Self { La { lo: self.lo, s: self.s.scale(k) } }
    pub fn get(&self, o: i32) -> Cx<N> { let i = o - self.lo; if i < 0 { Cx::ZERO } else { assert!((i as usize) < M, "order {} not available", o); self.s.c[i as usize] } }
}
fn poly_eps(p: &Vec<Q>) -> Vec<Q> { let mut o: Vec<Q> = vec![]; for c in p.iter().rev() { let mut n = vec![Q::zero(); o.len() + 1]; for (i, x) in o.iter().enumerate() { n[i] += &(x * &qi(4)); n[i + 1] += &(x * &qi(-2)); } n[0] += c; o = n; } o }
pub fn laurent<const N: usize>(f: &Rf) -> La<N> { let g = |p: &Vec<Q>| { let e = poly_eps(p); let lo = e.iter().position(|x| !x.is_zero()).unwrap(); let mut s = Ser::<N, M>::ZERO; for i in 0..M { if let Some(x) = e.get(lo + i) { s.c[i] = Cx::real(q_to_fl(x)); } } (lo as i32, s) }; if f.n.is_empty() { return La::zero(); } let (a, b) = (g(&f.n), g(&f.d)); La { lo: a.0 - b.0, s: a.1.div(&b.1) } }
/// Gamma(n + m e) exp(m gamma e)
pub fn gamma<const N: usize>(cx: &Ctx<N>, n: i64, m: i64) -> La<N> { let mut r = La { lo: 0, s: if m == 0 { Ser::one() } else { cx.gam1::<M>(m) } };
    if n >= 1 { for j in 1..n { r.s = r.s.lin(2 * j, m); } } else { for j in n..=0 { if j == 0 { assert!(m != 0, "Gamma pole"); r.lo -= 1; r.s = r.s.scale(Fl::one().div_i(m)); } else { r.s = r.s.divlin(2 * j, m); } } } r }
fn inv<const N: usize>(a: &La<N>) -> La<N> { La { lo: -a.lo, s: Ser::one().div(&a.s) } }
/// one-loop function with powers a,b between the ends and c between the two light-like legs, Euclidean, -q^2 = 1; powers n + m e
pub fn g3<const N: usize>(cx: &Ctx<N>, a: (i64, i64), b: (i64, i64), c: (i64, i64)) -> La<N> {
    let gi = |x: (i64, i64)| if x.1 == 0 && x.0 <= 0 { None } else { Some(inv(&gamma(cx, x.0, x.1))) }; let (ia, ib) = (gi(a).unwrap(), gi(b).unwrap()); let t = (a.0 + b.0 + c.0, a.1 + b.1 + c.1);
    gamma(cx, 2 - a.0 - c.0, -1 - a.1 - c.1).mul(&gamma(cx, 2 - b.0 - c.0, -1 - b.1 - c.1)).mul(&gamma(cx, t.0 - 2, t.1 + 1)).mul(&ia).mul(&ib).mul(&inv(&gamma(cx, 4 - t.0, -2 - t.1)))
}
/// integral of the family without numerators whose l (or k) loop is a bubble; includes the sign (-1)^(sum of powers)
pub fn master<const N: usize>(cx: &Ctx<N>, i: &Ix) -> La<N> {
    assert!(i.iter().all(|x| *x >= 0) && !zero(i)); let sg = if i.iter().map(|x| *x as i64).sum::<i64>() % 2 == 0 { 1 } else { -1 }; let a: Vec<i64> = i.iter().map(|x| *x as i64).collect(); let z = (0, 0);
    let rest = |inner: [usize; 3], out: [usize; 3]| -> Option<La<N>> { // inner lines (joined to the outer loop lines 0,q,p1) and the mixed line 6
        let on: Vec<usize> = (0..3).filter(|&n| a[inner[n]] > 0).collect();
        if a[5] == 0 { if on == [0, 1] { return Some(g3(cx, (a[inner[0]], 0), (a[inner[1]], 0), z).mul(&g3(cx, (a[out[0]], 0), (a[out[1]], 0), (a[out[2]], 0)))); } return None; }
        if on.len() != 1 { return None; } let n = on[0]; let b = g3(cx, (a[inner[n]], 0), (a[5], 0), z); let mut p = [(a[out[0]], 0), (a[out[1]], 0), (a[out[2]], 0)]; p[n].0 += a[inner[n]] + a[5] - 2; p[n].1 += 1; Some(b.mul(&g3(cx, p[0], p[1], p[2]))) };
    let r = rest([3, 4, 6], [0, 1, 2]).or_else(|| rest([0, 1, 2], [3, 4, 6])).expect("not a nested bubble"); r.scale(Fl::from_i64(sg))
}
pub fn combine_la<const N: usize>(cx: &Ctx<N>, t: &BTreeMap<Ix, Rf>) -> La<N> { let mut r: Option<La<N>> = None; for (k, f) in t { let x = laurent::<N>(f).mul(&master(cx, k)); r = Some(match r { None => x, Some(y) => y.add(&x) }); } r.unwrap_or(La::zero()) }
/// B0 (Euclidean, -q^2=1)
pub fn bub<const N: usize>(cx: &Ctx<N>) -> La<N> { g3(cx, (1, 0), (1, 0), (0, 0)) }
/// (-s-i0)^(-n e) for s > 0
pub fn phase<const N: usize>(cx: &Ctx<N>, s: Fl<N>, n: i64) -> La<N> { La { lo: 0, s: Ser::expe(Cx::new(-cx.ln(s), cx.pi).mul_i(n)) } }
