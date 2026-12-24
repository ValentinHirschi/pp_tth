//! exact coefficients times scalar masters, light factor and product
use crate::exred::exact::*; use crate::exred::fl::*; use crate::exred::flow::{mask_of, ME, OFF, S8};
use std::collections::BTreeMap;
// (family,row)
pub fn global(fam: &str, c: &Coeffs) -> Coeffs { c.iter().map(|(m, x)| (mask_of(&mask_name(fam, *m)), x.clone())).collect() }
pub fn add_coeffs(a: &mut Coeffs, b: &Coeffs) { for (m, c) in b { a.entry(*m).or_insert_with(Es::zero).add(c); } a.retain(|_, c| !c.is_zero()); }
pub type Fco<const N: usize> = Vec<(u8, [Fl<N>; MO])>;
pub fn to_float<const N: usize>(c: &Coeffs) -> Fco<N> { c.iter().map(|(m, x)| (*m, std::array::from_fn(|i| q_to_fl(&x.0[i])))).collect() }
/// orders eps^-2..eps^2 of sum c_L I_L, I = (-1)^n J, and the largest single contribution |c_L[k] J_L[o-k]| per order;
/// kmax limits the coefficient order used (for the truncation test)
pub fn combine<const N: usize>(c: &Fco<N>, j: &BTreeMap<u8, S8<N>>, kmax: usize) -> ([Cx<N>; 5], [f64; 5]) {
    let mut s = [Cx::<N>::ZERO; 5]; let mut big = [0f64; 5];
    for (m, x) in c { let ser = &j[m]; let neg = m.count_ones() % 2 == 1;
        for o in 0..5usize { for k in 0..=o.min(kmax).min(MO - 1) { let t = ser.c[o - k].scale(x[k]); if neg { s[o] -= t } else { s[o] += t } big[o] = big[o].max(t.re.to_f64().abs()).max(t.im.to_f64().abs()); } } }
    let _ = (ME, OFF); (s, big)
}
/// L = exp(gamma e) 2(d-2)/(d-1) Gamma(e) Gamma(1-e)^2/Gamma(2-2e) (-s-i0)^(-e): orders eps^-1..eps^2 (index 0 = eps^-1)
pub fn light<const N: usize>(cx: &Ctx<N>, s: Fl<N>) -> Ser<N, 6> {
    // 2(2-2e)/(3-2e)/(1-2e) * Gamma(1+e)Gamma(1-e)^2/Gamma(1-2e) exp(gamma e) / e ; gamma powers: 1-2+2 = 1
    let g = cx.gam1::<6>(-1); let mut r = cx.gam1::<6>(1).mul(&g).mul(&g).div(&cx.gam1::<6>(-2)); r = r.lin(8, -4).divlin(6, -2).divlin(2, -2);
    r.mul(&Ser::expe(Cx::new(-cx.ln(s), cx.pi)))
}
