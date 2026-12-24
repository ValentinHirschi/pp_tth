//! From the numerators to the group value: reduction, masters, light factor, normalisation, errors.
use crate::exred::assemble::*; use crate::exred::exact::*; use crate::exred::fl::*; use crate::exred::flow::*; use crate::exred::graphs::*;
use std::collections::BTreeMap;
pub fn families(k: &Kin, p: &[V4; 4]) -> Vec<Family> { FAMN.iter().map(|f| family(f, k, p)).collect() }
pub fn tops() -> Vec<u8> { ["GQAB", "GABC", "GADC"].iter().map(|s| mask_of(s)).collect() }
/// S_i orders eps^-1..eps^1 (index 0..2) from combine (index 0 = eps^-2)
pub fn s_series<const N: usize>(c: &Coeffs, j: &BTreeMap<u8, S8<N>>) -> ([Cx<N>; 3], f64) { let (x, b) = combine(&to_float::<N>(c), j, 9); let mut can = 0f64; for o in 1..4 { can = can.max(b[o] / x[o].abs().to_f64()); } ([x[1], x[2], x[3]], can) }
/// the eps^-2 coefficient of S, which must vanish: no assertion here, the assembly judges the rest
pub fn s_lead<const N: usize>(c: &Coeffs, j: &BTreeMap<u8, S8<N>>) -> Cx<N> { combine(&to_float::<N>(c), j, 9).0[0] }
/// V orders eps^-2..eps^0 = -2 L S/(s^2 (16 pi^2)^2 mt^2)
pub fn value<const N: usize>(cx: &Ctx<N>, s: &Q, l: &Ser<N, 6>, x: &[Cx<N>; 3]) -> [Cx<N>; 3] {
    let mt = crate::masses::mt(); let mt = q(mt.0, mt.1); let sp = (cx.pi * cx.pi).mul_i(16); let [_, _, _, tf] = colours(); let tf2 = q_to_fl::<N>(&(&(&tf * &tf) * &qi(8))); // colour sum T_F^2 (N^2-1)
    // 2 * (-T_F/(16 pi^2) L) * 1/s^2 * T_F^2 (N^2-1) * 1/(16 pi^2) / mt^2
    let f = -(q_to_fl::<N>(&(&qi(2) * &tf)) * tf2 / (sp * sp * q_to_fl::<N>(&(&(s * s) * &(&mt * &mt)))));
    std::array::from_fn(|n| { let mut r = Cx::ZERO; for i in 0..=n { r += l.c[i] * x[n - i]; } r.scale(f) })
}
