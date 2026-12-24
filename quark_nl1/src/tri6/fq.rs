//! Fractions to floating point numbers.
use crate::tri6::fpx::Fp;
/// conversion to the working precisions
pub trait ToFp { fn fp<const N: usize>(&self) -> Fp<N>; }
impl ToFp for numerica::domains::rational::Rational { fn fp<const N: usize>(&self) -> Fp<N> { Fp::<N>::from_ratio(self) } }
