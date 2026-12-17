//! c0p1: shear-chart primitives for the equal-mass top-loop triangle C0(s, s34, mH^2; mt, mt, mt) of the mixed8
//! group, as used by `m8fast`.
//!
//! Definition: C0 = -e^{gamma eps} Gamma(1+eps) int_simplex dx (Delta - i0)^{-1-eps} (mu^2)^{eps},
//!   Delta = mt^2 - x1 s - x2 s34 + s x1^2 + 2 c x1 x2 + s34 x2^2, c = (s + s34 - mH^2)/2.
//! Modules: `c0` (shear-linearised Feynman parameters, exact inner integral, chart geometry), `quad` (tanh-sinh
//! rules), `num` (multiprecision real/complex helpers). Only these modules are part of the q44 package.
pub mod c0;
pub mod num;
pub mod quad;
