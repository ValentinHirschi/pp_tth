//! Exact (finite-field and rational) Born-projected two-loop numerators.
//!
//! The binary64 fit of `contraction::two_loop` stays as a check path. This
//! module evaluates the same native graph networks in an exact ring
//! (F_p(i) for p ≡ 11 mod 12, or a 320-bit complex check ring), reconstructs
//! the loop-momentum polynomial exactly, maps it onto an integral family and
//! lifts the coefficients to rationals by Chinese remaindering.
pub mod born;
pub mod checks;
pub mod driver;
pub mod family;
pub mod field;
pub mod graphs;
pub mod line;
pub mod point;
