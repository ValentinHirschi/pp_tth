//! Exact (finite-field and rational) Born-projected two-loop numerators.
//!
//! The binary64 fit of `contraction::two_loop` stays as a check path. This
//! module evaluates the same native graph networks in an exact ring
//! (F_p(i) for p ≡ 11 mod 12, or a 320-bit complex check ring), reconstructs
//! the loop-momentum polynomial exactly, maps it onto an integral family and
//! lifts the coefficients to rationals by Chinese remaindering.
//!
//! The exact family tables C_a are the Born interference in top-mass units
//! (Born and numerator with m_t = 1). The stage-1/stage-2 binary64
//! `out/requests` coefficients of the grouped T1 reduction equal
//! C_a / binary64(m_t/GeV), i.e. C_a / 173.3 (`family::FAMILY_FILE_CONVENTION`).
pub mod born;
pub mod checks;
pub mod driver;
pub mod family;
pub mod field;
pub mod graphs;
pub mod line;
pub mod point;
