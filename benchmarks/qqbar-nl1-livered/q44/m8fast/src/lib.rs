//! m8fast: DIAGNOSTIC fast kernel for the mixed8 group (8 IDs) of the n_l^1 qqbar -> t tbar H bare two-loop
//! amplitude. Library only; its consumer `../nl1q44` owns event intake, gates, uncertainties and packets.
//!
//! `kernel::FastKernel::eval` takes the same `m8hpc::EventInput` as `m8hpc::Kernel::eval` and returns the same
//! `m8hpc::Output` layout, at level J and at level J-1 from one pass (`FastOut::out`, `FastOut::out_lo`).
//! Physics, traces and assembly are those of `../m8hpc`. The two deformed 2-D triangle integrations are
//! replaced by one real shear chart shared by both orientations (orientation B by the exact Feynman-parameter
//! permutation x0 <-> x1), with exact one-coordinate primitives (closed form for |w| >= 1/8, exact-rational
//! series for |w| < 1/8) and nested tanh-sinh in the outer coordinate split at vertices and edge zeros. The
//! heavy bubble uses real-axis tanh-sinh with exact -i0 logarithms. `chart.rs` and `kernel.rs` are unchanged
//! from their reviewed source. The chart refuses ill-conditioned events (threshold gaps, extreme shear,
//! close break points) instead of returning a value.
pub mod chart;
pub mod kernel;
