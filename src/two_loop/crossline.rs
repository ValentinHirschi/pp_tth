//! Cross-line kernel for dressed-line one-loop hosts, extended to the gluon
//! channel (WP4/WP5 of the bubble-insertion plan).
//!
//! A light-quark (or gluon, ghost) bubble on a massless gluon line of a
//! one-loop host turns that line into a propagator with power 1 + ε (metric
//! part) or 2 + ε (longitudinal part). This module evaluates such hosts with
//! Born-projected numerators:
//!
//! * `secdec`: route A, sector decomposition with first- and second-order
//!   endpoint subtraction and contour deformation (any number of lines);
//! * `engine`: exact-in-D HV numerator tables, with three-gluon vertex slots
//!   (metric wires plus loop-dependent scalar ports) and polarisation vectors;
//! * `gg`: gg → tt̄H hosts from the native routes, Born, colour, Ward pieces;
//! * `hyper`: route B for triangles, the dressed-line Feynman parameter in
//!   closed form (₂F₁ with explicit i0) and a subtracted one-dimensional rest.
//!
//! Conventions are those of the released bubble packages: 2 Σ_{h,c} B* M_G,
//! HV, Feynman gauge, g_s = |g_Htt| = 1, raw measure (μ²)^ε/(16π²) dᴰk/(iπ^{D/2})
//! per loop, opposite-beam polarisation reference, per light flavour.

pub mod cx;
pub mod engine;
pub mod gg;
pub mod hyper;
pub mod secdec;
