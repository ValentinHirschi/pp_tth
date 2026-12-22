//! Finite-field IBP for one-loop ttH and two-loop closed-fermion sector probes.
pub mod ibp;
pub mod reconstruct;
pub mod parametric;
pub mod triangle_de;
pub mod routed;
pub mod point_table;
pub mod two_loop_nf;
pub mod d0409;
pub mod checkpoint;

/// Symbolica revision this crate links (Cargo.toml, ../SYMBOLICA.md); recorded with every new table.
pub const SYMBOLICA_REV: &str = "b03bee306b8374b6be81ad4c18dd3bb980bd1586";
