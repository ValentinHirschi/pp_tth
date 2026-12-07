//! Massive Hggg* box and Hgg Ward-completing parents, and the massless
//! off-shell three-gluon vertex used in their mixed two-loop QCD correction.
mod box_current;
pub mod massless_triangle;
mod mixed;
mod parents;
mod sewing;
pub use box_current::TransverseBoxCurrent;
pub use mixed::{
    ClosedHiggsHelicity, ClosedHiggsMixed, ClosedHiggsScalarErrors, LIGHT_POLE, MixedDepth,
    massive_series,
};
pub use parents::{ClosedHiggsParents, GluonBridge, ParentClass, classify_parent};
pub use sewing::{MixedSewing, VertexChecks, axial_polarizations, virtualities};
