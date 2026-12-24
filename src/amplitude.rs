//! Fixed-helicity q q̄, gg → t t̄ H amplitudes. External particles are ordered
//! beam, beam, top, antitop, Higgs, all with positive energies.
//! The squared amplitudes sum over SU(3) colours and use unit g_s and Htt
//! vertex magnitude. Divide the helicity sum by 36 (q q̄) or 256 (gg)
//! for the spin- and colour-averaged Born.

mod born;
mod external;
mod fermion_coefficients;
mod gg_light;
mod gluon;
mod heavy;
mod light;

pub use born::{BornHelicity, QqBorn};
pub use external::{
    C64, ExternalStates, GG_COLOUR_GRAM, QQBAR_COLOUR_GRAM, colour_generator, colour_inner_product,
    gg_colour_components, qqbar_colour_components,
};
#[cfg(test)]
pub(crate) use external::with_old_expression;
pub use fermion_coefficients::{massive_vacuum_coefficients,open_line_top_coefficients};
pub use gg_light::{GgLightQuarkLoop, GgLightQuarkProjection, GgVirtualHelicity};
pub use gluon::{GgBorn, GgBornHelicity,gg_cdr_commutator_interference};
pub(crate) use gluon::{evanescent_spin_states, visit_evanescent_external};
pub use heavy::{ClosedTopScalars, HeavyVirtualHelicity, QqHeavyQuarkLoop, QqHeavyQuarkProjection};
pub use light::{LightQuarkLoop, LightQuarkProjection, VirtualHelicity};
