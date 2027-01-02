//! Two-loop graphs that fall into one-loop integrals: products, one-loop integrals with a
//! massless bubble inserted, and massless propagators. Both production channels, any event.
//!
//! The numerators are recorded once, exact in the event and the dimension. The integrals are
//! calculated at numerical values of eps with 256 bits; the Laurent series comes from ten
//! values of eps. No stored integral and no start event is needed.
//!
//! Units as in `twoloop_live`: bare, Born-projected, `2 Re` and `2 Im` of `<Born|graph>` summed
//! over spins and colours, `(16 pi^2)^-2` inside, a factor `e^{gamma eps}` for every loop,
//! divided by `m_t^2`, `mu = m_t`, 't Hooft-Veltman scheme.
mod averages;
mod evaluate;
pub mod fam;
pub mod flow;
pub mod fp;
mod package;
pub mod prop;

pub use evaluate::{Event, Options, Timing, Value};
pub use package::{Channel, Graph, Package};
