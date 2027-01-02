//! Conversions of the two-loop interference `2 sum conj(M0) M2` of `q qbar, g g -> t tbar H`.
//!
//! The sum of the two-loop graphs is **bare**. Mass, fields, Yukawa and strong coupling make it
//! **renormalised**; minimal subtraction of the infrared poles makes it **subtracted** (the
//! finite remainder). Each step, and the change to another scale mu, needs only one-loop
//! amplitudes through `eps^2`, which [`oneloop_live`] calculates at the point.
//!
//! ```no_run
//! use twoloop_scheme::{Channel, Form, Interference, LowerOrders};
//! # fn bare_sum() -> Interference { unimplemented!() }
//! let lower = LowerOrders::new(Channel::Gg, ["12", "-147/50", "-19/5", "-399/100", "-73/25"],
//!     "2343056035488559/4503599627370496", "173.3").unwrap();
//! let bare: Interference = bare_sum(); // rows by powers of n_l, n_h, N; eps^-4 to eps^0
//! let m = 173.3;
//! let finite = lower.convert(&bare, (Form::Bare, m), (Form::Subtracted, 2.0 * m)).unwrap();
//! ```
//!
//! Conventions: alpha_s with `n_l` flavours, the top decoupled; top mass, field and Yukawa
//! coupling on shell; 't Hooft-Veltman scheme; measure `exp(gamma_E eps)` per loop; expansion in
//! `alpha_s/(4 pi)`, with `1/(16 pi^2)` per loop inside the numbers; `g_s` and the Htt coupling
//! taken out; sums over spins and colours, no average; the same mu for both subtractions.
mod colour;
mod constants;
mod convert;
mod dual;
mod infrared;
mod insertion;
mod one_loop;
mod series;

pub use convert::{Error, Form, Interference, LowerOrders, Row, Value, ORDERS};
pub use oneloop_live::kinematics::Channel;
