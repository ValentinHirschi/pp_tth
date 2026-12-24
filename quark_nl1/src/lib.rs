//! The finite part of the two-loop amplitude q qbar -> t tbar H with one closed light-quark loop, at any event. See README.md.
//!
//! `api::evaluate` takes one exact event, `ask::run` a JSON request.
#![allow(dead_code)] // some structures keep intermediate values under their names although nothing reads them
#![allow(clippy::all)]
pub mod api;
pub mod ask;
mod assembly;
mod digits;
mod dressed;
mod dressed_float;
mod eval;
mod exred;
mod fast;
mod gate;
mod groups;
mod lower;
mod lower_float;
mod masses;
mod parts;
mod real;
mod tri6;
mod zeros;
