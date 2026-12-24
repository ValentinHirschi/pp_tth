//! The event of `crate::lower::event`, converted.
use crate::lower_float::exact::*;
use crate::lower_float::red::V;
#[derive(Clone, Debug)]
pub struct Ev { pub s: Q, pub sq: V, pub p: [V; 5], pub s34: Q, pub s35: Q, pub s45: Q }
impl Ev { pub fn new(e: &crate::lower::event::Ev) -> Ev { let f = |x: &crate::lower::exact::Q| Q::from(x); let v = |x: &crate::lower::red::V| -> V { std::array::from_fn(|i| f(&x[i])) }; Ev { s: f(&e.s), sq: v(&e.sq), p: std::array::from_fn(|i| v(&e.p[i])), s34: f(&e.s34), s35: f(&e.s35), s45: f(&e.s45) } } }
