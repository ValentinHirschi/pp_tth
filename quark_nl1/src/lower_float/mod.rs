//! The same formulas as exact, red, clif and graphs of `lower`, with 256-bit floats (`real`) instead of fractions. Used without a requested number of digits.
//! The event is still made and checked with rational numbers.
pub mod clif;
pub mod event;
pub mod exact;
pub mod graphs;
pub mod red;
/// back to the exact type of the assembly
pub fn co(c: &red::Co) -> crate::lower::red::Co { c.iter().map(|(m, x)| (*m, crate::lower::exact::Es(std::array::from_fn(|i| x.0[i].rat())))).collect() }
