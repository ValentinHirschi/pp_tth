//! The same formulas as numer, top, tr and reduce of `dressed`, with 256-bit floats (`real`) instead of fractions. Used without a requested number of digits.
pub mod numer;
pub mod reduce;
pub mod top;
pub mod tr;
/// the exact event and the exact momentum family in floats; exact zeros stay zeros
pub fn kin(k: &crate::dressed::numer::Kin) -> numer::Kin { let f = crate::real::R::from; numer::Kin { name: k.name.clone(), inv: std::array::from_fn(|i| f(&k.inv[i])), orient: k.orient, mh2: f(&k.mh2), g: std::array::from_fn(|i| std::array::from_fn(|j| f(&k.g[i][j]))) } }
fn conv(x: &[Vec<numerica::domains::rational::Rational>]) -> Vec<Vec<crate::real::R>> { x.iter().map(|r| r.iter().map(crate::real::R::from).collect()).collect() }
pub fn family(k: &crate::dressed::reduce::Family) -> reduce::Family { reduce::Family { lines: k.lines.clone(), y: conv(&k.y), rr: conv(&k.rr), pin: conv(&k.pin), rb: std::array::from_fn(|i| crate::real::R::from(&k.rb[i])) } }
