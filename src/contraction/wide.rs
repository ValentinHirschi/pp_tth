//! Compensated 106-bit arithmetic for the inverse momentum chart and the
//! cancellation of large individual signed-target and master coefficients.
use super::ColourHelicities;
use crate::amplitude::C64;
use symbolica::domains::float::{Complex, DoubleFloat, RealLike};

pub(super) type Wide = DoubleFloat;
pub(super) type WideComplex = Complex<Wide>;
pub(super) type WideRows = [[WideComplex; 3]; 16];

pub(super) fn widen(z: C64) -> WideComplex {
    WideComplex::new(Wide::from(z.re), Wide::from(z.im))
}

pub(super) fn narrow(z: WideComplex) -> C64 {
    C64::new(z.re.to_f64(), z.im.to_f64())
}

pub(super) fn narrow_rows(rows: &WideRows) -> ColourHelicities {
    rows.map(|r| r.map(narrow))
}

pub(super) fn multiply_add(out: &mut WideRows, amplitude: &ColourHelicities, weight: Wide) {
    for (value, &source) in out.iter_mut().flatten().zip(amplitude.iter().flatten()) {
        *value += widen(source) * weight;
    }
}
