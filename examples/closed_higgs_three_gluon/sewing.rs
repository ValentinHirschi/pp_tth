//! Independent tensor checks for the public massive/light current sewing.
use super::{
    coefficients::{Amplitude, empty},
    collier_check::Collier,
    graphs::{Bridge, Class},
};
pub(super) use pp_tth::two_loop::closed_higgs_three_gluon::virtualities;
use pp_tth::{
    amplitude::{C64, GgBorn},
    contraction::ColourHelicities,
    two_loop::closed_higgs_three_gluon::MixedSewing,
};
use serde_json::{Value, json};
use std::array;

pub(super) struct Sewing(MixedSewing);
impl Sewing {
    pub(super) fn new(
        born: &GgBorn,
        ward: Option<usize>,
        control: Option<&str>,
    ) -> Result<Self, String> {
        let angles = virtualities(born);
        if control.is_none() {
            return MixedSewing::new(born, ward).map(Self);
        }
        let mut records = Vec::new();
        if let Some(point) = control {
            for (b, t, s) in [
                (Bridge::S, angles[1], 0.),
                (Bridge::R1, angles[2], angles[0]),
                (Bridge::R2, angles[3], angles[0]),
            ] {
                records.push(Collier::new(point, b.index(), t, s)?);
            }
        }
        MixedSewing::with_validator(born, ward, |b, _, _, ext, p, q, val| {
            records
                .get(b.index() - 1)
                .map_or(Ok(0.), |reference| reference.check(ext, p, q, val))
        })
        .map(Self)
    }
    pub(super) fn hard_parent(
        &self,
        class: Class,
        heavy: &ColourHelicities,
        bubbles: &[[C64; 5]; 4],
    ) -> Result<ColourHelicities, String> {
        self.0.hard_parent(class, heavy, &bubbles.map(|r| r[1]))
    }
    pub(super) fn evaluate(
        &self,
        b: Bridge,
        native: &Amplitude,
    ) -> Result<(Amplitude, Value), String> {
        let (pole, p) = self.0.apply(b, &native[3], 0)?;
        let (finite, f) = self.0.apply(b, &native[3], 1)?;
        let (derivative, d) = self.0.apply(b, &native[4], 0)?;
        let mut out = empty();
        out[3] = pole;
        out[4] = array::from_fn(|h| array::from_fn(|c| finite[h][c] + derivative[h][c]));
        let c = self.0.checks(b)?;
        let mut diagnostics = json!({"two_on_shell_fit":c.two_on_shell_fit,"vector_alignment":c.vector_alignment,
            "ward_identity":c.ward_identity,"direct_collier":c.independent_tensor,"local_uv_pole":c.local_uv_pole});
        diagnostics["heavy_parent_fit_max_abs"] = json!(p.max(f).max(d));
        Ok((out, diagnostics))
    }
}
