//! Typed structural-zero checks (a diagnostic of the inputs; no gate, threshold or verdict of the combination
//! depends on it).
//!
//! `structural_zero`: a coefficient that is analytically zero (structural zero) against a numerical value and its
//! stated uncertainty. The bare n_l n_h (mixed8) sum has structural zeros at eps^-4 and eps^-3 (Re and Im) and an
//! analytically real leading pole, i.e. Im eps^-2 = 0. A nonzero value with a zero uncertainty is INCONSISTENT; a
//! zero uncertainty needs documented provenance; nothing is snapped, floored or dropped. `exact_zero` is a statement
//! about the central value only, never evidence for an uncertainty. The provenance is a caller-supplied CLAIM, never
//! verified and authenticating nothing; it is accepted only on positive evidence of an identifier (see
//! `provenance_claim`).
use crate::q::*;
use serde_json::{Value, json};

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Verdict {
    ExactZero,
    WithinDocumentedUncertainty,
    WithinUndocumentedUncertainty,
    OutsideUncertainty,
    InconsistentNonzeroWithZeroUncertainty,
    UncertaintyUnavailable,
    ValueUnavailable,
}

impl Verdict {
    pub fn as_str(&self) -> &'static str {
        match self {
            Verdict::ExactZero => "exact_zero",
            Verdict::WithinDocumentedUncertainty => "within_documented_uncertainty",
            Verdict::WithinUndocumentedUncertainty => "within_uncertainty_without_provenance",
            Verdict::OutsideUncertainty => "outside_uncertainty",
            Verdict::InconsistentNonzeroWithZeroUncertainty => "inconsistent_nonzero_with_zero_uncertainty",
            Verdict::UncertaintyUnavailable => "uncertainty_unavailable",
            Verdict::ValueUnavailable => "value_unavailable",
        }
    }
    /// consistent with the structural zero (does not by itself validate anything)
    pub fn consistent(&self) -> bool {
        matches!(self, Verdict::ExactZero | Verdict::WithinDocumentedUncertainty)
    }
}

/// One cell checked against a structural zero.
#[derive(Clone, Debug)]
pub struct StructuralZero {
    pub label: String,
    pub value: Option<Q>,
    pub uncertainty: Option<Q>,
    /// caller-supplied provenance CLAIM for the uncertainty, verbatim, when accepted by `provenance_claim`; `None`
    /// otherwise. It is not verified and authenticates nothing; "documented" only means such a claim was supplied.
    pub provenance: Option<String>,
    /// how the provenance argument was classified (explicit label for omitted, empty and unsupported input)
    pub provenance_input: ProvenanceInput,
    pub verdict: Verdict,
}

/// Classification of a caller-supplied provenance argument (output key `uncertainty_provenance_input`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ProvenanceInput {
    /// no argument
    Omitted,
    /// the empty string
    Empty,
    /// non-empty text without any ASCII letter or digit: NOT accepted as a claim and not echoed
    UnsupportedNoAsciiAlphanumeric,
    /// text with at least one ASCII letter or digit: accepted verbatim as an unverified claim
    AsciiAlphanumericPresent,
}

impl ProvenanceInput {
    pub fn as_str(&self) -> &'static str {
        match self {
            ProvenanceInput::Omitted => "omitted",
            ProvenanceInput::Empty => "empty",
            ProvenanceInput::UnsupportedNoAsciiAlphanumeric => "unsupported_no_ascii_alphanumeric",
            ProvenanceInput::AsciiAlphanumericPresent => "ascii_alphanumeric_present",
        }
    }
}

/// Classify a provenance argument; see `provenance_claim` for the policy.
pub fn provenance_input(provenance: Option<&str>) -> ProvenanceInput {
    match provenance {
        None => ProvenanceInput::Omitted,
        Some("") => ProvenanceInput::Empty,
        Some(p) if p.bytes().any(|b| b.is_ascii_alphanumeric()) => ProvenanceInput::AsciiAlphanumericPresent,
        Some(_) => ProvenanceInput::UnsupportedNoAsciiAlphanumeric,
    }
}

/// Provenance policy (positive evidence, conservative). A caller-supplied provenance text is accepted as a claim only
/// if it contains at least one ASCII alphanumeric character `[0-9A-Za-z]` anywhere (a source identifier such as a
/// section, file, version or reference number); it is then returned unchanged, byte for byte, including any
/// formatting, bidi, filler or whitespace characters around it, and it is never verified. `None`, the empty string
/// and every other text are NOT a claim: whitespace, controls, bidi marks, embeddings and isolates, format and tag
/// characters (also outside the BMP), invisible fillers and blanks (e.g. U+3164, U+2800), and also visible text
/// without an ASCII letter or digit (e.g. CJK or Greek words, symbols, fullwidth or non-ASCII digits). No list of
/// invisible code points and no Unicode letter property is used (fillers are letters by those properties). Because
/// the text is valid UTF-8, an ASCII byte is always an ASCII character. Escape sequences are not decoded: the text
/// `\u200e` is literal ASCII and therefore an accepted claim.
pub fn provenance_claim(provenance: Option<&str>) -> Option<&str> {
    provenance.filter(|p| p.bytes().any(|b| b.is_ascii_alphanumeric()))
}

/// Shared structural-zero check (library, mixed8 helper and command line). Provenance that `provenance_claim` does not
/// accept is treated as absent, so it never yields `within_documented_uncertainty`; its classification is reported
/// explicitly (`uncertainty_provenance_input`). A nonzero value with a zero uncertainty is inconsistent whatever the
/// provenance.
pub fn structural_zero(label: &str, value: Option<&Q>, uncertainty: Option<&Q>, provenance: Option<&str>) -> StructuralZero {
    let provenance_input = provenance_input(provenance);
    let provenance = provenance_claim(provenance);
    let verdict = match (value, uncertainty) {
        (None, _) => Verdict::ValueUnavailable,
        (Some(v), _) if v.is_zero() => Verdict::ExactZero,
        (Some(_), None) => Verdict::UncertaintyUnavailable,
        (Some(_), Some(u)) if u.is_zero() => Verdict::InconsistentNonzeroWithZeroUncertainty,
        (Some(v), Some(u)) if le_abs(v, u) => {
            if provenance.is_some() {
                Verdict::WithinDocumentedUncertainty
            } else {
                Verdict::WithinUndocumentedUncertainty
            }
        }
        _ => Verdict::OutsideUncertainty,
    };
    StructuralZero {
        label: label.into(),
        value: value.cloned(),
        uncertainty: uncertainty.cloned(),
        provenance: provenance.map(String::from),
        provenance_input,
        verdict,
    }
}

impl StructuralZero {
    pub fn withhold(&self) -> bool {
        !self.verdict.consistent()
    }
    pub fn to_json(&self) -> Value {
        let ratio = match (&self.value, &self.uncertainty) {
            (Some(v), Some(u)) if !u.is_zero() => json!(short(&(&v.abs() / u))),
            (Some(v), Some(_)) if !v.is_zero() => json!("zero_denominator"),
            _ => Value::Null,
        };
        json!({"cell": self.label, "structural": "analytically zero", "value": self.value.as_ref().map(short),
            "value_exact": self.value.as_ref().map(qqlive_core::util::rstr), "uncertainty": self.uncertainty.as_ref().map(short),
            "uncertainty_provenance": self.provenance,
            "uncertainty_provenance_status": if self.provenance.is_some() { "caller_claim_unverified" } else { "absent" },
            "uncertainty_provenance_input": self.provenance_input.as_str(),
            "abs_value_over_uncertainty": ratio,
            "verdict": self.verdict.as_str(), "withhold_validation": self.withhold()})
    }
}

/// Structural-zero cells of a bare n_l n_h (mixed8) series: (order index 0..4 for eps^-4..0, part 0=Re 1=Im)
pub const MIXED8_STRUCTURAL_ZEROS: [(usize, usize); 5] = [(0, 0), (0, 1), (1, 0), (1, 1), (2, 1)];

/// Apply the structural-zero check to every structural cell of a mixed8-type series.
pub fn mixed8_structural(label: &str, s: &Ser, provenance: Option<&str>) -> Vec<StructuralZero> {
    MIXED8_STRUCTURAL_ZEROS
        .iter()
        .map(|&(k, part)| {
            let c = if part == 0 { &s[k].re } else { &s[k].im };
            structural_zero(
                &format!("{label}[{}].{}", order_label(k), if part == 0 { "re" } else { "im" }),
                c.v.as_ref(),
                c.e.as_ref(),
                provenance,
            )
        })
        .collect()
}
