//! Exact combination of the eight role packets with the lower record (formulas in README.md and docs/api.md).
//! Additions and subtractions of exact rationals only; nothing is evaluated, transported or rescaled.
use crate::lower::Lower;
use crate::q::*;
use crate::refcheck::{StructuralZero, mixed8_structural};
use qqlive_core::packet::{RolePacket, Status};
use serde_json::{Value, json};

pub const SCHEMA: &str = "qqlive-finalize-v2";
pub const N_H_ROLE: &str = "mixed8";

pub const NORMALISATION: &str = "Coefficient of n_l^1 at n_h = 1 (multiply by n_l for n_l light flavours). Unaveraged colour and \
helicity sums (Born average 1/36 reported separately only). HV, D = 4 - 2 eps, g_s = |g_Htt| = 1, (16 pi^2)^-1 per loop included, values in \
GeV^-2. exp chart: (4 pi)^eps e^{-gamma_E eps} stripped per loop, (mu^2)^eps with mu = mt = 1733/10 GeV; mH = 125 GeV. Laurent orders \
eps^-4..eps^0. No other scale or chart is accepted and nothing is transported.";

/// Packet coefficients as exact cells.
pub fn packet_series(p: &RolePacket) -> Ser {
    std::array::from_fn(|k| {
        let c = &p.coeffs[k];
        let lab = |j: &str| format!("packet:{}:{}:{j}", p.role, order_label(k));
        Cx {
            re: R::known(c[0].as_ref().unwrap().value.clone(), c[2].as_ref().map(|n| n.value.clone()), &lab("err_re")),
            im: R::known(c[1].as_ref().unwrap().value.clone(), c[3].as_ref().map(|n| n.value.clone()), &lab("err_im")),
        }
    })
}

fn zero_ser() -> Ser {
    std::array::from_fn(|_| Cx::zero())
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Closure {
    Within,
    Outside,
    UncertaintyUnavailable,
    Unavailable,
}
impl Closure {
    pub fn as_str(&self) -> &'static str {
        match self {
            Closure::Within => "within_stated_uncertainty",
            Closure::Outside => "outside_stated_uncertainty",
            Closure::UncertaintyUnavailable => "uncertainty_unavailable",
            Closure::Unavailable => "unavailable",
        }
    }
}
pub fn closure(r: &R) -> Closure {
    match (&r.v, &r.e) {
        (None, _) => Closure::Unavailable,
        (Some(_), None) => Closure::UncertaintyUnavailable,
        (Some(v), Some(e)) => {
            if le_abs(v, e) {
                Closure::Within
            } else {
                Closure::Outside
            }
        }
    }
}

/// Typed finalizer result.
#[derive(Clone, Debug)]
pub struct Finalized {
    pub event_sha256: String,
    /// "complete_diagnostic" (every output available) or "partial_diagnostic"; never validated
    pub status: &'static str,
    /// 2<B|M2_bare>: all 8 roles, the 7 pure-n_l roles, and the n_l n_h role (mixed8)
    pub bare: Ser,
    pub bare_l: Ser,
    pub bare_h: Ser,
    /// R = bare + UV_l + UV_lh
    pub renormalized: Ser,
    /// H = R - BN
    pub h: Ser,
    /// signed bare-pole residuals bare - T_total, bare_l - T_l, bare_h - T_l_n_h (eps^-4..-1)
    pub residual: [Cx; 4],
    pub residual_l: [Cx; 4],
    pub residual_h: [Cx; 4],
    /// H[k] - residual[k] (k < 0): exact difference of the two routes (0 when the lower relations are exact)
    pub route_difference: [Cx; 4],
    pub dv_bare: [R; 5],
    pub dv_ren: [R; 5],
    /// Re H[eps^0] + hard_cross
    pub hard: R,
    pub born_unaveraged: R,
    pub born_scale: Q,
    pub structural: Vec<StructuralZero>,
    pub closure: Vec<(usize, usize, Closure)>,
    pub withhold: Vec<String>,
    pub json: Value,
}

fn part<'a>(c: &'a Cx, p: usize) -> &'a R {
    if p == 0 { &c.re } else { &c.im }
}

/// Combine role packets (all eight, already strictly checked by qqlive-core) with a parsed lower record.
/// UNCHECKED low-level step, crate-internal on purpose: it presupposes typed inputs already checked by the
/// documented entry points (`finalize_fresh`, `finalize_groups_fresh`, `finalize_untrusted_offline`) and sets no
/// lower source label.
pub(crate) fn combine(event_sha256: &str, event_line: &str, packets: &[RolePacket], lower: &Lower, core_report: Value) -> Result<Finalized, String> {
    if lower.event_sha256 != event_sha256 {
        return Err("finalize: lower bound to another event".into());
    }
    let mut roles: Vec<&str> = packets.iter().map(|p| p.role.as_str()).collect();
    roles.sort();
    let mut want: Vec<&str> = qqlive_core::contract::contract().roster.keys().map(|s| s.as_str()).collect();
    want.sort();
    if roles != want {
        return Err(format!("finalize: role set {roles:?} is not the contract roster"));
    }
    let mut bare_l = zero_ser();
    let mut bare_h = zero_ser();
    let mut n_h_seen = 0;
    for p in packets {
        if p.event_sha256 != event_sha256 {
            return Err(format!("finalize: packet {} bound to another event", p.role));
        }
        let s = packet_series(p);
        if p.role == N_H_ROLE {
            bare_h = ser_add(&bare_h, &s);
            n_h_seen += 1;
        } else {
            bare_l = ser_add(&bare_l, &s);
        }
    }
    if n_h_seen != 1 {
        return Err("finalize: exactly one n_l n_h (mixed8) packet required".into());
    }
    let bare = ser_add(&bare_l, &bare_h);
    // UV: each piece exactly once
    let renormalized = ser_add(&ser_add(&bare, &lower.uv_l), &lower.uv_lh);
    let h = ser_sub(&renormalized, &lower.bn);
    let residual: [Cx; 4] = std::array::from_fn(|k| bare[k].sub(&lower.t_total[k]));
    let residual_l: [Cx; 4] = std::array::from_fn(|k| bare_l[k].sub(&lower.t_l[k]));
    let residual_h: [Cx; 4] = std::array::from_fn(|k| bare_h[k].sub(&lower.t_lh[k]));
    let route_difference: [Cx; 4] = std::array::from_fn(|k| h[k].sub(&residual[k]));
    let dv_bare: [R; 5] = std::array::from_fn(|k| bare[k].re.add(&lower.sq_bare[k]));
    let dv_ren: [R; 5] = std::array::from_fn(|k| renormalized[k].re.add(&lower.sq_ren[k]));
    let hard = h[4].re.add(&lower.cross);
    // Born: |M0|^2 unaveraged = 2<B|B>/2
    let born_unaveraged = lower.bb.re.scale(&qn(1, 2));
    let born_averaged = lower.bb.re.scale(&qn(1, 72));
    let a = loop_factor_q();
    let born_scale = &(&(born_unaveraged.v.clone().unwrap()) * &a) * &a;

    // diagnostics
    let mut structural = mixed8_structural("packet:mixed8 bare", &bare_h, None);
    structural.extend(mixed8_structural("lower:T_l_n_h", &lower.t_lh, None));
    let mut closure_v = Vec::new();
    for k in 0..4 {
        for p in 0..2 {
            closure_v.push((k, p, closure(part(&residual[k], p))));
        }
    }
    let outputs_all = renormalized.iter().all(|c| c.avail())
        && h.iter().all(|c| c.avail())
        && residual.iter().all(|c| c.avail())
        && dv_bare.iter().all(|c| c.avail())
        && dv_ren.iter().all(|c| c.avail())
        && hard.avail();
    let status = if outputs_all { "complete_diagnostic" } else { "partial_diagnostic" };
    let mut withhold = vec!["finalizer: combination only; it validates nothing (no independent check of any input)".to_string()];
    withhold.push(format!("lower status claim: {} (not adopted as validation)", lower.status_claim));
    if !lower.issues.is_empty() {
        withhold.push(format!("lower issues reported: {} (verbatim in inputs.lower_issues; not interpreted)", lower.issues.len()));
    }
    for p in packets {
        if p.status == Status::Diagnostic || !p.held.is_empty() {
            withhold.push(format!("packet {} held: {:?}", p.role, p.held));
        }
        if !p.issues.is_empty() {
            withhold.push(format!("packet {} issues (verbatim, not interpreted): {:?}", p.role, p.issues));
        }
    }
    for s in &structural {
        if s.withhold() {
            withhold.push(format!("structural zero {}: {}", s.label, s.verdict.as_str()));
        }
    }
    for (k, p, c) in &closure_v {
        if *c != Closure::Within {
            withhold.push(format!("bare pole {} {}: {}", order_label(*k), if *p == 0 { "Re" } else { "Im" }, c.as_str()));
        }
    }
    if !outputs_all {
        withhold.push("partial: some outputs are unavailable (null) because inputs are unavailable; never zero-filled".into());
    }

    let ratio = |r: &R| r.v.as_ref().map(|v| short(&(&v.abs() / &born_scale)));
    let poles_json: Vec<Value> = (0..4)
        .map(|k| {
            json!({"order": order_label(k),
                "bare": bare[k].to_json(), "T_total_lower": lower.t_total[k].to_json(),
                "residual_signed": residual[k].to_json(),
                "closure": {"re": closure(&residual[k].re).as_str(), "im": closure(&residual[k].im).as_str()},
                "abs_residual_over_B_a2": {"re": ratio(&residual[k].re), "im": ratio(&residual[k].im)},
                "monomial_n_l": {"bare": bare_l[k].to_json(), "T_l_lower": lower.t_l[k].to_json(), "residual_signed": residual_l[k].to_json(),
                    "abs_residual_over_B_a2": {"re": ratio(&residual_l[k].re), "im": ratio(&residual_l[k].im)}},
                "monomial_n_l_n_h": {"bare_mixed8": bare_h[k].to_json(), "T_l_n_h_lower": lower.t_lh[k].to_json(), "residual_signed": residual_h[k].to_json(),
                    "abs_residual_over_B_a2": {"re": ratio(&residual_h[k].re), "im": ratio(&residual_h[k].im)}},
                "H_pole": h[k].to_json(), "H_minus_residual_route_difference": route_difference[k].to_json()})
        })
        .collect();
    let rjson = |s: &[R; 5]| Value::Array(s.iter().map(|x| x.to_json()).collect());
    let json = json!({
        "schema": SCHEMA,
        "event_sha256": event_sha256,
        "event_line": event_line.trim_end_matches('\n'),
        "status": status,
        "validation": "none: complete_diagnostic means every output is available, not that anything is validated",
        "withhold_validation": withhold,
        "normalisation_and_scale": NORMALISATION,
        "arithmetic": "exact rationals of the input decimal strings (additions, subtractions, halving only); errors linear sums of stated errors, Re and Im separate; unavailable inputs give null values or null errors with the missing input labels, never zero; decimal values 34 significant digits, errors rounded upward to 4 digits including the rendering residual",
        "inputs": {"core": core_report, "lower_sha256": lower.sha256, "lower_status_claim": lower.status_claim, "lower_method_variant": lower.method_variant,
            "lower_issues": lower.issues, "lower_fully_populated": lower.fully_populated(), "lower_availability": lower.availability(),
            "lower_consistency_checks": lower.checks.len(), "lower_transport_verified_digits": lower.transport_verified_digits,
            "packets": packets.iter().map(|p| json!({"role": p.role, "packet_sha256": p.sha256, "n_ids": p.ids.len(),
                "status_claim": if p.status == Status::Validated {"validated"} else {"diagnostic"}, "status_claim_note": "payload claim, not adopted",
                "method": p.method, "issues": p.issues, "held": p.held, "notes": p.notes})).collect::<Vec<_>>()},
        "born": {"2<B|B>": lower.bb.to_json(), "|M0|^2_unaveraged": born_unaveraged.to_json(), "|M0|^2_averaged_1/36_informative": born_averaged.to_json(),
            "2<B|D B>": lower.bdb.to_json(), "B_a2_scale_(B=|M0|^2_unaveraged,a=1/(16pi^2))": short(&born_scale), "loop_factor_lower": short(&lower.loop_factor)},
        "two_loop_bare_2<B|M2>": {"total": ser_json(&bare), "n_l_pure_7_roles": ser_json(&bare_l), "n_l_n_h_mixed8": ser_json(&bare_h)},
        "uv_addition": {"n_l": ser_json(&lower.uv_l), "n_l_n_h": ser_json(&lower.uv_lh), "counted": "each exactly once"},
        "two_loop_uv_renormalized_2<B|M2_ren>": ser_json(&renormalized),
        "becher_neubert_subtraction": ser_json(&lower.bn),
        "H2_ren_minus_BN": ser_json(&h),
        "poles": poles_json,
        "laurent_double_virtual": {"definition": "DV_bare[k] = Re 2<B|M2_bare>[k] + square_bare[k]; DV_ren[k] = Re 2<B|M2_ren>[k] + square_uv_renormalized[k]; n_l^1 one-loop squares from the lower",
            "bare": rjson(&dv_bare), "uv_renormalized": rjson(&dv_ren), "square_bare": rjson(&lower.sq_bare), "square_uv_renormalized": rjson(&lower.sq_ren)},
        "hard_finite_becher_neubert": {"definition": "Re H[eps^0] + hard_cross (cross term counted exactly once)", "value": hard.to_json(),
            "Re_H_eps0": h[4].re.to_json(), "hard_cross": lower.cross.to_json()},
        "structural_zero_checks": structural.iter().map(|s| s.to_json()).collect::<Vec<_>>(),
    });
    Ok(Finalized {
        event_sha256: event_sha256.into(),
        status,
        bare,
        bare_l,
        bare_h,
        renormalized,
        h,
        residual,
        residual_l,
        residual_h,
        route_difference,
        dv_bare,
        dv_ren,
        hard,
        born_unaveraged,
        born_scale,
        structural,
        closure: closure_v,
        withhold,
        json,
    })
}
