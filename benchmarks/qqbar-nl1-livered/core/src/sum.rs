//! Complete-input group summation. All decimal strings are converted to EXACT rationals and summed exactly
//! (no binary rounding anywhere; strictly stronger than compensated f64 summation). Uncertainties are added
//! linearly (rigorous triangle bound); the final decimal rendering residual is added to the reported error,
//! which is rendered upward. Missing roles, duplicate roles, ID overlap, wrong event hash, unphysical event,
//! failing exact chart/realization identities and malformed packets are refused (Err). A null uncertainty in
//! any input makes that output uncertainty null and the result diagnostic: missing terms are never zero.
//! The result status is a classification of PAYLOAD CLAIMS only; provenance is always reported untrusted.
//! `complete_validated_by_payload_claims` (kept for compatibility) means only that every packet CLAIMS
//! `validated` with all uncertainties present and nothing held; nothing is checked or authenticated. The group
//! entry (`groups`) reports the same situation as `complete_unauthenticated`.
use crate::contract::*;
use crate::packet::*;
use crate::event::Nl1Event;
use crate::realize::Realization;
use crate::util::*;
use numerica::domains::rational::Rational;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};

pub const SCHEMA: &str = "qqlive-core-sum-v1";
pub const VALUE_SIG: usize = 34;
pub const ERR_SIG: usize = 4;

#[derive(Debug)]
pub struct SumResult {
    pub json: Value,
    pub validated_claims: bool,
}

/// typed exact sum (crate-internal): [eps][0=Re,1=Im] values and linear error sums (None = unavailable)
pub(crate) struct ExactSum {
    pub json: Value,
    pub validated_claims: bool,
    pub values: [[Rational; 2]; 5],
    pub errors: [[Option<Rational>; 2]; 5],
}

pub fn sum_packets(event_line: &str, packets: &[&str]) -> Result<SumResult, String> {
    let ev = crate::event::parse_line(event_line)?;
    // full exact realization (chart identities, orientation, certified rounding) must pass before summing
    let real = crate::realize::realize(&ev)?;
    let r = sum_checked(&ev, &real, packets)?;
    Ok(SumResult { json: r.json, validated_claims: r.validated_claims })
}

/// summation over an already parsed and realized event (same checks and output as `sum_packets`)
pub(crate) fn sum_checked(ev: &Nl1Event, real: &Realization, packets: &[&str]) -> Result<ExactSum, String> {
    let c = contract();
    let mut by_role: BTreeMap<String, RolePacket> = BTreeMap::new();
    let mut seen_ids: BTreeSet<String> = BTreeSet::new();
    let mut seen_sha: BTreeSet<String> = BTreeSet::new();
    for (i, t) in packets.iter().enumerate() {
        let p = parse_for_event(t, &ev.sha256).map_err(|e| format!("input #{i}: {e}"))?;
        if !seen_sha.insert(p.sha256.clone()) {
            return Err(format!("input #{i}: duplicate packet bytes"));
        }
        if by_role.contains_key(&p.role) {
            return Err(format!("input #{i}: overlap: role {} supplied twice", p.role));
        }
        for id in &p.ids {
            if !seen_ids.insert(id.clone()) {
                return Err(format!("input #{i}: overlap: ID {id} supplied twice"));
            }
        }
        by_role.insert(p.role.clone(), p);
    }
    let missing: Vec<&String> = c.roster.keys().filter(|r| !by_role.contains_key(*r)).collect();
    if !missing.is_empty() {
        return Err(format!("incomplete: missing roles {missing:?} (missing terms are never zero)"));
    }
    if seen_ids.len() != N_IDS {
        return Err("incomplete: ID union != 87".into());
    }
    // exact sums
    let mut coeffs = Vec::new();
    let mut exact = Vec::new();
    let mut any_null = false;
    let mut values: [[Rational; 2]; 5] = Default::default();
    let mut errors: [[Option<Rational>; 2]; 5] = Default::default();
    for k in 0..5 {
        let mut row: Vec<Value> = Vec::new();
        let mut erow: Vec<Value> = Vec::new();
        for part in 0..2 {
            let mut v = rz();
            let mut e = Some(rz());
            for p in by_role.values() {
                v = &v + &p.coeffs[k][part].as_ref().unwrap().value;
                e = match (&e, &p.coeffs[k][part + 2]) {
                    (Some(a), Some(b)) => Some(a + &b.value),
                    _ => None,
                };
            }
            let (vs, vr) = render_decimal(&v, VALUE_SIG, 0);
            let resid = (&v - &vr).abs();
            row.push(Value::String(vs));
            erow.push(json!({"value": rstr(&v), "err_linear": e.as_ref().map(rstr)}));
            values[k][part] = v.clone();
            errors[k][part] = e.clone();
            match e {
                Some(e) => {
                    let (es, _) = render_decimal(&(&e + &resid), ERR_SIG, 1);
                    row.push(Value::String(es)); // placeholder order fixed below
                }
                None => {
                    any_null = true;
                    row.push(Value::Null);
                }
            }
        }
        // reorder [Re, errRe, Im, errIm] -> [Re, Im, errRe, errIm]
        let r = vec![row[0].clone(), row[2].clone(), row[1].clone(), row[3].clone()];
        coeffs.push(Value::Array(r));
        exact.push(Value::Array(erow));
    }
    let all_validated = by_role.values().all(|p| p.status == Status::Validated && p.held.is_empty());
    let validated_claims = all_validated && !any_null;
    let mut held = Vec::new();
    for p in by_role.values() {
        for h in &p.held {
            held.push(format!("{}:{}", p.role, h));
        }
    }
    let roles: serde_json::Map<String, Value> = by_role
        .values()
        .map(|p| {
            (p.role.clone(), json!({"packet_sha256": p.sha256, "status_claim": if p.status == Status::Validated {"validated"} else {"diagnostic"},
                "method": p.method, "issues": p.issues, "held": p.held, "notes": p.notes, "n_ids": p.ids.len()}))
        })
        .collect();
    let json = json!({
        "schema": SCHEMA,
        "event_sha256": ev.sha256,
        "event_line": ev.line.trim_end_matches('\n'),
        "contract_sha256": CONTRACT_SHA256,
        "complete": true,
        "status": if validated_claims { "complete_validated_by_payload_claims" } else { "complete_diagnostic" },
        "provenance": "UNTRUSTED: packet statuses, methods and numbers are payload claims; this tool authenticates nothing",
        "validation": "none: the status only classifies payload claims; complete_validated_by_payload_claims is not a validation",
        "held": held,
        "roles": roles,
        "n_ids": seen_ids.len(),
        "summation": "exact rational sum of decimal strings; errors linear sum + rendering residual, rendered upward",
        "coeffs_eps_m4_to_0": coeffs,
        "exact_eps_m4_to_0": exact,
        "event_realization_checks": {"orientation_certified": real.det_sign_rounded == ev.orientation, "exact_identities": real.identities},
    });
    Ok(ExactSum { json, validated_claims, values, errors })
}
