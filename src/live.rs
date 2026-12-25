//! `full_virtual` at any event, without an anchor and without stored integrals: the crate `oneloop_live`.
//! With `digits` in the request also the square of the one-loop amplitude and the n_l^2 double virtual.
use crate::families::Channel;
use oneloop_live::api::{self, OneLoop, Request, Setting};
use serde_json::Value;

/// The highest order in epsilon that this route computes.
pub const LAST_EPSILON_POWER: i32 = 1;

/// One event with amplitudes and errors as numbers, or the reason why there are none.
#[allow(clippy::too_many_arguments)]
pub fn one_loop(
    channel: Channel,
    momenta: &[[f64; 4]; 5],
    top_mass: f64,
    higgs_mass: f64,
    mu_squared: f64,
    n_light: u32,
    last_epsilon_power: i32,
) -> Result<(Request, OneLoop), String> {
    let request = Request {
        channel: match channel {
            Channel::Gg => oneloop_live::kinematics::Channel::Gg,
            Channel::Qqbar => oneloop_live::kinematics::Channel::Qqbar,
        },
        momenta: *momenta,
        top_mass,
        higgs_mass,
        mu_squared,
        last_order: last_epsilon_power,
        setting: Setting::Normal,
        n_light: i64::from(n_light),
        relations: true,
        fault: Default::default(),
    };
    let result = api::evaluate(&request).map_err(|e| e.to_string())?;
    Ok((request, result))
}

/// One event as the JSON object described in `oneloop_live/README.md`, or the reason why there is no number.
/// The momenta are used as given: beams incoming, then top, antitop and Higgs outgoing.
pub fn full_virtual(
    channel: Channel,
    momenta: &[[f64; 4]; 5],
    top_mass: f64,
    higgs_mass: f64,
    mu_squared: f64,
    n_light: u32,
    last_epsilon_power: i32,
) -> Result<Value, String> {
    if !(0..=LAST_EPSILON_POWER).contains(&last_epsilon_power) {
        return Err(format!(
            "full_virtual without an anchor computes last_epsilon_power 0 or 1, not {last_epsilon_power}"
        ));
    }
    let start = std::time::Instant::now();
    let (request, result) = one_loop(
        channel,
        momenta,
        top_mass,
        higgs_mass,
        mu_squared,
        n_light,
        last_epsilon_power,
    )?;
    let mut text = String::new();
    oneloop_live::output::event(&request, &result, false, start.elapsed().as_secs_f64())
        .write(&mut text);
    serde_json::from_str(&text).map_err(|e| e.to_string())
}

/// Exit code of the program when an event was evaluated but does not have the digits asked for.
pub const DIGITS_NOT_REACHED: u8 = oneloop_live::ask::NOT_REACHED as u8;

/// All contributions of a request, with digits or without.
pub const CONTRIBUTIONS: [&str; 8] = [
    "full_virtual",
    "one_loop_squared",
    "light_squared_double_virtual",
    "full_gluon_poles",
    "two_loop_light_poles",
    "born_and_poles",
    "light_quark",
    "two_loop_light_finite",
];

/// Whether a request is for `with_digits`: it asks for digits, or for a contribution that exists only there.
pub fn wants_digits(request: &str) -> bool {
    oneloop_live::ask::is_mine(request) || quark_nl1::ask::is_mine(request)
}

/// The contribution `two_loop_light_finite`, with or without digits; the answer as in `with_digits`.
fn two_loop_light_finite(request: &str) -> Result<(String, bool), String> {
    use quark_nl1::{api::Refusal, ask};
    let mut refused = None;
    let (objects, code) = ask::run(request, None, |i, answer| match answer {
        Ok(_) | Err(Refusal::NotReached { .. }) => {}
        Err(e) => {
            refused.get_or_insert(format!("point {}: {e}", i + 1));
        }
    })?;
    if let Some(reason) = refused {
        return Err(reason);
    }
    let mut text = String::new();
    oneloop_live::json::Json::List(objects).write(&mut text);
    Ok((text, code != ask::NOT_REACHED))
}

/// Answers a JSON request with `digits`: a JSON array with one object per event, and whether all digits asked for were
/// reached. An event without a reliable answer stops the batch with the reason.
pub fn with_digits(request: &str) -> Result<(String, bool), String> {
    use oneloop_live::{ask, json::Json};
    if quark_nl1::ask::is_mine(request) {
        return two_loop_light_finite(request);
    }
    let parsed = Json::parse(request)?;
    let contribution = parsed.get("contribution").and_then(Json::text);
    if !contribution.is_some_and(|c| CONTRIBUTIONS.contains(&c)) {
        return Err(format!("digits needs a contribution, one of {}", CONTRIBUTIONS.join(", ")));
    }
    let mut refused = None;
    let (objects, code) = ask::run(request, None, false, |i, _, answer| {
        if let (Err(e), None) = (answer, &refused) {
            refused = Some(format!("point {}: {e}", i + 1));
        }
    })?;
    if let Some(reason) = refused {
        return Err(reason);
    }
    let mut text = String::new();
    Json::List(objects).write(&mut text);
    Ok((text, code != ask::NOT_REACHED))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;

    #[test]
    fn the_list_of_contributions_is_complete() {
        let mut known: BTreeSet<&str> =
            oneloop_live::digits::Contribution::ALL.iter().map(|c| c.name()).collect();
        known.insert(quark_nl1::ask::CONTRIBUTION);
        assert_eq!(known, CONTRIBUTIONS.into_iter().collect());
        let e = with_digits(r#"{"digits":10,"contribution":"other"}"#).unwrap_err();
        assert!(CONTRIBUTIONS.iter().all(|c| e.contains(c)), "{e}");
    }
}
