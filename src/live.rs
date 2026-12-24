//! `full_virtual` at any event, without an anchor and without stored integrals: the crate `oneloop_live`.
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
