use pp_tth::amplitude::C64;
use pp_tth::calculator::{
    ComplexWaypoint, FULL_VIRTUAL_N_LIGHT, FullVirtualCalculator, FullVirtualEvaluation,
    FullVirtualOptions, FullVirtualSource, LightQuarkCalculator,
};
use pp_tth::contraction::PointReductionTable;
use pp_tth::families::Channel;
use pp_tth::kinematics::PhaseSpacePoint;
use pp_tth::master_bank::BankPoint;
use pp_tth::renormalization::born_and_poles;
use pp_tth::two_loop_ir::full_gluon::{
    SuppliedGluonHard, full_gluon_poles_at_event, full_gluon_poles_from_virtual,
};
use pp_tth::two_loop_ir::{light_poles_for_flavours, light_poles_from_full};
use serde::de::{Deserializer, Error, MapAccess, SeqAccess, Visitor};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::io::{self, BufWriter, Read, Write};
use std::path::PathBuf;

#[derive(Deserialize, Default)]
#[serde(rename_all = "snake_case")]
enum Contribution {
    #[default]
    LightQuark,
    BornAndPoles,
    FullVirtual,
    TwoLoopLightPoles,
    FullGluonPoles,
}

fn quark_channel() -> Channel {
    Channel::Qqbar
}

type Momenta = [[f64; 4]; 5];

#[derive(Deserialize)]
#[serde(untagged)]
enum InputPoint {
    Plain(Momenta),
    WithOptions(FullPoint),
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct FullPoint {
    momenta: Momenta,
    causal_height: Option<f64>,
    #[serde(default)]
    waypoints: Vec<ComplexWaypoint>,
    reduction_table: Option<PathBuf>,
    warm_digits: Option<u32>,
    one_loop_hard: Option<SuppliedGluonHard>,
    cdr_hard_epsilon_one: Option<C64>,
}

struct Event {
    momenta: Momenta,
    point: PhaseSpacePoint,
    causal_height: Option<f64>,
    waypoints: Vec<ComplexWaypoint>,
    reduction_table: Option<PathBuf>,
    warm_digits: Option<u32>,
    one_loop_hard: Option<SuppliedGluonHard>,
    cdr_hard_epsilon_one: Option<C64>,
}

#[derive(Deserialize)]
struct Request {
    #[serde(default = "quark_channel")]
    channel: Channel,
    #[serde(default)]
    contribution: Contribution,
    top_mass: f64,
    higgs_mass: f64,
    mu_squared: f64,
    n_light: u32,
    boundary_cache: Option<PathBuf>,
    points: Vec<InputPoint>,
    anchor: Option<Momenta>,
    anchor_reduction_table: Option<PathBuf>,
    published_boundary: Option<PathBuf>,
    last_epsilon_power: Option<i32>,
    source_digits: Option<u32>,
    warm_digits: Option<u32>,
    #[serde(flatten)]
    extra: BTreeMap<String, serde_json::Value>,
    #[serde(default)]
    native_cdr: bool,
    #[serde(default)]
    tree_poles_only: bool,
}

/// Printed whenever the older route is chosen.
const ANCHOR_ROUTE: &str = "note: with an anchor, full_virtual moves scalar integrals that are stored or must first be solved at the anchor. \
This route cannot compute a new event by itself. Leave out the anchor to compute any event directly.";

/// Any JSON value, read only to refuse a name that stands twice in one object. `Request` itself keeps the last value of a
/// name that it does not know, without a word: `digits` is one of them, because it belongs to the other route.
struct NoNameTwice;

impl<'de> Deserialize<'de> for NoNameTwice {
    fn deserialize<D: Deserializer<'de>>(json: D) -> Result<Self, D::Error> {
        json.deserialize_any(NoNameTwice)
    }
}

impl<'de> Visitor<'de> for NoNameTwice {
    type Value = Self;
    fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str("JSON")
    }
    fn visit_unit<E>(self) -> Result<Self, E> {
        Ok(self)
    }
    fn visit_bool<E>(self, _: bool) -> Result<Self, E> {
        Ok(self)
    }
    fn visit_i64<E>(self, _: i64) -> Result<Self, E> {
        Ok(self)
    }
    fn visit_u64<E>(self, _: u64) -> Result<Self, E> {
        Ok(self)
    }
    fn visit_f64<E>(self, _: f64) -> Result<Self, E> {
        Ok(self)
    }
    fn visit_str<E>(self, _: &str) -> Result<Self, E> {
        Ok(self)
    }
    fn visit_seq<A: SeqAccess<'de>>(self, mut list: A) -> Result<Self, A::Error> {
        while list.next_element::<Self>()?.is_some() {}
        Ok(self)
    }
    fn visit_map<A: MapAccess<'de>>(self, mut entries: A) -> Result<Self, A::Error> {
        let mut names = BTreeSet::new();
        while let Some((name, Self)) = entries.next_entry::<String, Self>()? {
            if let Some(name) = names.replace(name) {
                return Err(A::Error::custom(format!("second entry {name}")));
            }
        }
        Ok(self)
    }
}

/// The reason why a text is not a request: the position in the text, or the entry that is wrong.
fn what_is_wrong(bytes: &[u8], first: &serde_json::Error) -> String {
    use serde_json::{Value, from_value, json};
    let text = match std::str::from_utf8(bytes) {
        Ok(text) => text,
        Err(e) => return format!("invalid input JSON: not UTF-8 text after byte {}", e.valid_up_to()),
    };
    if text.trim().is_empty() {
        return "invalid input JSON: the input is empty, a JSON object is expected".into();
    }
    let value: Value = match serde_json::from_str(text) {
        Ok(value) => value,
        Err(e) => return format!("invalid input JSON: {e}"),
    };
    let Value::Object(entries) = value else {
        return "invalid input JSON: the input must be a JSON object".into();
    };
    // An entry given twice, for example.
    if let Err(e) = oneloop_live::json::Json::parse(text) {
        return format!("invalid input JSON: {e}");
    }
    let known = pp_tth::live::CONTRIBUTIONS;
    if let Some(c) = entries.get("contribution") {
        if !c.as_str().is_some_and(|c| known.contains(&c)) {
            return format!("invalid input JSON: contribution must be one of {}", known.join(", "));
        }
    }
    if let Some(points) = entries.get("points") {
        let Some(points) = points.as_array() else {
            return "invalid input JSON: points must be a list".into();
        };
        for (i, p) in points.iter().enumerate() {
            let e = if p.is_object() {
                from_value::<FullPoint>(p.clone()).err().map(|e| e.to_string())
            } else {
                from_value::<Momenta>(p.clone()).err().map(|e| {
                    format!("five momenta [E, px, py, pz] as JSON numbers expected; event lines and numbers as strings need digits ({e})")
                })
            };
            if let Some(e) = e {
                return format!("invalid input JSON: point {}: {e}", i + 1);
            }
        }
    }
    // Each entry alone in a request that is good otherwise.
    for (name, x) in &entries {
        let mut one = json!({"top_mass": 1.0, "higgs_mass": 1.0, "mu_squared": 1.0, "n_light": 1, "points": []});
        one[name] = x.clone();
        if let Err(e) = from_value::<Request>(one) {
            let hint = if x.is_string() && ["top_mass", "higgs_mass", "mu_squared"].contains(&name.as_str()) {
                "; numbers as strings need digits"
            } else {
                ""
            };
            return format!("invalid input JSON: {name}: {e}{hint}");
        }
    }
    format!("invalid input JSON: {first}")
}

/// A request for the routes without digits.
fn read_request(bytes: &[u8]) -> Result<Request, String> {
    let wrong = |e: serde_json::Error| what_is_wrong(bytes, &e);
    serde_json::from_slice::<NoNameTwice>(bytes).map_err(|e| match what_is_wrong(bytes, &e) {
        // The reader that knows the place can stop earlier, at another entry.
        reason if e.is_data() && !reason.contains(": second entry ") => format!("invalid input JSON: {e}"),
        reason => reason,
    })?;
    let request: Request = serde_json::from_slice(bytes).map_err(wrong)?;
    // Digits are asked for, but the reader of the route with digits did not understand the text.
    if request.extra.get("digits").is_some_and(|digits| !digits.is_null()) {
        let reason = oneloop_live::json::Json::parse(&String::from_utf8_lossy(bytes)).err().unwrap_or_default();
        return Err(format!("invalid input JSON: a request with digits cannot contain this entry, leave it out: {reason}"));
    }
    Ok(request)
}

/// Returns the exit code.
fn run() -> Result<u8, String> {
    let mut bytes = Vec::new();
    io::stdin()
        .lock()
        .read_to_end(&mut bytes)
        .map_err(|e| format!("invalid input JSON: {e}"))?;
    if let Some(text) = std::str::from_utf8(&bytes)
        .ok()
        .filter(|t| pp_tth::live::wants_digits(t))
    {
        let (answer, reached) = pp_tth::live::with_digits(text)?;
        writeln!(io::stdout().lock(), "{answer}").map_err(|e| e.to_string())?;
        if reached {
            return Ok(0);
        }
        eprintln!("the digits asked for were not reached, see status and digits.limited_by");
        return Ok(pp_tth::live::DIGITS_NOT_REACHED);
    }
    evaluate_request(read_request(&bytes)?).map(|()| 0)
}

fn evaluate_request(request: Request) -> Result<(), String> {
    let mu_squared = request.mu_squared;
    if !(mu_squared.is_finite() && mu_squared > 0.) {
        return Err("μ² must be finite and positive".into());
    }
    let all_gluon = matches!(request.contribution, Contribution::FullGluonPoles);
    let two_loop = matches!(request.contribution, Contribution::TwoLoopLightPoles) || all_gluon;
    if all_gluon && (request.channel != Channel::Gg || request.n_light != 5) {
        return Err(
            "full_gluon_poles requires channel gg and n_light = 5 with one decoupled massive top"
                .into(),
        );
    }
    let native_gluon_hard = two_loop && request.channel == Channel::Gg && request.anchor.is_some();
    if request.native_cdr
        && !(all_gluon && native_gluon_hard && request.last_epsilon_power.unwrap_or(1) >= 1)
    {
        return Err(
            "native_cdr requires full_gluon_poles with a gg anchor and one-loop order at least +1"
                .into(),
        );
    }
    if request.tree_poles_only && (!all_gluon || request.anchor.is_some()) {
        return Err("tree_poles_only belongs to full_gluon_poles without an anchor".into());
    }
    let full = matches!(request.contribution, Contribution::FullVirtual) || native_gluon_hard;
    let point = |p| PhaseSpacePoint::new(p, request.top_mass, request.higgs_mass);
    let points = request
        .points
        .into_iter()
        .enumerate()
        .map(|(i, input)| {
            let (momenta, waypoints, reduction_table, warm_digits, causal_height, one_loop_hard, cdr_hard_epsilon_one) = match input {
                InputPoint::Plain(momenta) => (momenta, Vec::new(), None, None, None, None, None),
                InputPoint::WithOptions(event) if full || all_gluon => {
                    if event.one_loop_hard.is_some() && (!all_gluon || full) {
                        return Err("a per-point one_loop_hard is supported by full_gluon_poles without a native anchor".into());
                    }
                    if event.cdr_hard_epsilon_one.is_some() && request.native_cdr {
                        return Err("select one CDR input: native_cdr or a supplied cdr_hard_epsilon_one".into());
                    }
                    if event.cdr_hard_epsilon_one.is_some() && !all_gluon {
                        return Err("a per-point cdr_hard_epsilon_one is supported by full_gluon_poles".into());
                    }
                    if !full && (!event.waypoints.is_empty() || event.reduction_table.is_some() || event.warm_digits.is_some() || event.causal_height.is_some()) {
                        return Err("per-point transport options require a native one-loop anchor".into());
                    }
                    (
                    event.momenta,
                    event.waypoints,
                    event.reduction_table,
                    event.warm_digits,
                    event.causal_height,
                    event.one_loop_hard,
                    event.cdr_hard_epsilon_one,
                )},
                InputPoint::WithOptions(_) => {
                    return Err("per-point options require contribution full_virtual".into());
                }
            };
            let point = point(momenta).map_err(|e| format!("point {}: {e}", i + 1))?;
            Ok(Event {
                momenta,
                point,
                causal_height,
                waypoints,
                reduction_table,
                warm_digits,
                one_loop_hard,
                cdr_hard_epsilon_one,
            })
        })
        .collect::<Result<Vec<_>, String>>()?;
    let n_light = request.n_light;
    if points.is_empty() && !full {
        return write_empty_batch();
    }
    if matches!(request.contribution, Contribution::BornAndPoles | Contribution::LightQuark) {
        for (name, given) in [("source_digits", request.source_digits), ("warm_digits", request.warm_digits)] {
            if given.is_some() {
                return Err(format!(
                    "{name} has no effect for born_and_poles and light_quark: leave it out, or ask for N correct digits with digits=N. full_virtual and the two-loop poles take it, with an anchor"
                ));
            }
        }
        for name in request.extra.keys().filter(|name| *name != "digits") {
            eprintln!("note: unknown field {name:?} has no effect");
        }
    }
    match request.contribution {
        Contribution::TwoLoopLightPoles | Contribution::FullGluonPoles if !native_gluon_hard => {
            if request.anchor.is_some()
                || request.anchor_reduction_table.is_some()
                || request.published_boundary.is_some()
                || request.last_epsilon_power.is_some()
                || request.source_digits.is_some()
                || request.warm_digits.is_some()
                || request.boundary_cache.is_some()
                || !request.extra.is_empty()
            {
                if let Some(name) = request.extra.keys().next() {
                    return Err(format!("unknown field {name:?} for the two-loop poles"));
                }
                return Err("two-loop poles use full-virtual preparation options only when a gg anchor is supplied".into());
            }
            if all_gluon {
                return write_batch(&points, |e| {
                    full_gluon_poles_at_event(
                        &e.point,
                        mu_squared,
                        e.one_loop_hard.as_ref(),
                        e.cdr_hard_epsilon_one,
                        request.tree_poles_only,
                    )
                });
            }
            write_batch(&points, |event| {
                light_poles_for_flavours(request.channel, &event.point, mu_squared, n_light, None)
            })
        }
        Contribution::FullVirtual
        | Contribution::TwoLoopLightPoles
        | Contribution::FullGluonPoles => {
            if let Some(key) = request.extra.keys().next() {
                return Err(format!(
                    "unknown full_virtual batch field {key:?}. The reduction_table and waypoints fields belong to a point"
                ));
            }
            if !two_loop && request.anchor.is_none() {
                let source_field = [
                    ("anchor_reduction_table", request.anchor_reduction_table.is_some()),
                    ("published_boundary", request.published_boundary.is_some()),
                    ("boundary_cache", request.boundary_cache.is_some()),
                    ("source_digits", request.source_digits.is_some()),
                    ("warm_digits", request.warm_digits.is_some()),
                ];
                if let Some((name, _)) = source_field.iter().find(|(_, given)| *given) {
                    return Err(format!(
                        "{name} belongs to the route with stored integrals and needs an anchor; full_virtual without an anchor computes every event directly"
                    ));
                }
                if let Some(i) = points.iter().position(|e| {
                    !e.waypoints.is_empty()
                        || e.reduction_table.is_some()
                        || e.warm_digits.is_some()
                        || e.causal_height.is_some()
                }) {
                    return Err(format!(
                        "point {}: waypoints, causal_height, warm_digits and reduction_table need an anchor",
                        i + 1
                    ));
                }
                return write_batch(&points, |e| {
                    pp_tth::live::full_virtual(
                        request.channel,
                        &e.momenta,
                        request.top_mass,
                        request.higgs_mass,
                        mu_squared,
                        n_light,
                        request.last_epsilon_power.unwrap_or(0),
                    )
                });
            }
            if !two_loop && n_light != FULL_VIRTUAL_N_LIGHT {
                return Err("full_virtual with an anchor requires n_light = 5".into());
            }
            let anchor = point(
                request
                    .anchor
                    .ok_or("this contribution requires an explicit anchor (five external momenta)")?,
            )
            .map_err(|e| format!("anchor: {e}"))?;
            if !two_loop {
                eprintln!("{ANCHOR_ROUTE}");
            }
            let options = FullVirtualOptions::for_source(
                request.last_epsilon_power.unwrap_or(i32::from(all_gluon)),
                request.source_digits,
                request.warm_digits,
                request.published_boundary.is_some(),
            );
            options.validate()?;
            if two_loop && options.last_epsilon_power < 0 {
                return Err(
                    "two-loop gluon pole projection needs at least the one-loop finite coefficient"
                        .into(),
                );
            }
            let source = FullVirtualSource::from_paths(
                request.boundary_cache.as_deref(),
                request.published_boundary.as_deref(),
            );
            if points.is_empty() {
                return write_empty_batch();
            }
            for (i, event) in points.iter().enumerate() {
                FullVirtualEvaluation {
                    waypoints: &event.waypoints,
                    causal_height: event.causal_height,
                    ..Default::default()
                }
                .validate_route()
                .map_err(|e| format!("point {}: {e}", i + 1))?;
                if let Some(warm_digits) = event.warm_digits {
                    FullVirtualOptions {
                        warm_digits: Some(warm_digits),
                        ..options
                    }
                    .validate()
                    .map_err(|e| format!("point {}: {e}", i + 1))?;
                }
                FullVirtualCalculator::validate_path(&anchor, &event.point, &event.waypoints)
                    .map_err(|e| format!("point {}: {e}", i + 1))?;
                if let Some(path) = &event.reduction_table {
                    let at = BankPoint::from_point(&event.point)
                        .map_err(|e| format!("point {}: {e}", i + 1))?;
                    PointReductionTable::check_file(path, &at, request.channel).map_err(|e| {
                        format!("point {} reduction table {}: {e}", i + 1, path.display())
                    })?;
                }
            }
            let anchor_table = request
                .anchor_reduction_table
                .as_deref()
                .map(PointReductionTable::open)
                .transpose()
                .map_err(|e| format!("anchor reduction table: {e}"))?;
            let calc = FullVirtualCalculator::prepare_with_source(
                request.channel,
                &anchor,
                options,
                source,
                anchor_table.as_ref(),
            )?;
            let evaluate = |event: &Event| {
                let table = event
                    .reduction_table
                    .as_deref()
                    .map(PointReductionTable::open)
                    .transpose()
                    .map_err(|e| format!("event reduction table: {e}"))?;
                calc.evaluate_with(
                    &event.point,
                    mu_squared,
                    FullVirtualEvaluation {
                        waypoints: &event.waypoints,
                        causal_height: event.causal_height,
                        reduction_table: table.as_ref(),
                        warm_digits: event.warm_digits,
                    },
                )
            };
            if all_gluon {
                write_batch(&points, |e| {
                    if request.native_cdr {
                        let table = e
                            .reduction_table
                            .as_deref()
                            .map(PointReductionTable::open)
                            .transpose()?;
                        return calc.full_gluon_poles_with_cdr(
                            &e.point,
                            mu_squared,
                            FullVirtualEvaluation {
                                waypoints: &e.waypoints,
                                causal_height: e.causal_height,
                                reduction_table: table.as_ref(),
                                warm_digits: e.warm_digits,
                            },
                        );
                    }
                    full_gluon_poles_from_virtual(&e.point, &evaluate(e)?, e.cdr_hard_epsilon_one)
                })
            } else if two_loop {
                write_batch(&points, |event| {
                    light_poles_from_full(&event.point, &evaluate(event)?, n_light)
                })
            } else {
                write_batch(&points, evaluate)
            }
        }
        Contribution::BornAndPoles => write_batch(&points, |event| {
            born_and_poles(request.channel, &event.point, mu_squared, n_light)
        }),
        Contribution::LightQuark => {
            let calc = match request.boundary_cache {
                Some(directory) => LightQuarkCalculator::with_cache(&directory)?,
                None => LightQuarkCalculator::new()?,
            };
            match request.channel {
                Channel::Qqbar => {
                    write_batch(&points, |e| calc.evaluate(&e.point, mu_squared, n_light))
                }
                Channel::Gg => {
                    write_batch(&points, |e| calc.evaluate_gg(&e.point, mu_squared, n_light))
                }
            }
        }
    }
}

fn write_empty_batch() -> Result<(), String> {
    writeln!(io::stdout().lock(), "[]").map_err(|e| e.to_string())
}

fn write_batch<T: Serialize>(
    points: &[Event],
    evaluate: impl Fn(&Event) -> Result<T, String>,
) -> Result<(), String> {
    let results = points
        .iter()
        .enumerate()
        .map(|(i, p)| evaluate(p).map_err(|e| format!("point {}: {e}", i + 1)))
        .collect::<Result<Vec<T>, String>>()?;
    let mut out = BufWriter::new(io::stdout().lock());
    serde_json::to_writer(&mut out, &results).map_err(|e| e.to_string())?;
    writeln!(out)
        .and_then(|()| out.flush())
        .map_err(|e| e.to_string())
}

fn main() -> std::process::ExitCode {
    if let Some(arg) = std::env::args_os().nth(1) {
        if arg == "data" {
            return match twoloop_data::cli::run(std::env::args().skip(2)) {
                Ok(good) => std::process::ExitCode::from(!good as u8),
                Err(error) => {
                    eprintln!("{error}");
                    std::process::ExitCode::from(2)
                }
            };
        }
        if arg == "--help" || arg == "-h" {
            println!(concat!(
                "pp_tth reads a JSON batch on stdin and writes one result per point as a JSON array.\n",
                "pp_tth data fetch|status|verify|install FILE looks after the stored data of the two-loop amplitudes; see pp_tth data --help.\n",
                "Supply top_mass, higgs_mass, mu_squared, n_light and points. Each point lists (E,px,py,pz) ",
                "for the two incoming beams, top, antitop and Higgs in GeV.\n",
                "Choose channel qqbar or gg and contribution light_quark, born_and_poles, full_virtual, two_loop_light_poles or full_gluon_poles. ",
                "For two_loop_light_poles, n_light selects the multiplicity. A gg anchor enables the native one-loop hard input for its two-loop single pole. ",
                "full_gluon_poles requires gg, n_light=5 and one massive top. It computes its one-loop input at every event and returns ",
                "all four poles in the 't Hooft-Veltman scheme; an event without a reliable one-loop answer stops the batch with a reason. ",
                "tree_poles_only=true returns only the powers -4 and -3, which need no loop. ",
                "Instead, an anchor supplies native one-loop colours (default last_epsilon_power=1), or pass per-point one_loop_hard ",
                "with kind finite_interference, colour_amplitudes or colour_bilinears, finite and optional epsilon_one rows. ",
                "For the CDR simple pole choose native_cdr=true with a native gg anchor through order +1, or supply the signed inclusive order-one cdr_hard_epsilon_one per point. ",
                "Set boundary_cache to persist scalar sources.\n",
                "full_virtual computes any event directly, without stored integrals, for n_light 0 to 5 and last_epsilon_power 0 or 1 (default 0). ",
                "An event without a reliable answer stops the batch with a reason.\n",
                "digits=N (1 to 130) asks for N correct digits of full_virtual (then also last_epsilon_power 2), one_loop_squared or ",
                "light_squared_double_virtual, both through epsilon^0. Momenta, masses and scale can then be decimal strings or fractions of ",
                "any length, and a point can be an event line NL1v1. full_gluon_poles, two_loop_light_poles, born_and_poles and light_quark know digits too, without anchor. Exit code 4: digits not reached. See oneloop_live/README.md.\n",
                "two_loop_light_finite is the finite n_l^1 part of the two-loop amplitude for qqbar, only for m_t = mu = 173.3 GeV and ",
                "m_H = 125 GeV, with or without digits=N, 1 to 64. 64 is the most that can be asked for; a request that is not reached gives no number and says how far it got; ",
                "tried up to 64 digits at one event (checked there to 50) and up to 40 at several. See quark_nl1/README.md.\n",
                "With anchor (five external momenta) full_virtual uses the older route, which needs integrals stored or solved at the anchor ",
                "and cannot compute a new event by itself; it requires n_light = 5. ",
                "It accepts last_epsilon_power (−2 to +2, default 0), source_digits (native default 12, published default 6), ",
                "warm_digits and anchor_reduction_table. Set published_boundary to an explicit ",
                "Buccioni one_loop_amflow directory to use its measured physical anchor.\n",
                "With an anchor each point can also be an object with momenta, waypoints, ",
                "causal_height, warm_digits and reduction_table. A positive causal_height requests ",
                "a certified contour. Each explicit waypoint lists five [real,imag] ",
                "pairs in absolute (s12,t13,t14,t23,t24)/mt²."
            ));
            return std::process::ExitCode::SUCCESS;
        }
        eprintln!("unrecognized argument {arg:?}; use --help");
        return std::process::ExitCode::FAILURE;
    }
    // Symbolica can print its startup banner on stdout. Keep the JSON stream
    // machine-readable without mutating the environment of a running process.
    if std::env::var_os("SYMBOLICA_HIDE_BANNER").is_none() {
        let status = std::env::current_exe().and_then(|exe| {
            std::process::Command::new(exe)
                .args(std::env::args_os().skip(1))
                .env("SYMBOLICA_HIDE_BANNER", "1")
                .status()
        });
        return match status {
            Ok(code) if code.success() => std::process::ExitCode::SUCCESS,
            Ok(code) if code.code() == Some(i32::from(pp_tth::live::DIGITS_NOT_REACHED)) => {
                std::process::ExitCode::from(pp_tth::live::DIGITS_NOT_REACHED)
            }
            Ok(_) => std::process::ExitCode::FAILURE,
            Err(e) => {
                eprintln!("{e}");
                std::process::ExitCode::FAILURE
            }
        };
    }
    match run() {
        Ok(code) => std::process::ExitCode::from(code),
        Err(e) => {
            eprintln!("{e}");
            std::process::ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::{Value, json};

    fn request() -> Value {
        let t = 2.0_f64.sqrt();
        let h = 3.0_f64.sqrt();
        let beam = t + 0.5 * h;
        let p = [
            [beam, 0., 0., beam],
            [beam, 0., 0., -beam],
            [t, 1., 0., 0.],
            [t, 0., 1., 0.],
            [h, -1., -1., 0.],
        ];
        json!({"contribution":"full_virtual", "channel":"gg", "top_mass":1., "higgs_mass":1.,
               "mu_squared":1., "n_light":5, "anchor":p, "points":[p]})
    }

    fn evaluate(wire: Value) -> Result<(), String> {
        evaluate_request(serde_json::from_value(wire).map_err(|e| e.to_string())?)
    }

    #[test]
    fn without_an_anchor_events_are_computed_or_refused() {
        let mut direct = request();
        direct.as_object_mut().unwrap().remove("anchor");
        for (field, value, reason) in [
            ("last_epsilon_power", json!(2), "0 or 1"),
            ("n_light", json!(6), "n_light"),
            ("source_digits", json!(12), "needs an anchor"),
        ] {
            let mut r = direct.clone();
            r[field] = value;
            assert!(evaluate(r).unwrap_err().contains(reason));
        }
        let mut r = direct.clone();
        r["points"] = json!([{"momenta":r["points"][0], "warm_digits":9}]);
        assert!(evaluate(r).unwrap_err().contains("need an anchor"));
        // All final momenta and the beams in one plane: there is no reliable number.
        let mut r = direct;
        r["points"][0] = json!([
            [6., 0., 0., 6.],
            [6., 0., 0., -6.],
            [17f64.sqrt(), 4., 0., 0.],
            [17f64.sqrt(), -4., 0., 0.],
            [12. - 2. * 17f64.sqrt(), 0., 0., 0.]
        ]);
        r["higgs_mass"] = json!(12. - 2. * 17f64.sqrt());
        assert!(evaluate(r).unwrap_err().contains("singular"));
    }

    fn born(points: &str, more: &str) -> String {
        format!(r#"{{"contribution":"born_and_poles","top_mass":1.0,"higgs_mass":1.0,"mu_squared":1.0,"n_light":5,"points":[{points}]{more}}}"#)
    }

    #[test]
    fn a_name_given_twice_is_refused_by_name() {
        for (points, more, name) in [
            ("", r#","digits":9,"digits":9"#, "digits"),
            ("", r#","digits":9,"digits":null"#, "digits"),
            ("", r#","digits":null,"digits":null"#, "digits"),
            ("", r#","digits":9,"\u0064igits":9"#, "digits"),
            ("", r#","top_mass":1.0"#, "top_mass"),
            ("", r#","x":1,"x":1"#, "x"),
            ("", r#","x":[{"a":1,"a":2}]"#, "a"),
            (r#"{"momenta":[],"momenta":[]}"#, "", "momenta"),
            (r#"{"momenta":[],"digits":9,"digits":9}"#, "", "digits"),
        ] {
            let e = read_request(born(points, more).as_bytes()).err().unwrap_or_else(|| panic!("accepted: {points}{more}"));
            assert!(e.starts_with(&format!("invalid input JSON: second entry {name} at byte ")), "{e}");
        }
        let e = read_request(born("", r#","digits":9,"x":"\ud83d\ude00","digits":null"#).as_bytes()).err().expect("accepted");
        assert!(e.starts_with("invalid input JSON: second entry digits at line 1 "), "{e}");
        // The check itself, without the types of `Request`.
        for (text, good) in [(r#"[{"a":1},{"a":1}]"#, true), (r#"[1,[{"b":{"a":1.5,"a":"x"}}]]"#, false)] {
            assert_eq!(serde_json::from_str::<NoNameTwice>(text).is_ok(), good, "{text}");
        }
        for more in ["", r#","digits":null"#, r#","x":{"a":1},"y":{"a":1}"#, r#","x":"\ud83d\ude00""#] {
            assert!(read_request(born("", more).as_bytes()).is_ok(), "{more}");
        }
    }

    /// The routes without digits do not take a request that asks for them.
    #[test]
    fn a_request_for_digits_is_not_answered_without_them() {
        for (x, reason) in [(r#""\ud83d\ude00""#.to_string(), "escape"), (format!("{}{}", "[".repeat(70), "]".repeat(70)), "too many levels")] {
            let text = born("", &format!(r#","digits":9,"x":{x}"#));
            assert!(!pp_tth::live::wants_digits(&text));
            let e = read_request(text.as_bytes()).err().expect("accepted");
            assert!(e.contains(reason), "{e}");
        }
        for contribution in ["born_and_poles", "light_quark"] {
            for name in ["source_digits", "warm_digits"] {
                let mut r = request();
                r["contribution"] = json!(contribution);
                r[name] = json!(30);
                let e = evaluate(r).unwrap_err();
                assert!(e.starts_with(name) && e.contains("digits=N"), "{e}");
            }
        }
    }

    #[test]
    fn malformed_full_virtual_batches_fail_before_solving() {
        for (field, value, reason) in [
            ("n_light", json!(4), "n_light = 5"),
            ("last_epsilon_power", json!(3), "last_epsilon_power"),
            ("warm_digits", json!(20), "warm_digits"),
            ("reduction_table", json!("table.json"), "belong to a point"),
        ] {
            let mut r = request();
            r[field] = value;
            assert!(evaluate(r).unwrap_err().contains(reason));
        }
        let mut r = request();
        r["points"] = json!([{"momenta":r["anchor"], "warm_digits":15}]);
        assert!(evaluate(r).unwrap_err().contains("point 1: digits"));
        let mut r = request();
        r["points"] = json!([{"momenta":r["anchor"], "waypoints":[[[1.,0.]]]}]);
        assert!(serde_json::from_value::<Request>(r).is_err());
    }
}
