//! The JSON request and its answer. The program of this crate, pp_tth and the Python module all use `run`.
//! Names and exit codes are those of the other contributions with `digits`; momenta become one exact event by the rule of `oneloop_live/EVENT_RULE.md`.
use crate::api::{self, Answer, Refusal};
use oneloop_live::json::Json;
use oneloop_live::point::{Number, Point};

/// Name of the contribution in a request.
pub const CONTRIBUTION: &str = "two_loop_light_finite";
/// Exit codes of a program: an event was refused; an event does not have the digits asked for.
pub const REFUSED: i32 = 3;
pub const NOT_REACHED: i32 = 4;
/// The masses and the scale of this build, in GeV and GeV^2.
const TOP: &str = "1733/10";
const HIGGS: &str = "125";
const SCALE: &str = "3003289/100";

const FIXED: &str = "this contribution knows only m_t = 173.3 GeV, m_H = 125 GeV and mu = m_t, that is mu_squared = 30032.89 GeV^2";
const MEANING: &str = "digits of numerical convergence for the event of event_line; no proof of the formulas";
const NORMALIZATION: &str = "F = I + Q, coefficient of n_l^1 (n_h = 1), finite part after minimal subtraction, 't Hooft-Veltman, mu = m_t, summed over spins and colours, GeV^-2, g_s = 1, top-Higgs vertex 1, factors 1/(16 pi^2) contained; ratio_to_tree: F / <M0|M0> in units of (alpha_s/(4 pi))^2. Complete definition: quark-nl1 define, and quark_nl1/README.md";

fn n(x: f64) -> Json { Json::Number(x) }
fn t(s: impl Into<String>) -> Json { Json::Text(s.into()) }
fn object(v: Vec<(&str, Json)>) -> Json { Json::Object(v.into_iter().map(|(k, x)| (k.into(), x)).collect()) }

/// Whether the text is a request for this contribution.
pub fn is_mine(text: &str) -> bool { Json::parse(text).is_ok_and(|j| j.get("contribution").and_then(Json::text) == Some(CONTRIBUTION)) }

/// One event as it was given, and the exact event that is calculated.
pub struct Event { pub line: String, given: &'static str, /** largest change of a momentum component, relative to the largest energy */ change: Option<f64> }
pub struct Request { pub digits: Option<u32>, pub events: Vec<Result<Event, String>> }

fn number(j: &Json, what: &str) -> Result<Number, String> {
    match j { Json::Number(x) => Ok(Number::double(*x)), Json::Text(s) => Number::parse(s).map_err(|e| format!("{what}: {e}")), _ => Err(format!("{what} is not a number, a decimal string or a fraction")) }
}
/// A double stands for the constant when it is as close as a square of a rounded number can be; a text must be the constant.
fn is(x: &Number, constant: &str) -> bool {
    let c = Number::parse(constant).unwrap(); let d = (x.value - c.value).to_f64().abs() / c.f64();
    d <= if x.text.is_none() { 8.0 * f64::EPSILON } else { 1e-200 }
}
/// Five momenta or an event line. Decimals of the line: 60, more for many digits.
fn event(p: &Json, i: usize, digits: Option<u32>) -> Result<Result<Event, String>, String> {
    let bad = || format!("point {}: five momenta [E, px, py, pz] or an event line NL1v1 expected", i + 1);
    if let Json::Object(o) = p { if o.len() != 1 { return Err(bad()); } }
    let p = p.get("momenta").or(p.get("event_line")).unwrap_or(p);
    if let Some(l) = p.text() { return Ok(api::canonical(l.trim_end_matches('\n')).map(|line| Event { line, given: "event line", change: None })); }
    let l = p.list().filter(|l| l.len() == 5).ok_or_else(bad)?; let mut r: Vec<[Number; 4]> = vec![];
    for x in l { let v = x.list().filter(|v| v.len() == 4).ok_or_else(bad)?.iter().map(|x| number(x, &format!("point {}", i + 1))).collect::<Result<Vec<_>, _>>()?; r.push(v.try_into().unwrap()); }
    let given = match r.iter().flatten().filter(|x| x.text.is_none()).count() { 0 => "decimal strings or fractions", 20 => "doubles", _ => "strings and doubles" };
    let momenta: [[Number; 4]; 5] = r.try_into().unwrap(); let decimals = digits.map_or(60, |d| 60.max(d as usize + 16));
    let exact = |s| Number::parse(s).unwrap();
    Ok(Point::new(&momenta, &exact(TOP), &exact(HIGGS)).and_then(|p| Ok(Event { line: p.line(decimals)?, given, change: Some(p.misfit) })))
}

/// Reads a request. `digits`: from the command line, replaces the entry of the request.
pub fn read(text: &str, digits: Option<u32>) -> Result<Request, String> {
    if text.trim().is_empty() { return Err("the request is empty, a JSON object is expected".into()); }
    let (j, long) = Json::parse_exact(text).map_err(|e| format!("invalid JSON: {e}"))?;
    let Json::Object(o) = &j else { return Err("the request must be a JSON object".into()) };
    if let Some(x) = long { return Err(format!("the JSON number {x} has more digits than a double: write it as a string")); }
    let known = ["channel", "contribution", "top_mass", "higgs_mass", "mu_squared", "n_light", "points", "digits"];
    if let Some((k, _)) = o.iter().find(|(k, _)| !known.contains(&k.as_str())) { return Err(format!("unknown entry {k} for {CONTRIBUTION}")); }
    if j.get("contribution").is_some_and(|c| c.text() != Some(CONTRIBUTION)) { return Err(format!("contribution must be {CONTRIBUTION}")); }
    match j.get("channel").map(Json::text) { None | Some(Some("qqbar")) => (), Some(Some("gg")) => return Err(format!("{CONTRIBUTION} exists only for channel qqbar; the finite part for gg is not in this program")), _ => return Err("channel must be qqbar".into()) }
    if j.get("n_light").is_some_and(|x| !matches!(x, Json::Null) && x.number() != Some(1.0)) { return Err("n_light must be 1 or left out: the result is the coefficient of n_l; multiply it by the number of light flavours".into()); }
    for (k, c) in [("top_mass", TOP), ("higgs_mass", HIGGS), ("mu_squared", SCALE)] {
        let x = number(j.get(k).ok_or(format!("{k} is missing"))?, k)?;
        if !is(&x, c) { return Err(format!("{k}: {FIXED}")); }
    }
    let digits = match (digits, j.get("digits")) { (Some(d), _) => Some(d), (None, None | Some(Json::Null)) => None, (None, Some(x)) => Some(x.number().filter(|x| *x == x.trunc() && (1.0..=1e6).contains(x)).ok_or(format!("digits must be a whole number from 1 to {}", api::MAX_DIGITS))? as u32) };
    if let Some(d) = digits { api::check_digits(d)?; }
    let points = j.get("points").ok_or("points is missing")?.list().ok_or("points must be a list")?;
    Ok(Request { digits, events: points.iter().enumerate().map(|(i, p)| event(p, i, digits)).collect::<Result<_, _>>()? })
}

fn head(status: &str) -> Vec<(&'static str, Json)> {
    vec![("status", t(status)), ("contribution", t(CONTRIBUTION)), ("channel", t("qqbar")), ("mu_squared", n(30032.89)), ("n_light", n(1.0)), ("normalization", t(NORMALIZATION))]
}
fn asked(d: Option<u32>) -> Json { d.map_or(Json::Null, |d| n(d as f64)) }
/// What was given and what was calculated.
fn used(e: &Event) -> Vec<(&'static str, Json)> {
    let f: Vec<&str> = e.line.split(' ').collect();
    let mut input = vec![("momenta", t(e.given))];
    if let Some(c) = e.change { input.push(("rule", t("tops and beam directions kept, energies from the mass shells, both beams scaled by one factor, Higgs boson from conservation (oneloop_live/EVENT_RULE.md)"))); input.push(("largest_change", t(format!("{c:.1e}")))); }
    input.push(("rounding_of_input", t("its effect on the numbers is not calculated and not contained in the errors")));
    let mut v: Vec<(&str, Json)> = ["s", "t13", "t14", "t23", "t24"].iter().zip(&f[1..6]).map(|(k, x)| (*k, t(*x))).collect(); v.push(("sign", n(f[6].parse().unwrap())));
    vec![("input", object(input)), ("event_used", object(vec![("invariants_in_mt2", object(v)), ("top_mass", t("173.3")), ("higgs_mass", t(HIGGS)), ("mu_squared", t("30032.89"))])), ("event_line", t(e.line.clone()))]
}
/// The object of an event with a result: doubles outside, all digits as strings in `digits`.
pub fn answer(e: &Event, x: &Answer, seconds: f64) -> Json {
    let double = |s: &str| n(s.parse().unwrap());
    let mut o = head("ok");
    for r in &x.results { o.push((r.name, object(vec![("value", double(&r.value)), ("abs_error", double(&r.error))]))); }
    let sums = Json::Object(x.results.iter().map(|r| (r.name.to_string(), Json::List(vec![object(vec![("epsilon_power", n(0.0)), ("value", t(r.value.clone())), ("error", t(r.error.clone())), ("requested_digits", asked(x.requested)), ("reached_digits", n(r.reached as f64))])]))).collect());
    let mut d = vec![("requested_digits", asked(x.requested)), ("reached_digits", n(x.reached as f64)), ("limited_by", t(x.limited_by.clone())), ("meaning", t(MEANING))]; d.extend(used(e)); d.push(("sums", sums));
    if !x.warnings.is_empty() { o.push(("warnings", Json::List(x.warnings.iter().map(|w| t(w.clone())).collect()))); }
    o.push(("diagnostics", object(vec![("seconds", n(seconds))]))); o.push(("digits", object(d))); object(o)
}
/// The object of an event without a result.
pub fn refusal(e: Option<&Event>, x: &Refusal) -> Json {
    match x {
        Refusal::NotReached { requested, reached, limited_by, relative_error, .. } => {
            let mut o = head("digits_not_reached"); let mut d = vec![("requested_digits", n(*requested as f64)), ("reached_digits", n(*reached as f64)), ("limited_by", t(limited_by.clone())), ("relative_error", relative_error.clone().map_or(Json::Null, t)), ("meaning", t("no result is given; relative_error belongs to the part named in limited_by"))];
            if let Some(e) = e { d.extend(used(e)); } o.push(("digits", object(d))); object(o)
        }
        _ => object(vec![("status", t("refused")), ("reason", t(x.to_string()))]),
    }
}

/// Evaluates all points. `Err`: bad request. Otherwise one object per point and the exit code; `each` sees every result.
pub fn run(text: &str, digits: Option<u32>, mut each: impl FnMut(usize, &Result<Answer, Refusal>)) -> Result<(Vec<Json>, i32), String> {
    let r = read(text, digits)?; let (mut out, mut code) = (vec![], 0);
    for (i, e) in r.events.iter().enumerate() {
        let start = std::time::Instant::now();
        let x = match e { Ok(e) => api::evaluate(&e.line, r.digits), Err(m) => Err(Refusal::Event(m.clone())) };
        each(i, &x);
        match (&x, e) {
            (Ok(x), Ok(e)) => out.push(answer(e, x, start.elapsed().as_secs_f64())),
            (Err(m), _) => { if !matches!(m, Refusal::NotReached { .. }) { code = REFUSED; } else if code == 0 { code = NOT_REACHED; } out.push(refusal(e.as_ref().ok(), m)); }
            _ => unreachable!(),
        }
    }
    Ok((out, code))
}
