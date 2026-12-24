//! Requests with `digits` as JSON text, and their answers. The standalone program, pp_tth and the Python module all use `run`.
use crate::api::{Diagnostics, Refusal, Request as Plain};
use crate::digits::*;
use crate::json::Json;
use crate::kinematics::Channel;
use crate::num::{Wide, C};
use crate::output;
use crate::point::{certified, decimal, Number, Point};

/// Digits of the contributions that exist only with `digits`, when the request names none.
pub const DEFAULT_DIGITS: u32 = 16;
/// Exit code of a program when an event was evaluated but does not have the digits asked for.
pub const NOT_REACHED: i32 = 4;
pub const REFUSED: i32 = 3;

fn n(x: f64) -> Json { Json::Number(x) }
fn t(s: impl Into<String>) -> Json { Json::Text(s.into()) }
fn list<X>(v: &[X], f: impl Fn(&X) -> Json) -> Json { Json::List(v.iter().map(f).collect()) }
fn object(v: Vec<(&str, Json)>) -> Json { Json::Object(v.into_iter().map(|(k, x)| (k.into(), x)).collect()) }

/// Whether the text is a request for this module: it has `digits`, or a contribution that needs it.
pub fn is_mine(text: &str) -> bool {
    let Ok(j) = Json::parse(text) else { return false };
    j.get("digits").is_some_and(|d| *d != Json::Null) || matches!(j.get("contribution").and_then(Json::text), Some("one_loop_squared" | "light_squared_double_virtual"))
}

fn number(j: &Json, what: &str) -> Result<Number, String> {
    match j { Json::Number(x) => Ok(Number::double(*x)), Json::Text(s) => Number::parse(s).map_err(|e| format!("{what}: {e}")), _ => Err(format!("{what} is not a number, a decimal string or a fraction")) }
}
/// Five momenta, an object with `momenta` or `event_line`, or the line itself.
fn given(p: &Json, i: usize) -> Result<Given, String> {
    let bad = || format!("point {}: five momenta [E, px, py, pz] or an event line NL1v1 expected", i + 1);
    if let Json::Object(o) = p { if o.len() != 1 { return Err(bad()); } }
    let p = p.get("momenta").or(p.get("event_line")).unwrap_or(p);
    if let Some(s) = p.text() { return Ok(Given::Line(s.into())); }
    let l = p.list().filter(|l| l.len() == 5).ok_or_else(bad)?;
    let mut r: Vec<[Number; 4]> = vec![];
    for x in l { let v = x.list().filter(|v| v.len() == 4).ok_or_else(bad)?.iter().map(|x| number(x, &format!("point {}", i + 1))).collect::<Result<Vec<_>, _>>()?; r.push(v.try_into().unwrap()); }
    Ok(Given::Momenta(Box::new(r.try_into().unwrap())))
}

/// `digits`: from the command line; replaces the entry of the request.
pub fn read(text: &str, digits: Option<u32>, summed: bool) -> Result<Vec<Request>, String> {
    let (j, long) = Json::parse_exact(text)?;
    let Json::Object(o) = &j else { return Err("the request must be a JSON object".into()) };
    if let Some(x) = long { return Err(format!("the JSON number {x} has more digits than a double: write it as a string")); }
    // The release accepts the entries from `anchor` on for its stored integrals; they have no meaning here.
    let named = Contribution::ALL.iter().map(|c| c.name()).collect::<Vec<_>>().join(", ");
    let contribution = match j.get("contribution") { None => Contribution::FullVirtual, Some(x) => Contribution::ALL.into_iter().find(|c| x.text() == Some(c.name())).ok_or_else(|| format!("with digits: contribution must be one of {named}"))? };
    // Entries that change what the poles are made of.
    for k in ["tree_poles_only", "native_cdr"] { if j.get(k).is_some_and(|x| !matches!(x, Json::Null | Json::Bool(false))) { return Err(format!("{k} is not available with digits")); } }
    if contribution != Contribution::FullVirtual { for k in ["anchor", "anchor_reduction_table", "published_boundary", "source_digits", "warm_digits"] { if j.get(k).is_some_and(|x| *x != Json::Null) { return Err(format!("{k} belongs to the route with stored integrals, which has no digits; leave it out")); } } }
    let known = ["tree_poles_only", "native_cdr", "channel", "contribution", "top_mass", "higgs_mass", "mu_squared", "n_light", "points", "last_epsilon_power", "digits", "anchor", "anchor_reduction_table", "boundary_cache", "published_boundary", "source_digits", "warm_digits"];
    for (k, _) in o { if !known.contains(&k.as_str()) { return Err(format!("unknown entry {k}")); } }
    let need = |k: &str| j.get(k).ok_or(format!("{k} is missing")).and_then(|x| number(x, k));
    let whole = |k: &str, low: i64, high: i64| -> Result<Option<i64>, String> { match j.get(k) { None | Some(Json::Null) => Ok(None), Some(x) => x.number().filter(|x| *x == x.trunc() && *x >= low as f64 && *x <= high as f64).map(|x| Some(x as i64)).ok_or(format!("{k} must be a whole number from {low} to {high}")) } };
    let channel = match j.get("channel") { None => Channel::Qqbar, Some(x) => match x.text() { Some("qqbar") => Channel::Qqbar, Some("gg") => Channel::Gg, _ => return Err("channel must be qqbar or gg".into()) } };
    let n_light = match whole("n_light", 0, 5)? { Some(x) => x, None if contribution == Contribution::LightSquared => 0, None => return Err("n_light is missing".into()) };
    let last = whole("last_epsilon_power", -2, 2)?;
    if last.is_some() && contribution.has_poles() { return Err(format!("{} has fixed orders in e: leave out last_epsilon_power", contribution.name())); }
    let last = last.unwrap_or(if contribution == Contribution::LightQuark { 2 } else { 0 }).max(0) as i32;
    if last > 0 && !contribution.has_last_order() { return Err(format!("{} ends at e^0", contribution.name())); }
    let digits = match digits { Some(d) => d, None => whole("digits", 1, 1_000_000).map_err(|_| format!("digits must be a whole number from 1 to {MOST}"))?.map_or(DEFAULT_DIGITS, |d| d as u32) };
    check_digits(digits)?;
    let (top, higgs, mu2) = (need("top_mass")?, need("higgs_mass")?, need("mu_squared")?);
    let points = j.get("points").and_then(Json::list).ok_or("points is missing or not a list")?;
    points.iter().enumerate().map(|(i, p)| {
        let mut r = Request::new(channel, contribution, given(p, i)?, top.clone(), higgs.clone(), mu2.clone(), n_light, last, digits);
        r.summed = summed;
        Ok(r)
    }).collect()
}

/// Event lines of a request; only the masses and the points are used.
pub fn lines(text: &str, decimals: usize) -> Result<Vec<String>, String> {
    let (j, long) = Json::parse_exact(text)?;
    if let Some(x) = long { return Err(format!("the JSON number {x} has more digits than a double: write it as a string")); }
    let need = |k: &str| j.get(k).ok_or(format!("{k} is missing")).and_then(|x| number(x, k));
    let (top, higgs) = (need("top_mass")?, need("higgs_mass")?);
    j.get("points").and_then(Json::list).ok_or("points is missing or not a list")?.iter().enumerate().map(|(i, p)| {
        let e = |e: String| format!("point {}: {e}", i + 1);
        match given(p, i)? { Given::Line(l) => Point::from_line(&l, &top, &higgs).map_err(e)?.line(decimals), Given::Momenta(p) => Point::new(&p, &top, &higgs).map_err(e)?.line(decimals) }.map_err(e)
    }).collect()
}

fn size(z: &C<Wide>) -> f64 { z.re.to_f64().hypot(z.im.to_f64()) }
fn found(e: f64, v: f64) -> f64 { if v > 0.0 && e < v { (-(e / v).log10()).floor().min(230.0) } else { 0.0 } }
/// One number. `against`: what its error is compared with; the number itself for sums.
fn entry(power: i32, z: &C<Wide>, real: bool, zero: bool, e: f64, input: f64, against: Option<f64>, asked: u32) -> Json {
    let mut v = vec![("epsilon_power", n(power as f64))];
    if zero { v.push(("value", t("0"))); v.push(("zero", t("by theory"))); v.push(("remainder", t(format!("{:.1e}", size(z))))); return object(v); }
    v.push(("value", t(certified(&z.re, e))));
    if !real { v.push(("imaginary", t(certified(&z.im, e)))); }
    v.push(("error", t(format!("{e:.1e}"))));
    v.push(("input_error", t(format!("{input:.1e}"))));
    v.push(("requested_digits", n(asked as f64)));
    v.push(("reached_digits", n(found(e, against.unwrap_or_else(|| z.re.to_f64().abs())))));
    object(v)
}

/// The part of an answer with all its digits, as strings.
fn long(r: &Request, x: &Answer) -> Json {
    let given = match &r.event { Given::Line(_) => "event line", Given::Momenta(p) => match p.iter().flatten().filter(|x| x.text.is_none()).count() { 0 => "decimal strings or fractions", 20 => "doubles", _ => "strings and doubles" } };
    let masses = [&r.top_mass, &r.higgs_mass, &r.mu_squared].map(|x| x.text.is_none());
    let p = &x.event;
    let d = |v: &Wide| t(decimal(v, x.decimals));
    let sums = Json::Object(x.sums.iter().map(|s| (s.name.clone(), Json::List((0..s.value.len()).map(|o| entry(s.first + o as i32, &s.value[o], s.real, s.zero[o], s.error[o], s.input[o], None, r.digits)).collect()))).collect());
    let mut v = vec![
        ("requested_digits", n(r.digits as f64)), ("reached_digits", n(x.reached as f64)), ("limited_by", t(x.limited_by.clone())),
        ("meaning", t("digits of numerical convergence for the event printed here, whose rounding is listed apart as input_error; no proof of the formulas")),
        ("counted", t(if r.summed { "sums over helicities and colours" } else { "sums over helicities and colours: each against itself; single helicities and colours: against the largest entry of the same quantity and order" })),
        ("bits", n(x.bits as f64)), ("bits_of_test", n(x.bits_of_test as f64)),
        ("input", object(vec![("momenta", t(given)), ("masses_and_scale", t(match masses { [false, false, false] => "decimal strings or fractions", [true, true, true] => "doubles", _ => "strings and doubles" })), ("rule", t("tops and beam directions kept, energies from the mass shells, both beams scaled by one factor, Higgs boson from conservation (EVENT_RULE.md)")), ("largest_change", t(format!("{:.1e}", p.misfit)))])),
        ("event_used", object(vec![("momenta", Json::List(p.momenta.iter().map(|v| list(v, d)).collect())), ("top_mass", d(&p.top)), ("higgs_mass", d(&p.higgs)), ("mu_squared", d(&r.mu_squared.value))])),
        ("event_line", t(x.line.clone())),
        ("sums", sums),
    ];
    if !r.summed {
        let sign = |h: usize, bit: usize| n(if h >> bit & 1 == 1 { 1.0 } else { -1.0 });
        v.push(("helicities", Json::List((0..16).filter(|h| r.channel == Channel::Gg || (h >> 3 ^ h >> 2) & 1 == 1).map(|h| {
            let mut o = vec![("helicities".to_string(), Json::List((0..4).rev().map(|b| sign(h, b)).collect()))];
            for a in &x.amplitudes {
                let name = if a.name == "born" { "born_amplitudes".to_string() } else { format!("{}_amplitudes", a.name) };
                o.push((name, Json::List((0..a.value.len()).map(|i| { let top = a.value[i].iter().flatten().map(size).fold(0.0, f64::max); Json::List((0..a.value[i][h].len()).map(|k| entry(a.first + i as i32, &a.value[i][h][k], false, a.zero[i], a.error[i][h][k], a.input[i][h][k], Some(top), r.digits)).collect()) }).collect())));
            }
            for s in &x.sums { o.push((s.name.clone(), Json::List((0..s.value.len()).map(|i| { let top = s.helicity[i].iter().map(size).fold(0.0, f64::max); entry(s.first + i as i32, &s.helicity[i][h], s.real, s.zero[i], s.helicity_error[i][h], s.helicity_input[i][h], Some(top), r.digits) }).collect()))); }
            Json::Object(o)
        }).collect())));
    }
    object(v)
}

fn diagnostics(d: &Diagnostics, seconds: f64) -> Json {
    object(vec![("bits", n(d.bits as f64)), ("repeated_with_more_bits", Json::Bool(d.repeated.is_some())), ("reason_for_more_bits", t(d.repeated.as_deref().unwrap_or(""))), ("relation_misses", Json::Object(d.relations.iter().map(|r| (r.name.into(), n(r.miss))).collect())), ("pole_rest", n(d.pole_rest)), ("two_way_difference", n(d.two_way_difference)), ("smallest_gram", n(d.smallest_gram)), ("seconds", n(seconds))])
}

/// The object of one event.
pub fn answer(r: &Request, x: &Answer, seconds: f64) -> Json {
    let doubles = if let Some(y) = as_doubles(r, x) {
        let q = Plain { channel: r.channel, momenta: x.event.momenta.map(|v| v.map(|c| c.to_f64())), top_mass: r.top_mass.f64(), higgs_mass: r.higgs_mass.f64(), mu_squared: r.mu_squared.f64(), last_order: r.last_order, setting: crate::api::Setting::Normal, n_light: r.n_light, relations: true, fault: r.fault };
        output::event(&q, &y, r.summed, seconds)
    } else {
        // Contributions that exist only here: the sums as doubles, then the diagnostics.
        let mut o: Vec<(String, Json)> = vec![("status".into(), t("ok")), ("contribution".into(), t(r.contribution.name())), ("channel".into(), t(if r.channel == Channel::Gg { "gg" } else { "qqbar" })), ("mu_squared".into(), n(r.mu_squared.f64()))];
        let loops = "2<Born|two-loop>, coefficient of (alpha_s/(4pi))^2, 't Hooft-Veltman, MS-bar alpha_s^(5)(mu), decoupled top";
        let what = match r.contribution { Contribution::LightSquared => "coefficient of n_l^2".to_string(), Contribution::GluonPoles => loops.into(), Contribution::LightPoles => format!("{loops}; the part linear in n_l, times n_light; one top loop contained"), Contribution::BornAndPoles => "g_s = y_t/sqrt2 = 1, factor 1/(16 pi^2) contained; 2<Born|...>; born_charges: <Born|T_i.T_j|Born>".into(), _ => String::new() };
        if r.contribution != Contribution::LightSquared { o.push(("n_light".into(), n(r.n_light as f64))); }
        if !what.is_empty() { o.push(("normalization".into(), t(what))); }
        for s in &x.sums {
            let re = Json::List(s.value.iter().zip(&s.zero).map(|(v, z)| n(if *z { 0.0 } else { v.re.to_f64() })).collect());
            o.push((s.name.clone(), object(vec![("epsilon_powers", Json::List((0..s.value.len()).map(|i| n((s.first + i as i32) as f64)).collect())), ("value", re), ("abs_error", Json::List(s.value.iter().zip(&s.error).map(|(v, e)| n(e + f64::EPSILON * size(v))).collect())), ("input_error", list(&s.input, |x| n(*x)))])));
        }
        o.push(("diagnostics".into(), diagnostics(&x.diagnostics, seconds)));
        Json::Object(o)
    };
    let Json::Object(mut o) = doubles else { unreachable!() };
    if !x.is_reached() { o[0].1 = t("digits_not_reached"); }
    o.push(("digits".into(), long(r, x)));
    Json::Object(o)
}

/// Evaluates all points of a request. `Err`: bad request. Otherwise the objects and the exit code.
pub fn run(text: &str, digits: Option<u32>, summed: bool, mut each: impl FnMut(usize, &Request, &Result<Answer, Refusal>)) -> Result<(Vec<Json>, i32), String> {
    let requests = read(text, digits, summed)?;
    let (mut out, mut code) = (vec![], 0);
    for (i, r) in requests.iter().enumerate() {
        let t0 = std::time::Instant::now();
        let x = evaluate(r);
        each(i, r, &x);
        match &x {
            Ok(x) => { if !x.is_reached() && code == 0 { code = NOT_REACHED; } out.push(answer(r, x, t0.elapsed().as_secs_f64())); }
            Err(e) => { code = REFUSED; out.push(output::refusal(e)); }
        }
    }
    Ok((out, code))
}

/// The sums of one event as text.
pub fn table(i: usize, r: &Request, x: &Result<Answer, Refusal>) -> String {
    let x = match x { Err(e) => return format!("event {}  refused  {e}\n\n", i + 1), Ok(x) => x };
    let mut s = format!("event {}  {}  {}  {} digits asked for, {} reached ({} bits, tested with {}){}\n{}\n", i + 1, if r.channel == Channel::Gg { "g g" } else { "q qbar" }, r.contribution.name(), x.requested, x.reached, x.bits, x.bits_of_test, if x.is_reached() { String::new() } else { format!(": NOT REACHED, limited by {}", x.limited_by) }, x.line);
    s += "digits of numerical convergence for the event of this line, no proof of the formulas; sums over helicities and colours, g_s = y_t/sqrt2 = 1\n";
    for q in &x.sums { for (o, z) in q.value.iter().enumerate() {
        let e = q.error[o];
        s += &if q.zero[o] { format!("{:32} e^{:<2} 0 by theory\n", q.name, q.first + o as i32) } else { format!("{:32} e^{:<2} {}{}  +- {e:.1e}  input {:.1e}\n", q.name, q.first + o as i32, certified(&z.re, e), if q.real { String::new() } else { format!("  i {}", certified(&z.im, e)) }, q.input[o]) };
    } }
    for d in &x.diagnostics.relations { s += &format!("exact relation {:28} violated by {:.1e}\n", d.name, d.miss); }
    s + "\n"
}
