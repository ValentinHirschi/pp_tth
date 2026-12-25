//! oneloop-live [--table] [--fine] [--summed] [--no-relations] < request.json > result.json
//! oneloop-live --digits N [--table] [--summed] < request.json > result.json
//! oneloop-live event-line [--decimals D] < request.json
//!
//! Reads the request of the `full_virtual` contribution and writes one JSON object per event.
//! Exit code 0: all events evaluated; 3: at least one refused (its object holds the reason);
//! 4: at least one does not have the digits asked for; 2: bad request, nothing written.
use oneloop_live::api::*;
use oneloop_live::ask;
use oneloop_live::json::Json;
use oneloop_live::kinematics::Channel;
use oneloop_live::output::{event, refusal};
use std::io::{Read, Write};

fn momenta(j: &Json) -> Option<[[f64; 4]; 5]> {
    let l = j.get("momenta").unwrap_or(j).list()?;
    if l.len() != 5 { return None; }
    let mut p = [[0.0; 4]; 5];
    for (r, x) in p.iter_mut().zip(l) { let x = x.list()?; if x.len() != 4 { return None; } for (a, b) in r.iter_mut().zip(x) { *a = b.number()?; } }
    Some(p)
}

fn read(j: &Json, fine: bool, relations: bool) -> Result<Vec<Request>, String> {
    if !matches!(j, Json::Object(_)) { return Err("the request must be a JSON object".into()); }
    let number = |k: &str| j.get(k).and_then(Json::number).ok_or(format!("{k} is missing or not a number"));
    let channel = match j.get("channel") { None => Channel::Qqbar, Some(x) => match x.text() { Some("qqbar") => Channel::Qqbar, Some("gg") => Channel::Gg, _ => return Err("channel must be qqbar or gg".into()) } };
    if let Some(x) = j.get("contribution") { if x.text() != Some("full_virtual") { return Err("only the contribution full_virtual is available".into()); } }
    let n_light = number("n_light")?;
    if n_light != n_light.trunc() || !(0.0..=5.0).contains(&n_light) { return Err("n_light must be a whole number from 0 to 5".into()); }
    let last = j.get("last_epsilon_power").map(|_| number("last_epsilon_power")).transpose()?.unwrap_or(0.0);
    if last != last.trunc() || !(-2.0..=2.0).contains(&last) { return Err("last_epsilon_power must be a whole number".into()); }
    // The release accepts these for its stored integrals; they have no meaning here.
    let known = ["channel", "contribution", "top_mass", "higgs_mass", "mu_squared", "n_light", "points", "last_epsilon_power", "anchor", "anchor_reduction_table", "boundary_cache", "published_boundary", "source_digits", "warm_digits"];
    if let Json::Object(o) = j { for (k, _) in o { if !known.contains(&k.as_str()) { return Err(format!("unknown entry {k}")); } } }
    let (top_mass, higgs_mass, mu_squared) = (number("top_mass")?, number("higgs_mass")?, number("mu_squared")?);
    let points = j.get("points").and_then(Json::list).ok_or("points is missing or not a list")?;
    points.iter().enumerate().map(|(i, p)| {
        if p.get("digits").is_some_and(|d| *d != Json::Null) { return Err(format!("point {}: digits belongs beside points, not inside a point", i + 1)); }
        if let Json::Object(o) = p { for (k, _) in o { if k != "momenta" && k != "digits" { return Err(format!("point {}: unknown entry {k}", i + 1)); } } }
        let momenta = momenta(p).ok_or(format!("point {}: five momenta [E, px, py, pz] expected", i + 1))?;
        Ok(Request { channel, momenta, top_mass, higgs_mass, mu_squared, last_order: last.max(0.0) as i32, setting: if fine { Setting::Fine } else { Setting::Normal }, n_light: n_light as i64, relations, fault: Default::default() })
    }).collect()
}

fn table(i: usize, x: &OneLoop) {
    println!("event {}  {}  mu^2 = {} GeV^2  Born = {:.10e} GeV^-2", i + 1, if x.channel == Channel::Gg { "g g" } else { "q qbar" }, x.mu_squared, x.born);
    println!("2 <Born|one loop>, summed over helicities and colours, GeV^-2, g_s = y_t/sqrt2 = 1, factor 1/(16 pi^2) included");
    println!("{:>6} {:20} {:>24} {:>24} {:>9} {:>9}", "order", "quantity", "real", "imaginary", "error", "input");
    for (q, v) in QUANTITIES.iter().zip(&x.interference) { for (k, z) in v.value.iter().enumerate() { println!("{:>6} {:20} {:>24.15e} {:>24.15e} {:>9.1e} {:>9.1e}", format!("e^{}", k as i32 - 2), q, z.re, z.im, v.error[k], v.input[k]); } }
    if x.diagnostics.relations.is_empty() { println!("exact relations: SWITCHED OFF, mistakes in finite parts would not be seen"); }
    for r in &x.diagnostics.relations { println!("exact relation {:28} violated by {:.1e}", r.name, r.miss); }
    println!("poles not cancelled {:.1e}, two evaluations differ by {:.1e}, {} bits\n", x.diagnostics.pole_rest, x.diagnostics.two_way_difference, x.diagnostics.bits);
}

fn main() {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    let fail = |m: String| -> ! { eprintln!("oneloop-live: {m}"); std::process::exit(2) };
    // Options with a value.
    let mut take = |f: &str, high: u32| args.iter().position(|a| a == f).map(|i| {
        let v = args.get(i + 1).and_then(|v| v.parse::<u32>().ok()).filter(|v| (1..=high).contains(v)).unwrap_or_else(|| fail(format!("{f} needs a whole number from 1 to {high}")));
        args.drain(i..i + 2);
        v
    });
    let (digits, decimals) = (take("--digits", u32::MAX), take("--decimals", 190));
    let has = |f: &str| args.iter().any(|a| a == f);
    if has("--help") { println!("oneloop-live [--table] [--fine] [--summed] [--no-relations] < request.json\noneloop-live --digits N [--table] [--summed] < request.json\noneloop-live event-line [--decimals D] < request.json"); return; }
    if args.first().is_some_and(|a| a == "event-line") {
        if args.len() > 1 || digits.is_some() { fail("event-line takes only --decimals".into()); }
        let mut s = String::new();
        if let Err(e) = std::io::stdin().read_to_string(&mut s) { fail(e.to_string()); }
        for l in ask::lines(&s, decimals.unwrap_or(60) as usize).unwrap_or_else(|e| fail(e)) { println!("{l}"); }
        return;
    }
    if decimals.is_some() { fail("--decimals belongs to event-line".into()); }
    if let Some(a) = args.iter().find(|a| !["--table", "--fine", "--summed", "--no-relations"].contains(&a.as_str())) { fail(format!("unknown option {a}")); }
    let mut s = String::new();
    if let Err(e) = std::io::stdin().read_to_string(&mut s) { fail(e.to_string()); }
    if digits.is_some() || ask::is_mine(&s) {
        if has("--fine") || has("--no-relations") { fail("--digits chooses the number type and needs the exact relations: not together with --fine or --no-relations".into()); }
        let (out, code) = ask::run(&s, digits, has("--summed"), |i, r, x| if has("--table") { print!("{}", ask::table(i, r, x)) }).unwrap_or_else(|e| fail(e));
        if !has("--table") { let mut s = String::new(); Json::List(out).write(&mut s); s.push('\n'); if std::io::stdout().write_all(s.as_bytes()).is_err() { std::process::exit(1); } }
        if code != 0 { eprintln!("oneloop-live: {}", if code == ask::REFUSED { "at least one event refused" } else { "the digits asked for were not reached" }); std::process::exit(code); }
        return;
    }
    let requests = Json::parse(&s).and_then(|j| read(&j, has("--fine"), !has("--no-relations"))).unwrap_or_else(|e| fail(e));
    let (mut out, mut refused) = (vec![], 0);
    for (i, r) in requests.iter().enumerate() {
        let t0 = std::time::Instant::now();
        match evaluate(r) {
            Ok(x) => if has("--table") { table(i, &x) } else { out.push(event(r, &x, has("--summed"), t0.elapsed().as_secs_f64())) },
            Err(e) => {
                refused += 1;
                if has("--table") { println!("event {}  refused  {e}\n", i + 1); }
                out.push(refusal(&e));
            }
        }
    }
    if !has("--table") { let mut s = String::new(); Json::List(out).write(&mut s); s.push('\n'); if std::io::stdout().write_all(s.as_bytes()).is_err() { std::process::exit(1); } }
    if refused > 0 { eprintln!("oneloop-live: {refused} of {} events refused", requests.len()); std::process::exit(3); }
}
