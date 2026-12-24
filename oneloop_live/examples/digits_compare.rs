//! digits_compare a.json b.json: compares two answers with `digits`, number by number, in 768 bits.
//! Prints: numbers compared, largest |a-b| / (stated numerical errors), smallest number of common digits (sums: of itself or, for the
//! imaginary part, of the modulus; single entries: of the largest of the same list), the digits asked for and reached.
//! Exit code 1 if a difference is larger than the stated errors (with --input: plus the stated input errors).
use oneloop_live::{fl::Fl, json::Json, num::Wide};
fn read(f: &str) -> Vec<Json> { match Json::parse(&std::fs::read_to_string(f).unwrap()).unwrap() { Json::List(v) => v, _ => panic!() } }
fn w(j: &Json, k: &str) -> Wide { j.get(k).and_then(Json::text).map_or(Wide::ZERO, Wide::parse) }
fn f(j: &Json, k: &str) -> f64 { w(j, k).to_f64() }
struct Found { n: usize, ratio: f64, common: f64, at: String }
fn walk(a: &Json, b: &Json, path: String, top: f64, input: bool, r: &mut Found) {
    match (a, b) {
        (Json::Object(x), Json::Object(_)) if a.get("epsilon_power").is_some() => {
            let _ = x;
            if a.get("zero").is_some() || b.get("zero").is_some() { assert_eq!(a.get("zero").is_some(), b.get("zero").is_some()); return; }
            let (re, im) = ((w(a, "value") - w(b, "value")).to_f64(), (w(a, "imaginary") - w(b, "imaginary")).to_f64());
            let e = f(a, "error") + f(b, "error") + if input { f(a, "input_error") + f(b, "input_error") } else { 0.0 };
            let q = re.hypot(im) / e;
            let v = f(a, "value").abs();
            let modulus = f(a, "value").hypot(f(a, "imaginary"));
            let miss = if top > 0.0 { re.hypot(im) / top } else { (re.abs() / v).max(im.abs() / modulus) };
            r.n += 1;
            if q > r.ratio { r.ratio = q; }
            let c = if miss == 0.0 { 999.0 } else { -miss.log10() };
            if c < r.common { r.common = c; r.at = path; }
        }
        (Json::Object(x), Json::Object(_)) => for (k, v) in x { if !["event_used", "input"].contains(&k.as_str()) { if let Some(o) = b.get(k) { walk(v, o, format!("{path}/{k}"), top, input, r); } } },
        (Json::List(x), Json::List(y)) => { assert_eq!(x.len(), y.len(), "{path}"); for (i, (a, b)) in x.iter().zip(y).enumerate() { walk(a, b, format!("{path}/{i}"), top, input, r); } }
        _ => {}
    }
}
/// Largest entry over all helicities for every quantity and order.
fn tops(h: &[Json], k: &str) -> Vec<f64> {
    let size = |j: &Json| -> f64 { match j { Json::List(v) => v.iter().map(|x| f(x, "value").hypot(f(x, "imaginary"))).fold(0.0, f64::max), x => f(x, "value").hypot(f(x, "imaginary")) } };
    let n = h[0].get(k).and_then(Json::list).map_or(0, <[Json]>::len);
    (0..n).map(|o| h.iter().map(|x| size(&x.get(k).unwrap().list().unwrap()[o])).fold(0.0, f64::max)).collect()
}
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let input = args.iter().any(|a| a == "--input");
    let files: Vec<&String> = args.iter().filter(|a| !a.starts_with("--")).collect();
    let (a, b) = (read(files[0]), read(files[1]));
    let mut bad = false;
    for (a, b) in a.iter().zip(&b) {
        let (Some(x), Some(y)) = (a.get("digits"), b.get("digits")) else { println!("refused: {:?} | {:?}", a.get("reason").and_then(Json::text), b.get("reason").and_then(Json::text)); bad = true; continue; };
        let mut s = Found { n: 0, ratio: 0.0, common: 999.0, at: String::new() };
        walk(x.get("sums").unwrap(), y.get("sums").unwrap(), "sums".into(), 0.0, input, &mut s);
        let mut h = Found { n: 0, ratio: 0.0, common: 999.0, at: String::new() };
        if let (Some(p), Some(q)) = (x.get("helicities").and_then(Json::list), y.get("helicities").and_then(Json::list)) {
            let Json::Object(names) = &p[0] else { panic!() };
            for (k, _) in names { if k == "helicities" { continue; } let t = tops(p, k); for (i, (u, v)) in p.iter().zip(q).enumerate() { for (o, t) in t.iter().enumerate() { let at = |z: &Json| z.get(k).unwrap().list().unwrap()[o].clone(); walk(&at(u), &at(v), format!("{i}/{k}/{o}"), *t, input, &mut h); } } }
        }
        let n = |j: &Json, k: &str| j.get(k).and_then(Json::number).unwrap_or(-1.0);
        let rel = |j: &Json| -> f64 { match j.get("diagnostics").and_then(|d| d.get("relation_misses")) { Some(Json::Object(v)) => v.iter().map(|x| x.1.number().unwrap_or(9.9)).fold(0.0, f64::max), _ => 9.9 } };
        println!("asked {} reached {} bits {} | asked {} reached {} bits {} | sums {}: diff/error {:.1e}, common digits {:.1} at {} | single {}: diff/error {:.1e}, common digits {:.1} at {} | relations {:.1e} {:.1e}", n(x, "requested_digits"), n(x, "reached_digits"), n(x, "bits"), n(y, "requested_digits"), n(y, "reached_digits"), n(y, "bits"), s.n, s.ratio, s.common, s.at, h.n, h.ratio, h.common, h.at, rel(a), rel(b));
        if s.ratio.max(h.ratio) > 1.0 { bad = true; println!("DIFFERENCE LARGER THAN THE STATED ERRORS"); }
        if !input && (s.common.min(h.common) < n(x, "requested_digits").min(n(x, "reached_digits"))) { bad = true; println!("FEWER COMMON DIGITS THAN REACHED"); }
    }
    let _ = Fl::<4>::ZERO;
    if bad { std::process::exit(1); }
}
