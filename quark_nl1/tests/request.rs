//! cargo test --release: a stored event, digits asked for, the exchange symmetry, and what is refused. About one minute on two cores.
use oneloop_live::json::Json;
use quark_nl1::{api, ask};

const STORED: &str = include_str!("stored_event.txt");
const MOMENTA: &str = "[[500,0,0,500],[500,0,0,-500],[\"355.5\",\"200\",\"0\",\"241.5\"],[\"400.25\",\"-150\",\"120\",\"-304.5\"],[\"250\",\"-50\",\"-120\",\"63\"]]";

fn line() -> &'static str { STORED.lines().nth(1).unwrap() }
fn request(points: &str, more: &str) -> String {
    format!(r#"{{"channel":"qqbar","contribution":"two_loop_light_finite","top_mass":"173.3","higgs_mass":"125","mu_squared":"30032.89","points":[{points}]{more}}}"#)
}
fn quoted(s: &str) -> String { format!("\"{s}\"") }
fn number(s: &str) -> f64 { s.parse().unwrap() }
/// The event is within the summed errors of the stored numbers.
fn as_stored(a: &api::Answer) {
    let mut n = 0;
    for row in STORED.lines().skip(2) {
        let w: Vec<&str> = row.split(' ').collect(); let x = a.results.iter().find(|r| r.name == w[0]).unwrap();
        assert!((number(&x.value) - number(w[1])).abs() <= number(&x.error) + number(w[2]) + 4e-16 * number(w[1]).abs(), "{}", w[0]);
        n += 1;
    }
    assert_eq!((n, a.results.len()), (8, 8));
}

#[test]
fn stored_event_without_digits() {
    let a = api::evaluate(line(), None).unwrap();
    as_stored(&a);
    assert!(a.requested.is_none() && a.reached >= 6 && a.line == line());
}

#[test]
fn eight_digits_agree_with_the_default() {
    let a = api::evaluate(line(), Some(8)).unwrap();
    assert!(a.reached >= 8 && a.requested == Some(8));
    as_stored(&a);
}

/// Quark and antiquark together with top and antitop exchanged: charge conjugation. Mirrored event (other sign): parity.
#[test]
fn exchange_symmetry() {
    let f: Vec<&str> = line().split(' ').collect();
    let swapped = format!("{} {} {} {} {} {} -1", f[0], f[1], f[5], f[4], f[3], f[2]);
    as_stored(&api::evaluate(&swapped, None).unwrap());
}

fn refused(request: &str, reason: &str) {
    match ask::run(request, None, |_, _| ()) {
        Err(e) => assert!(e.contains(reason), "{e}"),
        Ok((v, code)) => {
            assert_eq!(code, ask::REFUSED);
            assert_eq!(v[0].get("status").and_then(Json::text), Some("refused"));
            let why = v[0].get("reason").and_then(Json::text).unwrap();
            assert!(why.contains(reason) && v[0].get("finite").is_none(), "{why}");
        }
    }
}

#[test]
fn bad_requests_and_events_are_refused_with_a_reason() {
    let good = request(&quoted(line()), "");
    assert!(ask::is_mine(&good));
    refused(&good.replace("qqbar", "gg"), "only for channel qqbar");
    for (from, to) in [("\"173.3\"", "172.5"), ("\"125\"", "125.09"), ("\"125\"", "\"125.0000000000000000000000000001\""), ("\"30032.89\"", "15625"), ("\"30032.89\"", "30033")] {
        refused(&good.replace(from, to), "only m_t = 173.3 GeV, m_H = 125 GeV and mu = m_t");
    }
    for (more, reason) in [(",\"digits\":65", "64"), (",\"digits\":0", "1 to 64"), (",\"digits\":8.5", "whole number"), (",\"n_light\":5", "coefficient of n_l"), (",\"last_epsilon_power\":1", "unknown entry")] {
        refused(&request(&quoted(line()), more), reason);
    }
    // below threshold; no real momenta; not a line; masses that do not fit the momenta
    let f: Vec<&str> = line().split(' ').collect();
    refused(&request(&quoted(&line().replace(f[1], "4/1")), ""), "threshold");
    refused(&request(&quoted(&line().replace(f[2], "-1/1000")), ""), "");
    refused(&request("\"NL1v1 1\"", ""), "");
    refused(&request(MOMENTA, ""), "");
}

/// Doubles for the constants, also mu^2 as the square of 173.3, give the same request as texts.
#[test]
fn doubles_and_texts_for_the_constants() {
    let good = request("", "");
    for mu in [173.3f64 * 173.3, 173.3f64.powi(2), 30032.89] {
        assert!(ask::read(&good.replace("\"30032.89\"", &format!("{mu:?}")).replace("\"173.3\"", "173.3").replace("\"125\"", "125.0"), None).is_ok());
    }
    assert!(ask::read(&good.replace("\"173.3\"", "\"1733/10\""), Some(64)).is_ok());
}

/// Decimal numbers of any length become exact reduced fractions.
#[test]
fn exact_event_conversion() {
    let decimal = format!("NL1v1 36000000/3003289 -5.52714{} -1.58649 -158287e-5 -5.04405 1", "0".repeat(5000));
    assert_eq!(api::canonical(&decimal).unwrap(), line());
    assert_eq!(api::canonical(line()).unwrap(), line());
    assert!(api::canonical(&line().replace("36000000/3003289", "1/0")).is_err());
}

/// The answer when digits are not reached: how far it got and why, and no number.
#[test]
fn not_reached_gives_no_number() {
    let e = api::Refusal::NotReached { line: line().into(), requested: 30, reached: 21, limited_by: "triangle6".into(), relative_error: Some("3e-22".into()), record: String::new() };
    let j = ask::refusal(None, &e);
    assert_eq!(j.get("status").and_then(Json::text), Some("digits_not_reached"));
    let d = j.get("digits").unwrap();
    assert_eq!(d.get("limited_by").and_then(Json::text), Some("triangle6"));
    assert_eq!((d.get("requested_digits").and_then(Json::number), d.get("reached_digits").and_then(Json::number)), (Some(30.0), Some(21.0)));
    assert!(j.get("finite").is_none() && d.get("sums").is_none());
}

/// What is not JSON or not a request is refused with the place or the entry that is wrong.
#[test]
fn bad_input_names_the_fault() {
    let good = request(&quoted(line()), "");
    let end = good.len() - 1;
    for (text, reason) in [
        (String::new(), "empty".to_string()), (" \n".into(), "empty".into()), (good[..end].into(), format!("expected , or }} at byte {end}")), (good.replacen(':', "", 1), "expected : at byte 10".into()),
        ("[]".into(), "must be a JSON object".into()), (good.replace("\"173.3\"", "[1]"), "top_mass is not a number".into()), (good.replace("\"173.3\"", "\"heavy\""), "top_mass: \"heavy\" is not a decimal number".into()),
        (request("5", ""), "point 1: five momenta".into()), (request("", ",\"n_light\":\"1\""), "n_light must be 1".into()), (request("", ",\"masss\":1"), "unknown entry masss".into()),
        (request("", ",\"digits\":8,\"digits\":8"), "second entry digits at byte".into()), (request("", ",\"digits\":8,\"digits\":null"), "second entry digits at byte".into()),
        (good.replace("\"points\":[", "\"points\":7,\"x\":["), "unknown entry x".into()), (request("", "").replace("[]", "7"), "points must be a list".into()), (request("", "").replace("points", "point"), "unknown entry point".into()),
    ] {
        let e = ask::read(&text, None).err().unwrap_or_else(|| panic!("accepted: {text}"));
        assert!(e.contains(&reason), "{e} instead of {reason}");
    }
}

/// The option of the program: twice it is refused, before the request is read.
#[test]
fn a_second_option_digits_is_refused() {
    use std::{io::Write, process::{Command, Stdio}};
    let run = |options: &[&str]| {
        let mut p = Command::new(env!("CARGO_BIN_EXE_quark-nl1")).args(options).stdin(Stdio::piped()).stdout(Stdio::piped()).stderr(Stdio::piped()).spawn().unwrap();
        // A refused option closes the pipe before the request is written, which is no error.
        if let Err(e) = p.stdin.take().unwrap().write_all(request("", "").as_bytes()) { assert_eq!(e.kind(), std::io::ErrorKind::BrokenPipe); }
        let o = p.wait_with_output().unwrap(); (o.status.code(), String::from_utf8(o.stdout).unwrap(), String::from_utf8(o.stderr).unwrap())
    };
    assert_eq!(run(&["--digits", "8"]), (Some(0), "[]\n".into(), String::new()));
    for second in ["8", "20"] { assert_eq!(run(&["--digits", "8", "--digits", second]), (Some(2), String::new(), "quark-nl1: second option --digits\n".into())); }
}

/// The table "What a number means in JSON and in Python" of README.md.
#[test]
fn numbers_and_strings_give_the_documented_event() {
    let event = |r: String| match ask::read(&r, None).unwrap().events.remove(0) { Ok(e) => e.line, Err(e) => panic!("{e}") };
    let good = request(&quoted(line()), "");
    let documented = include_str!("../README.md").split("\"points\":[\"").nth(1).unwrap().split('"').next().unwrap();
    for top in ["173.3", "\"173.3\"", "\"1.733e2\"", "\"1733/10\""] { for higgs in ["125", "125.0", "\"125\""] {
        assert_eq!(event(good.replace("\"173.3\"", top).replace("\"125\"", higgs)), documented);
    } }
    // Momenta: an integer and an integral float are the same number, 173.3 and "173.3" are not. The tops keep their three-momenta.
    let energy = |m: f64, p: [f64; 3]| (m * m + p.iter().map(|x| x * x).sum::<f64>()).sqrt();
    let (e3, e4, e5) = (energy(173.3, [173.3, 0.0, 240.0]), energy(173.3, [-150.0, 120.0, -300.0]), energy(125.0, [150.0 - 173.3, -120.0, 60.0]));
    let beam = (e3 + e4 + e5) / 2.0;
    let momenta = |px: &str| request(&format!("[[{beam:?},0,0,{beam:?}],[{beam:?},0,0,-{beam:?}],[{e3:?},{px},0,240],[{e4:?},-150,120,-300],[{e5:?},{:?},-120,60]]", 150.0 - 173.3), "");
    let (double, text, fraction, sixteen) = (event(momenta("173.3")), event(momenta("\"173.3\"")), event(momenta("\"1733/10\"")), event(momenta("173.30000000000001")));
    assert!(double != text && text == fraction && double == sixteen);
    let s = |l: &str| { let (a, b) = l.split(' ').nth(1).unwrap().split_once('/').unwrap(); number(a) / number(b) };
    assert!((s(&double) / s(&text) - 1.0).abs() < 1e-14);
    assert!(ask::read(&momenta("173.300000000000000"), None).err().unwrap().contains("173.300000000000000 has more digits than a double"));
    // digits: 16 and 16.0 are the same JSON number.
    for (d, ok) in [("16", true), ("16.0", true), ("\"16\"", false), ("16.5", false), ("true", false)] {
        let r = ask::read(&request("", &format!(",\"digits\":{d}")), None);
        assert!(if ok { r.unwrap().digits == Some(16) } else { r.is_err() }, "{d}");
    }
}
