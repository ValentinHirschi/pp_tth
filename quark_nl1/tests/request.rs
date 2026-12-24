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
