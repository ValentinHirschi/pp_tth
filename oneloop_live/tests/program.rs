//! The program as a user runs it: exit codes, JSON fields, refusals.
use oneloop_live::json::Json;
use std::io::Write;
use std::process::{Command, Stdio};

fn run(input: &str, options: &[&str]) -> (i32, String, String) {
    let mut p = Command::new(env!("CARGO_BIN_EXE_oneloop-live")).args(options).stdin(Stdio::piped()).stdout(Stdio::piped()).stderr(Stdio::piped()).spawn().unwrap();
    // An option can be refused before the request is read: then the pipe is closed, which is no error.
    if let Err(e) = p.stdin.take().unwrap().write_all(input.as_bytes()) { assert_eq!(e.kind(), std::io::ErrorKind::BrokenPipe); }
    let o = p.wait_with_output().unwrap();
    (o.status.code().unwrap(), String::from_utf8(o.stdout).unwrap(), String::from_utf8(o.stderr).unwrap())
}
/// First event of the MadLoop tables.
const EVENT: &str = "[[250.0,0.0,0.0,250.0],[250.0,0.0,0.0,-250.0],[175.2342697698334,-4.433226676655815,-23.77594657580581,9.445113415123416],[181.81135502226388,-35.12091059704763,-0.08258223783436236,42.29649671119161],[142.95437520790279,39.55413727370344,23.85852881364017,-51.74161012631501]]";
const PLANE: &str = "{\"momenta\":[[300.0,0,0,300.0],[300.0,0,0,-300.0],[200.0,100.0,0,0],[200.0,-100.0,0,0],[200.0,0,0,0]]}";
fn request(channel: &str, order: i32, points: &str) -> String {
    format!("{{\"channel\":\"{channel}\",\"contribution\":\"full_virtual\",\"top_mass\":173.3,\"higgs_mass\":125.0,\"mu_squared\":1.0,\"n_light\":5,\"last_epsilon_power\":{order},\"points\":[{points}]}}")
}

#[test]
fn results_and_fields() {
    for (channel, colours, order) in [("qqbar", 2, 0), ("gg", 3, 1)] {
        let (code, out, err) = run(&request(channel, order, EVENT), &[]);
        assert_eq!((code, err.as_str()), (0, ""));
        let j = Json::parse(&out).unwrap();
        let x = &j.list().unwrap()[0];
        let orders = order as usize + 3;
        assert_eq!(x.get("epsilon_powers").unwrap().list().unwrap().len(), orders);
        let h = x.get("helicities").unwrap().list().unwrap();
        assert_eq!(h.len(), 16);
        for q in ["bare", "renormalized", "hard", "light_bare", "light_renormalized"] {
            assert_eq!(x.get(&format!("{q}_interference")).unwrap().list().unwrap().len(), orders);
            for h in h {
                let a = h.get(&format!("{q}_amplitudes")).unwrap().list().unwrap();
                let e = h.get(&format!("{q}_abs_error")).unwrap().list().unwrap();
                assert!(a.len() == orders && e.len() == orders);
                assert!(a.iter().chain(e).all(|v| v.list().unwrap().len() == colours));
            }
        }
        // Finite part of MadLoop at this event, moved to exp(-gamma e): minus pi^2/12 times the double pole.
        let (ren, double) = if channel == "gg" { (-1.4247402302530687e-02, -2.0860058101801230e-04) } else { (-4.5706396161345102e-03, -5.2475471064913532e-05) };
        let want = ren - std::f64::consts::PI.powi(2) / 12.0 * double;
        let got = x.get("renormalized_interference").unwrap().list().unwrap()[2].get("re").unwrap().number().unwrap();
        assert!((got / want - 1.0).abs() < 1e-11, "{got} {want}");
    }
}

#[test]
fn refusals_and_bad_requests() {
    let two = format!("{EVENT},{PLANE}");
    let (code, out, err) = run(&request("gg", 0, &two), &["--summed"]);
    assert_eq!(code, 3, "{out}");
    assert!(err.contains("1 of 2"));
    let j = Json::parse(&out).unwrap();
    let l = j.list().unwrap();
    assert_eq!(l[0].get("status").unwrap().text(), Some("ok"));
    assert_eq!(l[1].get("status").unwrap().text(), Some("refused"));
    assert!(!l[1].get("reason").unwrap().text().unwrap().is_empty());
    let good = request("gg", 0, EVENT);
    for bad in ["", "{", "[]", &good.replace("\"n_light\":5", "\"n_light\":6"), &good.replace("173.3", "\"x\""), &good.replace("full_virtual", "two_loop"), &good.replace("\"gg\"", "\"qg\""), &good.replace("n_light", "nlight"), &good.replace("250.0,0.0,", "250.0,")] {
        let (code, out, err) = run(bad, &[]);
        assert!(code == 2 && out.is_empty() && !err.is_empty(), "{bad}: {code} {err}");
    }
    // Digits asked for at the wrong place are not lost.
    let lost = request("gg", 0, &format!("{{\"momenta\":{EVENT},\"digits\":30}}"));
    assert_eq!(run(&lost, &[]), (2, String::new(), "oneloop-live: point 1: digits belongs beside points, not inside a point\n".into()));
    // Nor is any other name in a point. `digits` null and a point without names are as before.
    let object = |more: &str| format!("{{\"momenta\":{EVENT}{more}}}");
    for (points, reason) in [
        (object(",\"Digits\":30"), "point 1: unknown entry Digits"), (object(",\"options\":{\"digits\":30}"), "point 1: unknown entry options"),
        (object(",\"remark\":\"x\""), "point 1: unknown entry remark"), (format!("{},{}", object(""), object(",\"digit\":30")), "point 2: unknown entry digit"),
    ] {
        assert_eq!(run(&request("qqbar", 0, &points), &[]), (2, String::new(), format!("oneloop-live: {reason}\n")));
    }
    for point in [EVENT.to_string(), object(""), object(",\"digits\":null")] {
        let (code, out, err) = run(&request("qqbar", 0, &point), &["--summed"]);
        assert!(code == 0 && err.is_empty() && out.contains("\"status\":\"ok\""), "{point}: {code} {err}");
    }
    assert_eq!(run(&good, &["--quick"]).0, 2);
    let (code, out, _) = run(&good, &["--table"]);
    assert!(out.contains("ward_gluon_1") && !out.contains("SWITCHED OFF"));
    // Without the exact relations: allowed, and said.
    assert!(run(&good, &["--table", "--no-relations"]).1.contains("SWITCHED OFF"));
    let j = Json::parse(&run(&good, &["--no-relations"]).1).unwrap();
    assert!(matches!(j.list().unwrap()[0].get("diagnostics").unwrap().get("relations_checked").unwrap(), Json::Bool(false)));
    assert!(code == 0 && out.contains("renormalized"));
}

/// `--digits`, the event line and their exit codes.
#[test]
fn digits_and_event_line() {
    let line = "NL1v1 36000000/3003289 -276357/50000 -158649/100000 -158287/100000 -100881/20000 1";
    let ask = |points: &str| format!("{{\"channel\":\"qqbar\",\"contribution\":\"full_virtual\",\"top_mass\":\"173.3\",\"higgs_mass\":\"125\",\"mu_squared\":\"30625\",\"n_light\":5,\"points\":[{points}]}}");
    let (code, out, err) = run(&ask(&format!("\"{line}\"")), &["--digits", "20"]);
    assert_eq!((code, err.as_str()), (0, ""));
    let j = Json::parse(&out).unwrap();
    let d = j.list().unwrap()[0].get("digits").unwrap().clone();
    assert!(d.get("reached_digits").unwrap().number().unwrap() >= 20.0);
    // The event that is printed gives the same line again, to the digits that are printed.
    let p = { let mut s = String::new(); d.get("event_used").unwrap().get("momenta").unwrap().write(&mut s); s };
    let (code, out, _) = run(&ask(&p), &["event-line", "--decimals", "25"]);
    assert_eq!(code, 0);
    assert_eq!(out.trim().split(' ').collect::<Vec<_>>()[2..], line.split(' ').collect::<Vec<_>>()[2..]);
    for (options, reason) in [(vec!["--digits", "300"], "zeta(5)"), (vec!["--digits", "x"], "whole number"), (vec!["--digits"], "whole number"), (vec!["--digits", "20", "--fine"], "not together"), (vec!["--decimals", "5"], "belongs")] {
        let (code, out, err) = run(&ask(&p), &options);
        assert!(code == 2 && out.is_empty() && err.contains(reason), "{options:?}: {code} {err}");
    }
    // Without digits a decimal string is refused as before.
    assert_eq!(run(&ask(&p), &[]).0, 2);
}
