//! The program as a user runs it: exit codes, JSON fields, refusals.
use oneloop_live::json::Json;
use std::io::Write;
use std::process::{Command, Stdio};

fn run(input: &str, options: &[&str]) -> (i32, String, String) {
    let mut p = Command::new(env!("CARGO_BIN_EXE_oneloop-live")).args(options).stdin(Stdio::piped()).stdout(Stdio::piped()).stderr(Stdio::piped()).spawn().unwrap();
    p.stdin.take().unwrap().write_all(input.as_bytes()).unwrap();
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
    assert_eq!(run(&good, &["--quick"]).0, 2);
    let (code, out, _) = run(&good, &["--table"]);
    assert!(out.contains("ward_gluon_1") && !out.contains("SWITCHED OFF"));
    // Without the exact relations: allowed, and said.
    assert!(run(&good, &["--table", "--no-relations"]).1.contains("SWITCHED OFF"));
    let j = Json::parse(&run(&good, &["--no-relations"]).1).unwrap();
    assert!(matches!(j.list().unwrap()[0].get("diagnostics").unwrap().get("relations_checked").unwrap(), Json::Bool(false)));
    assert!(code == 0 && out.contains("renormalized"));
}
