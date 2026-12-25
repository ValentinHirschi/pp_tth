//! quark-nl1 [--digits N] [--rows] < request.json > result.json
//! quark-nl1 define
//!
//! Reads a request of the contribution `two_loop_light_finite` and writes one JSON object per event.
//! Exit code 0: all events evaluated; 2: bad request, nothing written; 3: at least one event refused; 4: at least one without the digits asked for.
use oneloop_live::json::Json;
use quark_nl1::{api, ask};
use std::io::{Read, Write};

const USAGE: &str = "quark-nl1 [--digits N] [--rows] < request.json    evaluate; --rows: all intermediate numbers as text instead of JSON\nquark-nl1 define                                  what the numbers are";

fn fail(m: impl std::fmt::Display) -> ! { eprintln!("quark-nl1: {m}"); std::process::exit(2) }

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (mut digits, mut rows, mut i) = (None, false, 0);
    while i < args.len() {
        match args[i].as_str() {
            "--help" | "-h" => { println!("{USAGE}"); return; }
            "define" if args.len() == 1 => { print!("{}", api::DEFINITION); return; }
            "--rows" => rows = true,
            "--digits" if digits.is_some() => fail("second option --digits"),
            "--digits" => { i += 1; digits = Some(args.get(i).and_then(|v| v.parse::<u32>().ok()).unwrap_or_else(|| fail(format!("--digits needs a whole number from 1 to {}", api::MAX_DIGITS)))); }
            x => fail(format!("unknown option {x}\n{USAGE}")),
        }
        i += 1;
    }
    let mut s = String::new();
    if let Err(e) = std::io::stdin().read_to_string(&mut s) { fail(e); }
    let (out, code) = ask::run(&s, digits, |i, x| if rows { print!("{}", text(i, x)) }).unwrap_or_else(|e| fail(e));
    if !rows { let mut s = String::new(); Json::List(out).write(&mut s); s.push('\n'); if std::io::stdout().write_all(s.as_bytes()).is_err() { std::process::exit(1); } }
    if code != 0 { eprintln!("quark-nl1: {}", if code == ask::REFUSED { "at least one event refused" } else { "the digits asked for were not reached" }); }
    std::process::exit(code)
}

fn text(i: usize, x: &Result<api::Answer, api::Refusal>) -> String {
    match x {
        Ok(a) => format!("event {}\n{}reached_digits {}\n", i + 1, a.record, a.reached),
        Err(e) => format!("event {}\n{}no result: {e}\n", i + 1, if let api::Refusal::NotReached { record, .. } = e { record.as_str() } else { "" }),
    }
}
