//! qqlive-finalize command line. Results on stdout (compact JSON), diagnostics on stderr, exit 0 on success and
//! 2 on any invalid input, refusal or failure. Options are not accepted; argument counts are exact.
//! The command line reads files, so every lower record it sees is an OFFLINE record: it is labelled untrusted.
//! The production path (a fresh bound lower callback) is the library API (`finalize_fresh`, `finalize_groups_fresh`).
use qqlive_finalize::{check_untrusted_offline, finalize_untrusted_offline, q::Q, refcheck};
use std::process::ExitCode;

const USAGE: &str = "usage:
  qqlive-finalize finalize-untrusted-offline EVENT_FILE LOWER_FILE PACKET_FILE x8   offline qqlive-lower/1 record + the 8 role packets
  qqlive-finalize check-untrusted-offline EVENT_FILE LOWER_FILE                    strict qqlive-lower/1 intake report (offline record)
  qqlive-finalize structural-zero LABEL VALUE UNC [PROVENANCE]                     typed structural-zero check (decimal strings; UNC may be 'null';
                                                                                   PROVENANCE is an unverified claim, accepted only if it
                                                                                   contains an ASCII letter or digit, else reported as absent)";

fn read(p: &str) -> Result<String, String> {
    let b = std::fs::read(p).map_err(|e| format!("cannot read {p}: {e}"))?;
    String::from_utf8(b).map_err(|_| format!("{p}: not UTF-8"))
}

fn dec(s: &str, what: &str) -> Result<Option<Q>, String> {
    if s == "null" {
        return Ok(None);
    }
    qqlive_core::util::parse_decimal_strict(s).map(|(q, _)| Some(q)).map_err(|e| format!("{what}: {e}"))
}

fn run(a: &[String]) -> Result<String, String> {
    let cmd = a.first().map(String::as_str).ok_or("missing command")?;
    match cmd {
        "finalize-untrusted-offline" => {
            if a.len() != 11 {
                return Err("finalize-untrusted-offline needs EVENT_FILE LOWER_FILE and exactly 8 PACKET_FILEs".into());
            }
            let ev = read(&a[1])?;
            let lo = read(&a[2])?;
            let ps: Vec<String> = a[3..].iter().map(|p| read(p)).collect::<Result<_, _>>()?;
            let pr: Vec<&str> = ps.iter().map(String::as_str).collect();
            finalize_untrusted_offline(&ev, &pr, &lo).and_then(|f| serde_json::to_string(&f.json).map_err(|e| e.to_string()))
        }
        "check-untrusted-offline" => {
            if a.len() != 3 {
                return Err("check-untrusted-offline needs EVENT_FILE LOWER_FILE".into());
            }
            check_untrusted_offline(&read(&a[1])?, &read(&a[2])?)
        }
        "structural-zero" => {
            if a.len() != 4 && a.len() != 5 {
                return Err("structural-zero needs LABEL VALUE UNC [PROVENANCE]".into());
            }
            let v = dec(&a[2], "VALUE")?.ok_or("VALUE must not be null")?;
            let u = dec(&a[3], "UNC")?;
            if u.as_ref().is_some_and(|x| x.is_negative()) {
                return Err("UNC must be >= 0".into());
            }
            let r = refcheck::structural_zero(&a[1], Some(&v), u.as_ref(), a.get(4).map(String::as_str));
            Ok(r.to_json().to_string())
        }
        _ => Err(format!("unknown command {cmd:?}")),
    }
}

fn main() -> ExitCode {
    // arguments that are not valid UTF-8 are refused (exit 2), never a panic
    let a: Result<Vec<String>, String> =
        std::env::args_os().skip(1).enumerate().map(|(i, x)| x.into_string().map_err(|_| format!("argument {} is not valid UTF-8", i + 1))).collect();
    match a.and_then(|a| run(&a)) {
        Ok(s) => {
            println!("{s}");
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("qqlive-finalize: {e}\n{USAGE}");
            ExitCode::from(2)
        }
    }
}
