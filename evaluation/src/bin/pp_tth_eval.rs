//! `pp_tth eval`, `pp_tth terms`, `pp_tth data`, `pp_tth licence`. Everything else goes to the program for one event, which reads JSON from
//! standard input; it is a program of its own because it is built with another version of Symbolica.
use evaluation::{command, licence};
use std::process::{Command, ExitCode};

/// The name under which `just dev-install-one-event` puts the program for one event next to this one.
const ONE_EVENT: &str = "pp_tth_one_event";

fn main() -> ExitCode {
    let arguments: Vec<String> = std::env::args_os().skip(1).map(|x| x.to_string_lossy().into_owned()).collect();
    let help = arguments.iter().any(|x| x == "--help" || x == "-h");
    match arguments.first().map(String::as_str) {
        Some("eval" | "terms" | "licence" | "--help" | "-h") if help => {
            print!("{}", command::HELP);
            ExitCode::SUCCESS
        }
        Some("eval" | "terms" | "data") => ExitCode::from(command::run(&arguments)),
        Some("licence") => {
            println!("{}", licence::status().summary);
            ExitCode::SUCCESS
        }
        Some(x) => {
            eprintln!("pp_tth: unknown subcommand {x:?}; see pp_tth --help");
            ExitCode::from(2)
        }
        None => one_event(),
    }
}

/// Without a subcommand: the other program, next to this one or in the search path.
fn one_event() -> ExitCode {
    let called = std::env::args_os().next().map(std::path::PathBuf::from);
    let beside = called.iter().chain(std::env::current_exe().iter()).filter_map(|p| p.parent().filter(|d| !d.as_os_str().is_empty()).map(|d| d.join(ONE_EVENT))).find(|p| p.exists());
    match Command::new(beside.unwrap_or_else(|| ONE_EVENT.into())).status() {
        Ok(status) => status.code().and_then(|c| u8::try_from(c).ok()).map_or(ExitCode::FAILURE, ExitCode::from),
        Err(e) => {
            eprintln!("pp_tth: without a subcommand the program {ONE_EVENT} reads JSON from standard input, but it cannot be started ({e}); `just dev-install-one-event` installs it. See pp_tth --help");
            ExitCode::FAILURE
        }
    }
}
