use pp_tth::calculator::LightQuarkCalculator;
use pp_tth::families::Channel;
use pp_tth::kinematics::PhaseSpacePoint;
use pp_tth::renormalization::born_and_poles;
use serde::{Deserialize, Serialize};

#[derive(Deserialize, Default)]
#[serde(rename_all = "snake_case")]
enum Contribution {
    #[default]
    LightQuark,
    BornAndPoles,
}

fn quark_channel() -> Channel {
    Channel::Qqbar
}

use std::io::{self, BufWriter, Write};

#[derive(Deserialize)]
struct Request {
    #[serde(default = "quark_channel")]
    channel: Channel,
    #[serde(default)]
    contribution: Contribution,
    top_mass: f64,
    higgs_mass: f64,
    mu_squared: f64,
    n_light: u32,
    boundary_cache: Option<std::path::PathBuf>,
    points: Vec<[[f64; 4]; 5]>,
}

fn run() -> Result<(), String> {
    let request: Request = serde_json::from_reader(io::stdin().lock())
        .map_err(|e| format!("invalid input JSON: {e}"))?;
    let points = request
        .points
        .into_iter()
        .enumerate()
        .map(|(i, p)| {
            PhaseSpacePoint::new(p, request.top_mass, request.higgs_mass)
                .map_err(|e| format!("point {}: {e}", i + 1))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mu_squared = request.mu_squared;
    if !(mu_squared.is_finite() && mu_squared > 0.) {
        return Err("μ² must be finite and positive".into());
    }
    if points.is_empty() {
        return writeln!(io::stdout().lock(), "[]").map_err(|e| e.to_string());
    }
    let n_light = request.n_light;
    match request.contribution {
        Contribution::BornAndPoles => write_batch(&points, |point| {
            born_and_poles(request.channel, point, mu_squared, n_light)
        }),
        Contribution::LightQuark => {
            let calc = match request.boundary_cache {
                Some(directory) => LightQuarkCalculator::with_cache(&directory)?,
                None => LightQuarkCalculator::new()?,
            };
            match request.channel {
                Channel::Qqbar => write_batch(&points, |p| calc.evaluate(p, mu_squared, n_light)),
                Channel::Gg => write_batch(&points, |p| calc.evaluate_gg(p, mu_squared, n_light)),
            }
        }
    }
}

fn write_batch<T: Serialize>(
    points: &[PhaseSpacePoint],
    evaluate: impl Fn(&PhaseSpacePoint) -> Result<T, String>,
) -> Result<(), String> {
    let results = points
        .iter()
        .enumerate()
        .map(|(i, p)| evaluate(p).map_err(|e| format!("point {}: {e}", i + 1)))
        .collect::<Result<Vec<T>, String>>()?;
    let mut out = BufWriter::new(io::stdout().lock());
    serde_json::to_writer(&mut out, &results).map_err(|e| e.to_string())?;
    writeln!(out)
        .and_then(|()| out.flush())
        .map_err(|e| e.to_string())
}

fn main() -> std::process::ExitCode {
    if let Some(arg) = std::env::args_os().nth(1) {
        if arg == "--help" || arg == "-h" {
            println!(
                "pp_tth reads a JSON batch on stdin and writes one result per point as a JSON array.\nRequired fields: top_mass, higgs_mass, mu_squared, n_light, points.\nEach point lists (E,px,py,pz) for the two incoming beams, top, antitop and Higgs in GeV.\nOptional fields: channel (qqbar or gg), contribution (light_quark or born_and_poles), boundary_cache (directory)."
            );
            return std::process::ExitCode::SUCCESS;
        }
        eprintln!("unrecognized argument {arg:?}; use --help");
        return std::process::ExitCode::FAILURE;
    }
    // Symbolica can print its startup banner on stdout. Keep the JSON stream
    // machine-readable without mutating the environment of a running process.
    if std::env::var_os("SYMBOLICA_HIDE_BANNER").is_none() {
        let status = std::env::current_exe().and_then(|exe| {
            std::process::Command::new(exe)
                .args(std::env::args_os().skip(1))
                .env("SYMBOLICA_HIDE_BANNER", "1")
                .status()
        });
        return match status {
            Ok(code) if code.success() => std::process::ExitCode::SUCCESS,
            Ok(_) => std::process::ExitCode::FAILURE,
            Err(e) => {
                eprintln!("{e}");
                std::process::ExitCode::FAILURE
            }
        };
    }
    match run() {
        Ok(()) => std::process::ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("{e}");
            std::process::ExitCode::FAILURE
        }
    }
}
