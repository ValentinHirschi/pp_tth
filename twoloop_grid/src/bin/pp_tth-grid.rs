//! `pp_tth-grid status FOLDER.. | verify FILE.. | pack OUTPUT DESCRIPTION NODE.. | install ARCHIVE FOLDER`
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use twoloop_grid::{Grid, Result, archive, point, verify};

fn run(arguments: &[String]) -> Result<bool> {
    match arguments {
        [command, folders @ ..] if command == "status" && !folders.is_empty() => {
            let folders: Vec<&Path> = folders.iter().map(Path::new).collect();
            let grid = Grid::open(&folders)?;
            println!("{:<24} {:>5} {:>8} {:>5} {:>7}  s12 t13 t14 t23 t24 over m_t^2", "node", "ways", "GB", "hops", "digits");
            for node in grid.nodes() {
                let bytes: u64 = node.ways.iter().map(|w| w.bytes).sum();
                let hops = node.ways.iter().map(|w| w.hops).max().unwrap_or(0);
                let digits = node.ways.iter().map(|w| w.digits).fold(f64::INFINITY, f64::min);
                let point = point(node)?.map(|x| format!("{x:.4}")).join(" ");
                println!("{:<24} {:>5} {:>8.3} {hops:>5} {digits:>7.1}  {point}", node.name, node.ways.len(), bytes as f64 / 1e9);
            }
            for why in &grid.damaged {
                println!("left out: {why}");
            }
            Ok(grid.damaged.is_empty())
        }
        [command, files @ ..] if command == "verify" && !files.is_empty() => {
            for file in files {
                let head = verify(Path::new(file))?;
                println!("{file}: good, {} ways", head.ways.len());
            }
            Ok(true)
        }
        [command, output, description, nodes @ ..] if command == "pack" => {
            let nodes: Vec<PathBuf> = nodes.iter().map(PathBuf::from).collect();
            let index = archive::pack(&nodes, description, Path::new(output))?;
            println!("{output}: {} nodes", index.nodes.len());
            Ok(true)
        }
        [command, file, folder] if command == "install" => {
            let done = archive::install(Path::new(file), Path::new(folder))?;
            println!("{} nodes added, {} were there", done.added.len(), done.present.len());
            Ok(true)
        }
        _ => {
            eprintln!("pp_tth-grid status FOLDER.. | verify FILE.. | pack OUTPUT DESCRIPTION NODE.. | install ARCHIVE FOLDER");
            Ok(false)
        }
    }
}

fn main() -> ExitCode {
    let arguments: Vec<String> = std::env::args().skip(1).collect();
    match run(&arguments) {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::from(2),
        Err(why) => {
            eprintln!("{why}");
            ExitCode::FAILURE
        }
    }
}
