//! The commands `pp_tth data …`.
use crate::error::{Error, Result};
use crate::install::{self, Release};
use crate::place;
use std::path::{Path, PathBuf};

pub const HELP: &str = "\
pp_tth data COMMAND: the stored data for two-loop amplitudes at any point

  fetch [PART...]     download and install; without names all parts of the channel
  install FILE        install a part downloaded by hand
  status              what lies where
  verify              check size and SHA-256 of every file and every stored point
  pack FOLDER PART OUTPUT FILE...   make the tar file of a part (for a release)

  --dir FOLDER        default: $PP_TTH_DATA_DIR, else $XDG_DATA_HOME/pp_tth,
                      else ~/.local/share/pp_tth
  --channel gg|qqbar  fetch: only what this channel needs
  --url ADDRESS       fetch: folder of another copy of the release, on the web or on this machine
  --release FILE      another list of parts than the one of this version; a folder given with
                      --url that has a release-list.json brings its own
  --sha256 DIGEST     install: what the file must have
  --deep              verify: also unpack every file
  --json              status, fetch, install: print JSON

An interrupted download goes on where it stopped. Files are checked before they are put in
place. Points that you added yourself (nodes/grown) are never changed.";

/// Runs one command. Returns false if `verify` found a problem.
pub fn run(arguments: impl IntoIterator<Item = String>) -> Result<bool> {
    let mut words = vec![];
    let (mut dir, mut channel, mut url, mut list, mut sha256) = (None, None, None, None, None);
    let (mut deep, mut json) = (false, false);
    let mut arguments = arguments.into_iter();
    while let Some(a) = arguments.next() {
        let slot = match a.as_str() {
            "--dir" => &mut dir,
            "--channel" => &mut channel,
            "--url" => &mut url,
            "--release" => &mut list,
            "--sha256" => &mut sha256,
            "--deep" => {
                deep = true;
                continue;
            }
            "--json" => {
                json = true;
                continue;
            }
            "--help" | "-h" => {
                println!("{HELP}");
                return Ok(true);
            }
            x if x.len() > 1 && x.starts_with('-') => return Err(Error::Input(format!("unknown option {x}; see --help"))),
            _ => {
                words.push(a);
                continue;
            }
        };
        *slot = Some(arguments.next().ok_or_else(|| Error::Input(format!("{a} needs a value")))?);
    }
    let own = url.as_ref().map(|u: &String| Path::new(u.strip_prefix("file://").unwrap_or(u)).join("release-list.json"));
    let list = list.or_else(|| own.filter(|f| f.is_file()).map(|f| f.to_string_lossy().into_owned()));
    let release = match list {
        Some(file) => Release::from_json(&std::fs::read_to_string(&file).map_err(|e| Error::Io(format!("{file}: {e}")))?)?,
        None => Release::known()?,
    };
    if let Some(c) = &channel
        && c != "gg"
        && c != "qqbar"
    {
        return Err(Error::Input(format!("channel {c:?}: gg or qqbar")));
    }
    let directory = place::directory(dir.map(PathBuf::from).as_deref())?;
    let say = |line: String| eprintln!("{line}");
    let words: Vec<&str> = words.iter().map(String::as_str).collect();
    match words[..] {
        ["fetch", ref names @ ..] => {
            let parts = if names.is_empty() {
                release.select(channel.as_deref())
            } else {
                let find = |n: &&str| release.parts.iter().find(|p| p.name == *n).ok_or_else(|| Error::Input(format!("no part {n}")));
                names.iter().map(find).collect::<Result<_>>()?
            };
            if parts.is_empty() {
                return Err(Error::Input("this version of pp_tth knows no published data yet".into()));
            }
            let done = install::fetch(&directory, &release, &parts, url.as_deref(), &say)?;
            if json {
                show(&done);
            } else {
                done.iter().for_each(|d| println!("{}: {} ({} files) in {}", d.part, d.action, d.files, directory.display()));
            }
        }
        ["install", file] => {
            let done = install::install(&directory, &release, file.as_ref(), sha256.as_deref(), &say)?;
            if json {
                show(&done);
            } else {
                println!("{}: {} ({} files) in {}", done.part, done.action, done.files, directory.display());
            }
        }
        ["status"] => {
            let status = install::status(&directory, &release)?;
            if json {
                show(&status);
            } else {
                println!("{}", status.directory.display());
                for p in &status.parts {
                    println!("  {:<18} {:<10} {:>6} files {:>8.1} MB  {}", p.part, p.state, p.files, p.bytes as f64 / 1e6, p.problem.as_ref().unwrap_or(&p.about));
                }
                println!("  stored points: {}", if status.nodes.is_empty() { "none".into() } else { status.nodes.join(", ") });
            }
        }
        ["verify"] => {
            let (files, problems) = install::verify(&directory, deep)?;
            problems.iter().for_each(|p| println!("problem: {p}"));
            println!("{}: {files} files checked, {} problems", directory.display(), problems.len());
            return Ok(problems.is_empty());
        }
        ["pack", folder, part, output, ref files @ ..] => {
            let files: Vec<String> = match files {
                ["-"] => std::io::read_to_string(std::io::stdin()).map_err(|e| Error::Io(e.to_string()))?.lines().map(str::to_owned).collect(),
                _ => files.iter().map(|f| f.to_string()).collect(),
            };
            show(&install::pack(folder.as_ref(), part, &files, output.as_ref())?);
        }
        _ => return Err(Error::Input(HELP.into())),
    }
    Ok(true)
}

fn show(value: &impl serde::Serialize) {
    println!("{}", serde_json::to_string_pretty(value).unwrap_or_default());
}
