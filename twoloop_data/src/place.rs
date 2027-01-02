//! Where the data lie, and how a file is put there.
use crate::error::{Error, Result, at, data};
use std::io::Write;
use std::path::{Component, Path, PathBuf};

/// Names the folder of the data.
pub const VARIABLE: &str = "PP_TTH_DATA_DIR";

/// `chosen`, else `$PP_TTH_DATA_DIR`, else `$XDG_DATA_HOME/pp_tth`, else
/// `~/.local/share/pp_tth`.
pub fn directory(chosen: Option<&Path>) -> Result<PathBuf> {
    let variable = |name: &str| std::env::var_os(name).filter(|v| !v.is_empty()).map(PathBuf::from);
    chosen
        .map(Path::to_owned)
        .or_else(|| variable(VARIABLE))
        .or_else(|| variable("XDG_DATA_HOME").map(|d| d.join("pp_tth")))
        .or_else(|| variable("HOME").map(|d| d.join(".local/share/pp_tth")))
        .ok_or_else(|| Error::Input(format!("no place for the data: set {VARIABLE}")))
}

/// Refuses a path that leaves the folder or belongs to the user's own nodes.
pub(crate) fn inside(path: &str) -> Result<()> {
    let plain = !path.is_empty()
        && !path.contains('\\')
        && Path::new(path).components().all(|c| matches!(c, Component::Normal(_)))
        && !path.starts_with('.')
        && path != "nodes/grown"
        && !path.starts_with("nodes/grown/");
    if plain { Ok(()) } else { Err(data(format!("{path:?} is no path of the data folder"))) }
}

/// Writes beside the place, syncs, then renames: there is never half a file.
pub fn write_whole(path: &Path, bytes: &[u8]) -> Result<()> {
    let folder = path.parent().ok_or_else(|| Error::Input(format!("{}: no folder", path.display())))?;
    std::fs::create_dir_all(folder).map_err(at(folder))?;
    let name = path.file_name().unwrap_or_default().to_string_lossy();
    let beside = folder.join(format!(".{name}.{}", std::process::id()));
    let write = || {
        let mut file = std::fs::File::create(&beside)?;
        file.write_all(bytes)?;
        file.sync_all()?;
        std::fs::rename(&beside, path)
    };
    write().map_err(|e| {
        let _ = std::fs::remove_file(&beside);
        at(path)(e)
    })
}

/// [`write_whole`]; the bytes are packed if the name ends in `.zst`.
pub fn write(path: &Path, bytes: &[u8]) -> Result<()> {
    if path.extension().is_some_and(|e| e == "zst") {
        write_whole(path, &zstd::encode_all(bytes, 3).map_err(at(path))?)
    } else {
        write_whole(path, bytes)
    }
}

/// Reads a file of the folder; `.zst` is unpacked.
pub fn read(path: &Path) -> Result<Vec<u8>> {
    let bytes = std::fs::read(path).map_err(at(path))?;
    if path.extension().is_some_and(|e| e == "zst") { zstd::decode_all(&bytes[..]).map_err(at(path)) } else { Ok(bytes) }
}
