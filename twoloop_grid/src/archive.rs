//! One file with many nodes: pack and install.
//!
//! A plain tar (the blocks of the nodes are compressed already): `GRID.json` first, then
//! `nodes/NAME.node`. The same nodes give the same bytes. An archive can come from anywhere, so
//! nothing of it is believed: names, sizes, every digest are tested before a file gets its place.
use crate::error::{Error, Result, io};
use crate::node::{is_name, verify};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};

const FORMAT: &str = "pp_tth-grid-1";
const INDEX: &str = "GRID.json";
/// A node has less than 0.1 GB today.
const LARGEST_NODE: u64 = 1 << 30;
const LARGEST_INDEX: u64 = 1 << 24;
const MOST_NODES: usize = 100_000;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Index {
    pub format: String,
    pub description: String,
    /// Bytes and BLAKE3 of every node, by name.
    pub nodes: BTreeMap<String, (u64, String)>,
}

/// What an installation did.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Installed {
    pub added: Vec<String>,
    /// The same file was there already.
    pub present: Vec<String>,
}

fn digest(path: &Path) -> Result<(u64, String)> {
    let mut hasher = blake3::Hasher::new();
    let mut file = File::open(path).map_err(io(path.display()))?;
    let bytes = std::io::copy(&mut file, &mut hasher).map_err(io(path.display()))?;
    Ok((bytes, hasher.finalize().to_hex().to_string()))
}

/// Writes `nodes` into the new archive `output`. Every block of every node is tested first.
pub fn pack(nodes: &[PathBuf], description: &str, output: &Path) -> Result<Index> {
    let mut files = BTreeMap::new();
    let mut index = Index { format: FORMAT.into(), description: description.into(), nodes: BTreeMap::new() };
    for path in nodes {
        let head = verify(path)?;
        if files.insert(head.name.clone(), path).is_some() {
            return Err(Error::Data(format!("two nodes have the name {}", head.name)));
        }
        index.nodes.insert(head.name, digest(path)?);
    }
    if files.is_empty() {
        return Err(Error::Data("no nodes to pack".into()));
    }
    fresh(output, |file| {
        let mut tar = tar::Builder::new(file);
        let mut add = |name: &str, size: u64, data: &mut dyn Read| {
            let mut header = tar::Header::new_ustar();
            header.set_size(size);
            header.set_mode(0o644);
            header.set_entry_type(tar::EntryType::Regular);
            tar.append_data(&mut header, name, data)
        };
        let text = serde_json::to_vec_pretty(&index).expect("an index is JSON");
        add(INDEX, text.len() as u64, &mut text.as_slice())?;
        for (name, path) in &files {
            add(&format!("nodes/{name}.node"), index.nodes[name].0, &mut File::open(path)?)?;
        }
        tar.into_inner().map(|_| ())
    })?;
    Ok(index)
}

/// Writes a new file beside its place and gives it its name when it is complete. A file that
/// exists is never replaced.
fn fresh(path: &Path, write: impl FnOnce(&mut File) -> std::io::Result<()>) -> Result<()> {
    let name = path.file_name().ok_or_else(|| Error::Data(format!("{}: no name of a file", path.display())))?;
    let part = path.with_file_name(format!(".{}.part-{}", name.to_string_lossy(), std::process::id()));
    let go = || {
        let mut file = File::options().write(true).create_new(true).open(&part)?;
        write(&mut file)?;
        file.sync_all()?;
        // A link fails if the name exists, a rename would replace it.
        fs::hard_link(&part, path)
    };
    let done = go();
    let _ = fs::remove_file(&part);
    done.map_err(io(path.display()))
}

/// Adds a node file under its name to `folder`, which is made if need be: the end of a run that
/// lets the grid grow. `write` fills the file; it is tested before it gets its name.
pub fn add(folder: &Path, name: &str, write: impl FnOnce(&mut File) -> std::io::Result<()>) -> Result<PathBuf> {
    if !is_name(name) {
        return Err(Error::Data(format!("{name:?} is no name for a node")));
    }
    fs::create_dir_all(folder).map_err(io(folder.display()))?;
    let hold = Holding::new(folder)?;
    let first = hold.0.join(format!("{name}.node"));
    File::options().write(true).create_new(true).open(&first).and_then(|mut f| write(&mut f).and_then(|()| f.sync_all())).map_err(io(first.display()))?;
    verify(&first)?;
    let place = folder.join(format!("{name}.node"));
    fs::hard_link(&first, &place).map_err(io(place.display()))?;
    Ok(place)
}

/// A folder of our own beside the nodes that goes away with this value.
struct Holding(PathBuf);

impl Holding {
    fn new(folder: &Path) -> Result<Self> {
        for number in 0..1000 {
            let path = folder.join(format!(".incoming-{}-{number}", std::process::id()));
            match fs::create_dir(&path) {
                Ok(()) => return Ok(Self(path)),
                Err(why) if why.kind() == std::io::ErrorKind::AlreadyExists => {}
                Err(why) => return Err(Error::Io(path.display().to_string(), why)),
            }
        }
        Err(Error::Data(format!("{}: too many unfinished installations", folder.display())))
    }
}

impl Drop for Holding {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// Installs an archive into `folder`. All nodes are unpacked beside it and tested; only if every
/// one is good do they get their places. A node of the same name with other content is refused.
pub fn install(archive: &Path, folder: &Path) -> Result<Installed> {
    let name = archive.display();
    let bad = |why: String| Error::Data(format!("{name}: {why}"));
    fs::create_dir_all(folder).map_err(io(folder.display()))?;
    let hold = Holding::new(folder)?;
    let mut tar = tar::Archive::new(File::open(archive).map_err(io(&name))?);
    let mut index: Option<Index> = None;
    let mut seen = Vec::new();
    for entry in tar.entries().map_err(io(&name))? {
        let mut entry = entry.map_err(io(&name))?;
        if entry.header().entry_type() != tar::EntryType::Regular {
            return Err(bad("holds something that is no plain file".into()));
        }
        let path = String::from_utf8(entry.path_bytes().into_owned()).map_err(|_| bad("a name is no text".into()))?;
        let size = entry.size();
        let Some(index) = &index else {
            if path != INDEX || size > LARGEST_INDEX {
                return Err(bad(format!("does not begin with {INDEX}")));
            }
            let read: Index = serde_json::from_reader(&mut entry).map_err(|e| bad(format!("{INDEX}: {e}")))?;
            if read.format != FORMAT || read.nodes.len() > MOST_NODES || !read.nodes.keys().all(|n| is_name(n)) {
                return Err(bad(format!("{INDEX} is not of the format {FORMAT}")));
            }
            index = Some(read);
            continue;
        };
        let node = path.strip_prefix("nodes/").and_then(|p| p.strip_suffix(".node")).filter(|n| is_name(n));
        let Some((node, (bytes, sum))) = node.and_then(|n| index.nodes.get_key_value(n)) else {
            return Err(bad(format!("{path:?} is not in its index")));
        };
        if seen.contains(node) || size != *bytes || size > LARGEST_NODE {
            return Err(bad(format!("{path} is there twice or has another size than the index says")));
        }
        let place = hold.0.join(format!("{node}.node"));
        let mut file = File::options().write(true).create_new(true).open(&place).map_err(io(place.display()))?;
        std::io::copy(&mut entry, &mut file).and_then(|_| file.flush()).and_then(|()| file.sync_all()).map_err(io(place.display()))?;
        if digest(&place)?.1 != *sum {
            return Err(bad(format!("{path} does not agree with its digest")));
        }
        verify(&place)?;
        seen.push(node.clone());
    }
    let index = index.ok_or_else(|| bad("is empty".into()))?;
    if let Some(missing) = index.nodes.keys().find(|n| !seen.contains(n)) {
        return Err(bad(format!("the node {missing} is missing")));
    }
    let mut done = Installed::default();
    for (node, sum) in &index.nodes {
        let place = folder.join(format!("{node}.node"));
        if !place.exists() {
            done.added.push(node.clone());
        } else if digest(&place)? == *sum {
            done.present.push(node.clone());
        } else {
            return Err(Error::Data(format!("{}: another node of this name is installed", place.display())));
        }
    }
    for node in &done.added {
        let file = format!("{node}.node");
        fs::hard_link(hold.0.join(&file), folder.join(&file)).map_err(io(folder.join(&file).display()))?;
    }
    Ok(done)
}
