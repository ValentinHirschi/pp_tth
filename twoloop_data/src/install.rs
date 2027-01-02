//! The parts of a release: download, checks, installation.
//!
//! A part is one tar file with `index/PART.json`, which lists every other file of the part
//! with size and SHA-256. A download goes on where it stopped. A part is unpacked beside its
//! place, every file is checked, then the files are renamed into place and the index comes
//! last: a part without its index is not installed. `nodes/grown/` belongs to the user and
//! is never touched.
use crate::error::{Error, Result, at, data};
use crate::node::Node;
use crate::place::{inside, write_whole};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::collections::BTreeSet;
use std::fs::File;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::process::Command;

pub const INDEX_FORMAT: &str = "pp_tth-part-1";
pub const RELEASE_FORMAT: &str = "pp_tth-release-1";
const WORK: &str = ".work";

/// The parts that this version of the library knows.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Release {
    pub format: String,
    /// Name of the release, for the answers of the programs. Empty: none yet.
    #[serde(default)]
    pub version: String,
    /// Folder of the files, `http(s)://`, ends with `/`. Empty: not published yet.
    pub url: String,
    pub parts: Vec<Part>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Part {
    pub name: String,
    /// Name of the tar file.
    pub file: String,
    pub bytes: u64,
    pub sha256: String,
    /// SHA-256 of its index, by which an installed part is known again.
    pub index_sha256: String,
    /// Channels that need it, `gg` and `qqbar`; none: only on request.
    pub channels: Vec<String>,
    pub about: String,
}

impl Release {
    /// The list compiled into the library.
    pub fn known() -> Result<Self> {
        Self::from_json(include_str!("release.json"))
    }

    pub fn from_json(text: &str) -> Result<Self> {
        let release: Self = serde_json::from_str(text).map_err(|e| data(format!("list of the parts: {e}")))?;
        let good = release.format == RELEASE_FORMAT
            && release.parts.iter().all(|p| is_sha256(&p.sha256) && is_sha256(&p.index_sha256) && is_name(&p.name) && is_name(&p.file));
        if good { Ok(release) } else { Err(data("list of the parts: other format")) }
    }

    /// Parts for a channel, or all that some channel needs.
    pub fn select(&self, channel: Option<&str>) -> Vec<&Part> {
        self.parts.iter().filter(|p| channel.map_or(!p.channels.is_empty(), |c| p.channels.iter().any(|x| x == c))).collect()
    }
}

/// `index/PART.json`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Index {
    pub format: String,
    pub part: String,
    pub files: Vec<Entry>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Entry {
    pub path: String,
    pub bytes: u64,
    pub sha256: String,
    /// Size and SHA-256 after unpacking, for files that end with `.zst`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub unpacked: Option<(u64, String)>,
}

impl Index {
    fn from_bytes(bytes: &[u8]) -> Result<Self> {
        let index: Self = serde_json::from_slice(bytes).map_err(|e| data(format!("index of a part: {e}")))?;
        if index.format != INDEX_FORMAT || !is_name(&index.part) {
            return Err(data("index of a part: other format"));
        }
        let mut seen = BTreeSet::new();
        for f in &index.files {
            inside(&f.path)?;
            if f.path.starts_with("index/") || !is_sha256(&f.sha256) || !seen.insert(&f.path) {
                return Err(data(format!("index of {}: {:?}", index.part, f.path)));
            }
        }
        Ok(index)
    }

    /// The indexes of a folder by the name of the part, each with its SHA-256, or what is wrong
    /// with it. Beside `PART.json` lies `PART.sha256`, so that a changed index is seen too.
    pub(crate) fn all(directory: &Path) -> Result<Vec<(String, Result<(Self, String)>)>> {
        let folder = directory.join("index");
        let Ok(list) = std::fs::read_dir(&folder) else { return Ok(vec![]) };
        let mut names = BTreeSet::new();
        for item in list {
            let path = item.map_err(at(&folder))?.path();
            if let (Some(name), Some("json" | "sha256")) = (path.file_stem().and_then(|n| n.to_str()), path.extension().and_then(|e| e.to_str()))
                && is_name(name)
            {
                names.insert(name.to_owned());
            }
        }
        let read = |name: &str| {
            let (path, beside) = (folder.join(format!("{name}.json")), folder.join(format!("{name}.sha256")));
            let bytes = std::fs::read(&path).map_err(at(&path))?;
            let own = hex(&Sha256::digest(&bytes));
            let stored = std::fs::read_to_string(&beside).map_err(at(&beside))?;
            if stored != line_of(&own, name) {
                return Err(data(format!("{}: changed or damaged, its SHA-256 is not that of {name}.sha256", path.display())));
            }
            let index = Self::from_bytes(&bytes)?;
            if index.part != name {
                return Err(data(format!("{}: is the index of the part {}", path.display(), index.part)));
            }
            Ok((index, own))
        };
        Ok(names.into_iter().map(|name| (name.clone(), read(&name))).collect())
    }

    /// The good ones of [`Index::all`].
    fn installed(directory: &Path) -> Result<Vec<(Self, String)>> {
        Ok(Self::all(directory)?.into_iter().filter_map(|(_, i)| i.ok()).collect())
    }
}

fn is_sha256(text: &str) -> bool {
    text.len() == 64 && text.bytes().all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}

fn is_name(text: &str) -> bool {
    !text.is_empty() && !text.starts_with('.') && text.bytes().all(|c| c.is_ascii_alphanumeric() || b"-_.".contains(&c))
}

/// Content of `index/PART.sha256`, as `sha256sum` writes it.
fn line_of(sha256: &str, part: &str) -> String {
    format!("{sha256}  {part}.json\n")
}

pub(crate) fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

/// Copies and hashes at once. Returns size and SHA-256.
fn through(source: &mut dyn Read, target: &mut dyn Write) -> std::io::Result<(u64, String)> {
    let mut hash = Sha256::new();
    let mut buffer = vec![0; 1 << 20];
    let mut size = 0;
    loop {
        let n = source.read(&mut buffer)?;
        if n == 0 {
            return Ok((size, hex(&hash.finalize())));
        }
        hash.update(&buffer[..n]);
        target.write_all(&buffer[..n])?;
        size += n as u64;
    }
}

/// Size and SHA-256 of a file.
pub fn digest(path: &Path) -> Result<(u64, String)> {
    let mut file = File::open(path).map_err(at(path))?;
    through(&mut file, &mut std::io::sink()).map_err(at(path))
}

/// Only one process installs at a time. The lock goes with this value or with the process.
struct Lock(File);

impl Drop for Lock {
    /// To close the file is not enough: a program that another thread starts at this moment has
    /// a copy of it until it runs, and would keep the lock that long.
    fn drop(&mut self) {
        let _ = self.0.unlock();
    }
}

fn lock(directory: &Path) -> Result<Lock> {
    let work = directory.join(WORK);
    std::fs::create_dir_all(&work).map_err(at(&work))?;
    let path = work.join("lock");
    let file = File::create(&path).map_err(at(&path))?;
    file.try_lock().map_err(|_| Error::Io(format!("{}: another process installs data there", directory.display())))?;
    Ok(Lock(file))
}

/// What [`fetch`] or [`install`] did with a part.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Done {
    pub part: String,
    /// `installed` or `present`.
    pub action: &'static str,
    /// Whether the part is one that this version of the library knows.
    pub official: bool,
    pub files: usize,
}

/// Downloads and installs parts that are not there yet. `mirror` replaces the address of
/// the release; it can be a folder of this machine, whose files stay as they are. `say` gets a line for every step.
pub fn fetch(directory: &Path, release: &Release, parts: &[&Part], mirror: Option<&str>, say: &dyn Fn(String)) -> Result<Vec<Done>> {
    let _lock = lock(directory)?;
    let here = Index::installed(directory)?;
    let mut done = vec![];
    for part in parts {
        if let Some((index, _)) = here.iter().find(|(_, sha)| *sha == part.index_sha256) {
            if missing(directory, index).is_none() {
                done.push(Done { part: part.name.clone(), action: "present", official: true, files: index.files.len() });
                continue;
            }
        }
        let url = mirror.unwrap_or(&release.url);
        if url.is_empty() {
            return Err(Error::Input(format!("the part {} is not published yet; give the address of a copy or install its file", part.name)));
        }
        let folder = Path::new(url.strip_prefix("file://").unwrap_or(url));
        if folder.is_dir() {
            let file = folder.join(&part.file);
            say(format!("{}: {} ({:.1} MB)", part.name, file.display(), part.bytes as f64 / 1e6));
            let (bytes, sha256) = digest(&file)?;
            if (bytes, &sha256) != (part.bytes, &part.sha256) {
                return Err(data(format!("{}: {bytes} bytes, SHA-256 {sha256}; expected {} bytes, {}. Nothing was installed", file.display(), part.bytes, part.sha256)));
            }
            done.push(unpack(directory, &file, Some(part), say)?);
            continue;
        }
        let url = format!("{}/{}", url.trim_end_matches('/'), part.file);
        let file = directory.join(WORK).join(format!("{}-{}", &part.sha256[..16], part.file));
        say(format!("{}: {} ({:.1} MB)", part.name, url, part.bytes as f64 / 1e6));
        download(&url, &file, part.bytes)?;
        let (bytes, sha256) = digest(&file)?;
        if (bytes, &sha256) != (part.bytes, &part.sha256) {
            std::fs::remove_file(&file).map_err(at(&file))?;
            return Err(data(format!("{url}: {bytes} bytes, SHA-256 {sha256}; expected {} bytes, {}. The copy was removed, nothing was installed", part.bytes, part.sha256)));
        }
        done.push(unpack(directory, &file, Some(part), say)?);
        std::fs::remove_file(&file).map_err(at(&file))?;
    }
    Ok(done)
}

/// Installs a tar file of a part from the disk. `sha256` is checked first, if given.
pub fn install(directory: &Path, release: &Release, file: &Path, sha256: Option<&str>, say: &dyn Fn(String)) -> Result<Done> {
    let _lock = lock(directory)?;
    let (_, found) = digest(file)?;
    if let Some(wanted) = sha256
        && !wanted.eq_ignore_ascii_case(&found)
    {
        return Err(data(format!("{}: SHA-256 {found}, expected {wanted}; nothing was installed", file.display())));
    }
    let part = release.parts.iter().find(|p| p.sha256 == found);
    if part.is_none() {
        say(format!("{}: not a part that this version knows; its files are checked against its own index only", file.display()));
    }
    unpack(directory, file, part, say)
}

/// Downloads to `target` through `target.part`, which a later call continues.
fn download(url: &str, target: &Path, bytes: u64) -> Result<()> {
    if !(url.starts_with("https://") || url.starts_with("http://")) || url.chars().any(char::is_control) {
        return Err(Error::Input(format!("{url:?} is neither a file here nor the address of a download")));
    }
    let size = |p: &Path| std::fs::metadata(p).map(|m| m.len()).ok();
    if size(target) == Some(bytes) {
        return Ok(());
    }
    let mut part = target.as_os_str().to_owned();
    part.push(".part");
    let part = PathBuf::from(part);
    if size(&part).is_some_and(|n| n > bytes) {
        std::fs::remove_file(&part).map_err(at(&part))?;
    }
    if size(&part) != Some(bytes) {
        let run = |more: &[&str]| {
            Command::new("curl")
                .args(["--fail", "--location", "--silent", "--show-error", "--retry", "5", "--retry-delay", "2"])
                .args(["--proto", "=https,http", "--proto-redir", "=https,http", "--max-redirs", "10", "--connect-timeout", "30"])
                .args(["--speed-limit", "1000", "--speed-time", "60"])
                .args(more)
                .arg("--output")
                .arg(&part)
                .args(["--", url])
                .status()
                .map_err(|e| match e.kind() {
                    std::io::ErrorKind::NotFound => Error::Io(format!("curl is not installed: download {url} by hand and use `data install FILE`")),
                    _ => Error::Io(format!("curl: {e}")),
                })
        };
        let mut status = run(&["--continue-at", "-"])?;
        // 33: the server cannot continue; begin again.
        if status.code() == Some(33) {
            std::fs::remove_file(&part).map_err(at(&part))?;
            status = run(&[])?;
        }
        if !status.success() {
            let kept = size(&part).unwrap_or(0);
            return Err(Error::Io(format!("{url}: download failed ({status}); {kept} bytes are kept, the same command goes on from there")));
        }
    }
    let found = size(&part).unwrap_or(0);
    if found != bytes {
        // Too short without an error, or longer than it should be: another file.
        std::fs::remove_file(&part).map_err(at(&part))?;
        return Err(data(format!("{url}: {found} bytes, expected {bytes}; nothing was installed")));
    }
    std::fs::rename(&part, target).map_err(at(target))
}

/// Unpacks beside the place, checks every file, renames.
fn unpack(directory: &Path, archive: &Path, part: Option<&Part>, say: &dyn Fn(String)) -> Result<Done> {
    let staging = directory.join(WORK).join("staging");
    if staging.exists() {
        std::fs::remove_dir_all(&staging).map_err(at(&staging))?;
    }
    std::fs::create_dir_all(&staging).map_err(at(&staging))?;
    let result = staged(directory, archive, &staging, part, say);
    let cleared = std::fs::remove_dir_all(&staging).map_err(at(&staging));
    let done = result?;
    cleared.map(|()| done)
}

fn staged(directory: &Path, archive: &Path, staging: &Path, part: Option<&Part>, say: &dyn Fn(String)) -> Result<Done> {
    let wrong = |why: String| data(format!("{}: {why}; nothing was installed", archive.display()));
    let mut tar = tar::Archive::new(std::io::BufReader::with_capacity(1 << 20, File::open(archive).map_err(at(archive))?));
    let mut found = std::collections::BTreeMap::new();
    let mut index: Option<(String, Index, String)> = None;
    for member in tar.entries().map_err(at(archive))? {
        let mut member = member.map_err(at(archive))?;
        let name = member.path().map_err(at(archive))?.to_str().map(str::to_owned).ok_or_else(|| wrong("a strange name".into()))?;
        inside(&name).map_err(|e| wrong(e.to_string()))?;
        if !member.header().entry_type().is_file() {
            return Err(wrong(format!("{name} is no plain file")));
        }
        let place = staging.join(&name);
        let folder = place.parent().unwrap_or(staging);
        std::fs::create_dir_all(folder).map_err(at(folder))?;
        let mut file = File::create_new(&place).map_err(at(&place))?;
        let sum = through(&mut member, &mut file).map_err(at(&place))?;
        file.sync_all().map_err(at(&place))?;
        if name.starts_with("index/") {
            let bytes = std::fs::read(&place).map_err(at(&place))?;
            let read = Index::from_bytes(&bytes).map_err(|e| wrong(e.to_string()))?;
            if name != format!("index/{}.json", read.part) || index.is_some() {
                return Err(wrong("more than one index, or one with another name".into()));
            }
            index = Some((name, read, sum.1));
        } else {
            found.insert(name, sum);
        }
    }
    let (index_name, index, index_sha256) = index.ok_or_else(|| wrong("no index, this is no part of the data".into()))?;
    if part.is_some_and(|p| p.name != index.part || p.index_sha256 != index_sha256) {
        return Err(wrong("the index is not that of the part".into()));
    }
    for f in &index.files {
        match found.remove(&f.path) {
            Some(sum) if sum == (f.bytes, f.sha256.clone()) => {}
            Some(_) => return Err(wrong(format!("{} is damaged", f.path))),
            None => return Err(wrong(format!("{} is missing", f.path))),
        }
    }
    if let Some((name, _)) = found.first_key_value() {
        return Err(wrong(format!("{name} is not in the index")));
    }
    // Files that belong to another part stay as they are.
    // An installation heals the index of its part. While that of another one is damaged, no file
    // is taken away: it could belong there.
    let all = Index::all(directory)?;
    let unknown = all.iter().any(|(name, other)| *name != index.part && other.is_err());
    let others: Vec<(Index, String)> = all.into_iter().filter_map(|(_, i)| i.ok()).collect();
    for (other, _) in others.iter().filter(|(o, _)| o.part != index.part) {
        for f in &other.files {
            if index.files.iter().any(|g| g.path == f.path && g.sha256 != f.sha256) {
                return Err(wrong(format!("{} belongs to the part {}", f.path, other.part)));
            }
        }
    }
    say(format!("{}: {} files checked, putting them in place", index.part, index.files.len()));
    let place = directory.join(&index_name);
    if place.exists() {
        std::fs::remove_file(&place).map_err(at(&place))?;
    }
    for f in &index.files {
        let target = directory.join(&f.path);
        let folder = target.parent().unwrap_or(directory);
        std::fs::create_dir_all(folder).map_err(at(folder))?;
        std::fs::rename(staging.join(&f.path), &target).map_err(at(&target))?;
    }
    let bytes = std::fs::read(staging.join(&index_name)).map_err(at(&place))?;
    write_whole(&place.with_extension("sha256"), line_of(&index_sha256, &index.part).as_bytes())?;
    write_whole(&place, &bytes)?;
    // What an older form of this part had and no part has now. An index of integrals stays: the
    // user's own nodes can name it.
    let kept: BTreeSet<&str> = others.iter().filter(|(o, _)| o.part != index.part).flat_map(|(o, _)| &o.files).chain(&index.files).map(|f| f.path.as_str()).collect();
    for f in others.iter().filter(|(o, _)| o.part == index.part).flat_map(|(o, _)| &o.files) {
        let old = directory.join(&f.path);
        if !kept.contains(f.path.as_str()) && !f.path.starts_with("slots/") && !unknown && old.exists() {
            std::fs::remove_file(&old).map_err(at(&old))?;
        }
    }
    Ok(Done { part: index.part, action: "installed", official: part.is_some(), files: index.files.len() })
}

/// The first file that is missing or has another size.
fn missing(directory: &Path, index: &Index) -> Option<String> {
    let bad = |f: &&Entry| std::fs::metadata(directory.join(&f.path)).map(|m| m.len()).ok() != Some(f.bytes);
    index.files.iter().find(bad).map(|f| f.path.clone())
}

#[derive(Debug, Clone, Serialize)]
pub struct PartStatus {
    pub part: String,
    /// `official`, `other` (not the one this version knows), `incomplete`, `damaged` (its index)
    /// or `absent`.
    pub state: &'static str,
    pub files: usize,
    pub bytes: u64,
    pub about: String,
    pub problem: Option<String>,
}

#[derive(Debug, Clone, Serialize)]
pub struct Status {
    pub directory: PathBuf,
    pub parts: Vec<PartStatus>,
    /// Stored points, those of the user last.
    pub nodes: Vec<String>,
}

/// What lies in the folder. Sizes are checked, digests are not: see [`verify`].
pub fn status(directory: &Path, release: &Release) -> Result<Status> {
    let here = Index::all(directory)?;
    let mut parts = vec![];
    for (name, index) in &here {
        let (index, sha256) = match index {
            Ok(index) => index,
            Err(e) => {
                parts.push(PartStatus { part: name.clone(), state: "damaged", files: 0, bytes: 0, about: String::new(), problem: Some(e.to_string()) });
                continue;
            }
        };
        let known = release.parts.iter().find(|p| p.name == index.part);
        let problem = missing(directory, index).map(|f| format!("{f} is missing or has another size"));
        let state = match (&problem, known) {
            (Some(_), _) => "incomplete",
            (None, Some(p)) if p.index_sha256 == *sha256 => "official",
            _ => "other",
        };
        parts.push(PartStatus {
            part: index.part.clone(),
            state,
            files: index.files.len(),
            bytes: index.files.iter().map(|f| f.bytes).sum(),
            about: known.map(|p| p.about.clone()).unwrap_or_default(),
            problem,
        });
    }
    for p in release.parts.iter().filter(|p| here.iter().all(|(name, _)| *name != p.name)) {
        parts.push(PartStatus { part: p.name.clone(), state: "absent", files: 0, bytes: p.bytes, about: p.about.clone(), problem: None });
    }
    Ok(Status { directory: directory.to_owned(), parts, nodes: nodes(directory).iter().map(|p| p.strip_prefix(directory).unwrap_or(p).display().to_string()).collect() })
}

/// Files of the stored points, those of the user last.
pub fn nodes(directory: &Path) -> Vec<PathBuf> {
    let list = |folder: PathBuf| {
        let mut files: Vec<PathBuf> = std::fs::read_dir(folder)
            .into_iter()
            .flatten()
            .filter_map(|f| f.ok().map(|f| f.path()))
            .filter(|p| p.extension().is_some_and(|e| e == "node") && !p.file_name().is_some_and(|n| n.to_string_lossy().starts_with('.')))
            .collect();
        files.sort();
        files
    };
    let mut all = list(directory.join("nodes"));
    all.extend(list(directory.join("nodes/grown")));
    all
}

/// Checks size and SHA-256 of every file, and every block of every node. With `deep` every
/// file is unpacked too. Returns the number of files and the problems.
pub fn verify(directory: &Path, deep: bool) -> Result<(usize, Vec<String>)> {
    let mut problems = vec![];
    let mut count = 0;
    for (_, index) in Index::all(directory)? {
        let index = match index {
            Ok((index, _)) => index,
            Err(e) => {
                problems.push(e.to_string());
                continue;
            }
        };
        for f in &index.files {
            count += 1;
            let path = directory.join(&f.path);
            match digest(&path) {
                Ok(sum) if sum == (f.bytes, f.sha256.clone()) => {}
                Ok(_) => problems.push(format!("{}: {} is damaged", index.part, f.path)),
                Err(e) => problems.push(format!("{}: {e}", index.part)),
            }
            if let (true, Some(unpacked)) = (deep, &f.unpacked) {
                let sum = File::open(&path).and_then(zstd::Decoder::new).and_then(|mut d| through(&mut d, &mut std::io::sink()));
                match sum {
                    Ok(sum) if sum == *unpacked => {}
                    Ok(_) => problems.push(format!("{}: {} unpacks to something else", index.part, f.path)),
                    Err(e) => problems.push(format!("{}: {}: {e}", index.part, f.path)),
                }
            }
        }
    }
    for path in nodes(directory) {
        count += path.starts_with(directory.join("nodes/grown")) as usize;
        if let Err(e) = Node::open(&path).and_then(|n| n.check()) {
            problems.push(e.to_string());
        }
    }
    Ok((count, problems))
}

/// Writes the tar file of a part from a folder that is laid out like the data folder, the
/// same bytes every time. `files` are paths in that folder. Returns its line for the
/// release, without channels and description.
pub fn pack(folder: &Path, part: &str, files: &[String], output: &Path) -> Result<Part> {
    if !is_name(part) {
        return Err(Error::Input(format!("{part:?} is no name of a part")));
    }
    let mut files = files.to_vec();
    files.sort();
    let mut entries = vec![];
    for path in &files {
        inside(path)?;
        let place = folder.join(path);
        let (bytes, sha256) = digest(&place)?;
        let unpacked = if path.ends_with(".zst") {
            let decoder = File::open(&place).and_then(zstd::Decoder::new);
            Some(decoder.and_then(|mut d| through(&mut d, &mut std::io::sink())).map_err(at(&place))?)
        } else {
            None
        };
        entries.push(Entry { path: path.clone(), bytes, sha256, unpacked });
    }
    let index = Index { format: INDEX_FORMAT.into(), part: part.into(), files: entries };
    let text = serde_json::to_vec(&index).map_err(|e| Error::Input(e.to_string()))?;
    Index::from_bytes(&text)?;
    let header = |bytes: u64| {
        let mut h = tar::Header::new_gnu();
        h.set_size(bytes);
        h.set_mode(0o644);
        h.set_entry_type(tar::EntryType::Regular);
        h
    };
    let name = output.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let beside = output.with_file_name(format!(".{name}.{}", std::process::id()));
    let mut tar = tar::Builder::new(std::io::BufWriter::new(File::create(&beside).map_err(at(&beside))?));
    tar.append_data(&mut header(text.len() as u64), format!("index/{part}.json"), &text[..]).map_err(at(&beside))?;
    for f in &index.files {
        let place = folder.join(&f.path);
        let file = File::open(&place).map_err(at(&place))?;
        tar.append_data(&mut header(f.bytes), &f.path, file).map_err(at(&place))?;
    }
    let file = tar.into_inner().and_then(|f| f.into_inner().map_err(|e| e.into_error())).map_err(at(&beside))?;
    file.sync_all().map_err(at(&beside))?;
    std::fs::rename(&beside, output).map_err(at(output))?;
    let (bytes, sha256) = digest(output)?;
    Ok(Part { name: part.into(), file: name, bytes, sha256, index_sha256: hex(&Sha256::digest(&text)), channels: vec![], about: String::new() })
}

#[cfg(all(test, unix))]
mod tests {
    use super::*;
    use std::os::unix::process::CommandExt;
    use std::time::Duration;

    /// Another thread starts a program: until that runs, it holds copies of all open files, and
    /// with them the lock. Here this moment lasts a second.
    #[test]
    fn the_lock_goes_though_another_thread_starts_a_program() {
        let folder = std::env::temp_dir().join(format!("twoloop-data-lock-{}", std::process::id()));
        let held = lock(&folder).unwrap();
        assert!(lock(&folder).is_err());
        let other = std::thread::spawn(|| {
            let mut slow = Command::new("true");
            // SAFETY: the new process only sleeps before it runs the program.
            unsafe { slow.pre_exec(|| Ok(std::thread::sleep(Duration::from_secs(1)))) };
            slow.status().unwrap()
        });
        std::thread::sleep(Duration::from_millis(300));
        drop(held);
        lock(&folder).unwrap();
        assert!(other.join().unwrap().success());
        std::fs::remove_dir_all(&folder).unwrap();
    }
}
