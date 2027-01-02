//! The data of a run. Every file is compared with the index of its part when it is read: the
//! bytes that were compared are the bytes that are used.
//!
//! Without this a changed file goes unnoticed: some charts have no poles, so a wrong sign in
//! them leaves every test of the sum good. Stored points are not compared here, as every block
//! of a [`crate::node`] has a digest that is tested when it is read.
use crate::error::{Result, at, data};
use crate::install::{Index, Release, hex};
use crate::place::inside;
use serde::Serialize;
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

/// What a run says about its data.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Version {
    /// Whether every file was compared with the index before its use.
    pub compared: bool,
    pub statement: &'static str,
    /// The release, if all installed parts are those that this version of the program knows.
    pub release: Option<String>,
    /// SHA-256 of the lines `INDEX-SHA256  PART\n` of all installed parts, by name: one digest for
    /// all files together.
    pub sha256: Option<String>,
    pub parts: Vec<PartVersion>,
    /// Stored points, and files with what is known of their ways, that were read and are in no
    /// index: own points, or from elsewhere.
    pub not_in_index: Vec<String>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct PartVersion {
    pub part: String,
    pub index_sha256: String,
    /// Whether this version of the program knows the part.
    pub official: bool,
}

struct Known {
    bytes: u64,
    sha256: String,
    part: String,
}

/// A data folder, open for reading.
pub struct Data {
    directory: PathBuf,
    /// Every file of every part; `None`: own files, not compared.
    known: Option<BTreeMap<String, Known>>,
    version: Version,
}

impl Data {
    /// The installed data. `release` is the list of the parts that the program knows, see
    /// [`Release::known`].
    pub fn open(directory: &Path, release: &Release) -> Result<Self> {
        let mut known = BTreeMap::new();
        let mut parts = vec![];
        for (name, index) in Index::all(directory)? {
            let (index, index_sha256) = index.map_err(|e| data(format!("{e}; install the part {name} again")))?;
            let official = release.parts.iter().any(|p| p.name == name && p.index_sha256 == index_sha256);
            for f in index.files {
                // Two parts can hold the same file.
                let here = Known { bytes: f.bytes, sha256: f.sha256, part: name.clone() };
                if let Some(other) = known.insert(f.path.clone(), here)
                    && known[&f.path].sha256 != other.sha256
                {
                    return Err(data(format!("{}: the parts {} and {name} have different files there", f.path, other.part)));
                }
            }
            parts.push(PartVersion { part: name, index_sha256, official });
        }
        if parts.is_empty() {
            return Err(data(format!(
                "{}: no installed data (no index/). Use `pp_tth data fetch`, or say that these are your own files (\"own_data\")",
                directory.display()
            )));
        }
        let mut all = Sha256::new();
        parts.iter().for_each(|p| all.update(format!("{}  {}\n", p.index_sha256, p.part)));
        let version = Version {
            compared: true,
            statement: "every data file of the installed parts was compared with the index when it was read; stored points have digests of their own, and files of no part stand under not_in_index",
            release: (parts.iter().all(|p| p.official) && !release.version.is_empty()).then(|| release.version.clone()),
            sha256: Some(hex(&all.finalize())),
            parts,
            not_in_index: vec![],
        };
        Ok(Self { directory: directory.to_owned(), known: Some(known), version })
    }

    /// A folder with the user's own files: nothing is compared, and [`Data::version`] says so.
    pub fn own(directory: &Path) -> Self {
        let statement = "data not compared with the index";
        let version = Version { compared: false, statement, release: None, sha256: None, parts: vec![], not_in_index: vec![] };
        Self { directory: directory.to_owned(), known: None, version }
    }

    pub fn directory(&self) -> &Path {
        &self.directory
    }

    pub fn version(&self) -> &Version {
        &self.version
    }

    /// Whether the folder has the file or should have it.
    pub fn has(&self, path: &str) -> bool {
        self.known.as_ref().is_some_and(|k| k.contains_key(path)) || self.directory.join(path).exists()
    }

    /// Files of a folder with this ending: all that are there and all that should be there.
    pub fn list(&self, folder: &str, ending: &str) -> Result<Vec<String>> {
        let place = self.directory.join(folder);
        let mut names = BTreeSet::new();
        for item in std::fs::read_dir(&place).map_err(at(&place))? {
            let name = item.map_err(at(&place))?.file_name();
            let name = name.to_string_lossy();
            if name.ends_with(ending) && !name.starts_with('.') {
                names.insert(format!("{folder}/{name}"));
            }
        }
        for path in self.known.iter().flat_map(|k| k.keys()) {
            if path.ends_with(ending) && Path::new(path).parent() == Some(Path::new(folder)) {
                names.insert(path.clone());
            }
        }
        Ok(names.into_iter().collect())
    }

    /// Whether a part has this file; if not, [`Data::version`] names it from now on. For files that
    /// may stand in the folder without a part: stored points and what belongs to them. With own
    /// files nothing is in an index and nothing is named.
    pub fn in_index(&mut self, path: &str) -> bool {
        let Some(known) = &self.known else { return false };
        let found = known.contains_key(path);
        if !found && !self.version.not_in_index.iter().any(|p| p == path) {
            self.version.not_in_index.push(path.to_owned());
        }
        found
    }

    /// Reads a file that may be missing. One that a part has must be there and is compared; another
    /// one is read as it is, and [`Data::version`] names it.
    pub fn read_if_there(&mut self, path: &str) -> Result<Option<Vec<u8>>> {
        let place = self.directory.join(path);
        let expected = self.known.as_ref().is_some_and(|k| k.contains_key(path));
        if !expected && !place.exists() {
            return Ok(None);
        }
        if self.in_index(path) { self.read(path) } else { crate::place::read(&place) }.map(Some)
    }

    /// Reads a file; `.zst` is unpacked. Refused if it is not the file of the index.
    pub fn read(&self, path: &str) -> Result<Vec<u8>> {
        inside(path)?;
        let place = self.directory.join(path);
        let refused = |why: String| data(format!("{}: {why}. Install the part again, or say that these are your own files (\"own_data\")", place.display()));
        let known = match &self.known {
            Some(known) => Some(known.get(path).ok_or_else(|| refused("is not in the index of the installed data".into()))?),
            None => None,
        };
        let bytes = match (std::fs::read(&place), known) {
            (Err(e), Some(k)) if e.kind() == std::io::ErrorKind::NotFound => return Err(refused(format!("is missing, the part {} has it", k.part))),
            (bytes, _) => bytes.map_err(at(&place))?,
        };
        if let Some(k) = known
            && (bytes.len() as u64 != k.bytes || hex(&Sha256::digest(&bytes)) != k.sha256)
        {
            return Err(refused(format!("is not the file of the part {}: changed or damaged", k.part)));
        }
        if path.ends_with(".zst") { zstd::decode_all(&bytes[..]).map_err(at(&place)) } else { Ok(bytes) }
    }
}
