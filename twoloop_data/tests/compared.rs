//! Changed, missing and exchanged files of an installation are refused by name when a run reads
//! them; own files are read with a statement instead.
use std::path::{Path, PathBuf};
use twoloop_data::charts::{Charts, Reductions};
use twoloop_data::compared::Data;
use twoloop_data::install::{RELEASE_FORMAT, Release, install, pack, status, verify};

struct Folder(PathBuf);

impl Folder {
    fn new(name: &str) -> Self {
        let path = std::env::temp_dir().join(format!("twoloop-data-compared-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&path);
        std::fs::create_dir_all(&path).unwrap();
        Self(path)
    }
}

impl Drop for Folder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

const CHARTS: &str = r#"{"format":"pp_tth-charts-1","mh2_over_mt2":"1/2","eps":{},"charts":[]}"#;
const LIST: &str = r#"{"format":"pp_tth-reductions-1","charts":{}}"#;

/// One file of each kind, two of some: name and content.
fn kinds() -> Vec<(&'static str, String)> {
    vec![
        ("charts/one.json.zst", CHARTS.into()),
        ("charts/two.json.zst", CHARTS.replace("1/2", "2/4").replace("2/4", "1/2") + " "),
        ("coefficients/gg/A.system.zst", "equations of A".into()),
        ("loops/factors-gg/index.json", "{}".into()),
        ("loops/factors-gg/tables.gz", "tables".into()),
        ("numerators/gg/A/D0001.bin.zst", "numerator 1".into()),
        ("numerators/gg/A/D0002.bin.zst", "numerator 2".into()),
        ("reductions/gg.json", LIST.into()),
        ("reductions/gg/A.rec.gz", "record of A".into()),
        ("reductions/gg/B.rec.gz", "record of B".into()),
        ("systems/A.system.zst", "system A".into()),
        ("systems/B.system.zst", "system B".into()),
    ]
}

/// An installation of one part with all kinds, and the release that knows it.
fn installed(name: &str) -> (Folder, PathBuf, PathBuf, Release) {
    let folder = Folder::new(name);
    let (source, place, tar) = (folder.0.join("source"), folder.0.join("place"), folder.0.join("part.tar"));
    for (path, text) in kinds() {
        twoloop_data::place::write(&source.join(path), text.as_bytes()).unwrap();
    }
    let files: Vec<String> = kinds().iter().map(|k| k.0.to_owned()).collect();
    let part = pack(&source, "all", &files, &tar).unwrap();
    let release = Release { format: RELEASE_FORMAT.into(), version: "7".into(), url: String::new(), parts: vec![part] };
    install(&place, &release, &tar, None, &|_| ()).unwrap();
    (folder, place, tar, release)
}

fn refused(place: &Path, release: &Release, path: &str, why: &str) {
    let error = Data::open(place, release).unwrap().read(path).unwrap_err().to_string();
    assert!(error.contains(path) && error.contains(why), "{path}: {error}");
}

#[test]
fn good_data_are_read_and_have_a_version() {
    let (_folder, place, _, release) = installed("good");
    let data = Data::open(&place, &release).unwrap();
    for (path, text) in kinds() {
        assert_eq!(data.read(path).unwrap(), text.as_bytes(), "{path}");
    }
    assert!(Charts::open(&data).is_ok() && Reductions::open(&data, "gg").unwrap().is_some());
    assert!(Reductions::open(&data, "qqbar").unwrap().is_none());
    let version = data.version().clone();
    assert!(version.compared && version.release.as_deref() == Some("7") && version.parts[0].official);
    // A release that does not know the part: the same digests, another word about them.
    let none = Release { parts: vec![], ..release };
    let other = Data::open(&place, &none).unwrap().version().clone();
    assert!(other.compared && other.release.is_none() && !other.parts[0].official && other.sha256 == version.sha256);
}

#[test]
fn one_byte_changed_in_a_file_of_each_kind() {
    let (_folder, place, _, release) = installed("byte");
    for (path, _) in kinds() {
        let good = std::fs::read(place.join(path)).unwrap();
        for at in [0, good.len() / 2, good.len() - 1] {
            let mut bad = good.clone();
            bad[at] ^= 1;
            std::fs::write(place.join(path), &bad).unwrap();
            refused(&place, &release, path, "changed or damaged");
        }
        std::fs::write(place.join(path), [&good[..], b"x"].concat()).unwrap();
        refused(&place, &release, path, "changed or damaged");
        std::fs::write(place.join(path), &good).unwrap();
        assert!(Data::open(&place, &release).unwrap().read(path).is_ok());
    }
}

/// The case of the audit: the list is a good one for every test but this.
#[test]
fn a_good_list_with_other_content() {
    let (_folder, place, _, release) = installed("sign");
    twoloop_data::place::write(&place.join("charts/one.json.zst"), CHARTS.replace("1/2", "1/3").as_bytes()).unwrap();
    let error = Charts::open(&Data::open(&place, &release).unwrap()).unwrap_err().to_string();
    assert!(error.contains("charts/one.json.zst") && error.contains("changed or damaged"), "{error}");
}

#[test]
fn a_file_missing_or_exchanged_or_unknown() {
    let (_folder, place, _, release) = installed("missing");
    for (path, _) in kinds() {
        let good = std::fs::read(place.join(path)).unwrap();
        std::fs::remove_file(place.join(path)).unwrap();
        refused(&place, &release, path, "is missing");
        // What reads a whole list sees it as well.
        let data = Data::open(&place, &release).unwrap();
        assert_eq!(Charts::open(&data).is_err(), path.starts_with("charts/"), "{path}");
        assert_eq!(Reductions::open(&data, "gg").is_err(), path == "reductions/gg.json", "{path}");
        std::fs::write(place.join(path), &good).unwrap();
    }
    for (one, two) in [
        ("charts/one.json.zst", "charts/two.json.zst"),
        ("numerators/gg/A/D0001.bin.zst", "numerators/gg/A/D0002.bin.zst"),
        ("reductions/gg/A.rec.gz", "reductions/gg/B.rec.gz"),
        ("systems/A.system.zst", "systems/B.system.zst"),
    ] {
        let exchange = || {
            let aside = place.join("aside");
            std::fs::rename(place.join(one), &aside).unwrap();
            std::fs::rename(place.join(two), place.join(one)).unwrap();
            std::fs::rename(&aside, place.join(two)).unwrap();
        };
        exchange();
        refused(&place, &release, one, "changed or damaged");
        refused(&place, &release, two, "changed or damaged");
        exchange();
    }
    std::fs::write(place.join("charts/mine.json.zst"), zstd::encode_all(CHARTS.as_bytes(), 3).unwrap()).unwrap();
    refused(&place, &release, "charts/mine.json.zst", "not in the index");
    assert!(Charts::open(&Data::open(&place, &release).unwrap()).is_err());
}

#[test]
fn the_index_itself() {
    let (_folder, place, tar, release) = installed("index");
    let (index, beside) = (place.join("index/all.json"), place.join("index/all.sha256"));
    let good = std::fs::read(&index).unwrap();
    let names = |problem: &str| {
        let error = Data::open(&place, &release).err().unwrap_or_else(|| panic!("{problem}: accepted")).to_string();
        assert!(error.contains("index/all"), "{problem}: {error}");
        assert!(!verify(&place, false).unwrap().1.is_empty(), "{problem}: verify");
        assert_eq!(status(&place, &release).unwrap().parts[0].state, "damaged", "{problem}");
        install(&place, &release, &tar, None, &|_| ()).unwrap();
        assert!(Data::open(&place, &release).is_ok() && verify(&place, true).unwrap().1.is_empty(), "{problem}: not healed");
    };
    for at in (0..good.len()).step_by(7) {
        let mut bad = good.clone();
        bad[at] ^= 1;
        std::fs::write(&index, &bad).unwrap();
        assert!(Data::open(&place, &release).is_err(), "byte {at} of the index");
    }
    names("a changed index");
    std::fs::remove_file(&index).unwrap();
    names("no index beside its digest");
    std::fs::remove_file(&beside).unwrap();
    names("no digest beside the index");
    std::fs::remove_dir_all(place.join("index")).unwrap();
    let error = Data::open(&place, &release).err().unwrap().to_string();
    assert!(error.contains("no installed data"), "{error}");
}

#[test]
fn own_files_with_the_switch() {
    let (_folder, place, _, release) = installed("own");
    std::fs::write(place.join("loops/factors-gg/index.json"), "mine").unwrap();
    assert!(Data::open(&place, &release).unwrap().read("loops/factors-gg/index.json").is_err());
    let own = Data::own(&place);
    assert_eq!(own.read("loops/factors-gg/index.json").unwrap(), b"mine");
    assert!(own.read("../part.tar").is_err());
    let version = own.version();
    assert!(!version.compared && version.statement == "data not compared with the index" && version.sha256.is_none());
}

/// What stands beside a stored point may be missing, and may be there without a part. If a part
/// has it, it must be that file.
#[test]
fn what_stands_beside_a_point() {
    let (_folder, place, _, release) = installed("beside");
    let other = "nodes/X.ways.json";
    let mut data = Data::open(&place, &release).unwrap();
    assert!(data.read_if_there(other).unwrap().is_none() && data.version().not_in_index.is_empty());
    twoloop_data::place::write(&place.join(other), b"{}").unwrap();
    assert_eq!(data.read_if_there(other).unwrap().unwrap(), b"{}");
    assert!(!data.in_index("nodes/X.node") && data.in_index("systems/A.system.zst"));
    assert_eq!(data.version().not_in_index, [other, "nodes/X.node"]);
    // A file of a part: compared, and not allowed to be missing.
    let known = "loops/factors-gg/index.json";
    assert_eq!(data.read_if_there(known).unwrap().unwrap(), b"{}");
    std::fs::write(place.join(known), "[]").unwrap();
    assert!(data.read_if_there(known).unwrap_err().to_string().contains("changed or damaged"));
    std::fs::remove_file(place.join(known)).unwrap();
    assert!(data.read_if_there(known).unwrap_err().to_string().contains("is missing"));
    let mut own = Data::own(&place);
    assert!(own.read_if_there(known).unwrap().is_none() && own.read_if_there(other).unwrap().is_some());
    assert!(own.version().not_in_index.is_empty());
}

/// What the comparison costs: every file of a channel read twice with it and twice without.
/// `PP_TTH_DATA_DIR=... cargo test --release --test compared -- --ignored --nocapture`
#[test]
#[ignore = "needs the data"]
fn the_price_of_comparing() {
    let place = PathBuf::from(std::env::var_os("PP_TTH_DATA_DIR").expect("set PP_TTH_DATA_DIR"));
    let release = Release { format: RELEASE_FORMAT.into(), version: String::new(), url: String::new(), parts: vec![] };
    let begin = std::time::Instant::now();
    let data = Data::open(&place, &release).unwrap();
    println!("open: {:.3} s, {} parts", begin.elapsed().as_secs_f64(), data.version().parts.len());
    let own = Data::own(&place);
    for channel in ["qqbar", "gg"] {
        let mut files = vec![];
        for part in &data.version().parts {
            if part.part.starts_with(channel) {
                let index: serde_json::Value = serde_json::from_slice(&std::fs::read(place.join(format!("index/{}.json", part.part))).unwrap()).unwrap();
                files.extend(index["files"].as_array().unwrap().iter().map(|f| f["path"].as_str().unwrap().to_owned()));
            }
        }
        for _ in 0..2 {
            for (name, from) in [("not compared", &own), ("compared", &data)] {
                let begin = std::time::Instant::now();
                let bytes: usize = files.iter().map(|f| from.read(f).unwrap().len()).sum();
                println!("{channel}, {} files, {bytes} bytes unpacked, {name}: {:.3} s", files.len(), begin.elapsed().as_secs_f64());
            }
        }
    }
}
