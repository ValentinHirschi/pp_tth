//! Download and installation against a server on this machine that also breaks off, cannot
//! continue, or sends something else.
use std::io::{BufRead, BufReader, Write};
use std::net::TcpListener;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use twoloop_data::Error;
use twoloop_data::install::{self, Part, RELEASE_FORMAT, Release};

/// How the server answers, one entry for each request, then `Good` for ever.
#[derive(Clone, Copy, PartialEq)]
enum Answer {
    Good,
    /// Closes the connection after so many bytes.
    Cut(usize),
    /// Does not know how to continue: always the whole file.
    Whole,
    /// A byte is wrong.
    Damaged,
    Missing,
}

struct Server {
    url: String,
    /// The ranges that were asked for.
    seen: Arc<Mutex<Vec<Option<usize>>>>,
}

fn serve(folder: PathBuf, answers: &[Answer]) -> Server {
    let listener = TcpListener::bind("127.0.0.1:0").unwrap();
    let url = format!("http://{}/files", listener.local_addr().unwrap());
    let seen = Arc::new(Mutex::new(vec![]));
    let (log, mut answers) = (seen.clone(), answers.to_vec().into_iter());
    std::thread::spawn(move || {
        for stream in listener.incoming() {
            let mut stream = stream.unwrap();
            let lines = BufReader::new(stream.try_clone().unwrap()).lines();
            let head: Vec<String> = lines.map(|l| l.unwrap()).take_while(|l| !l.is_empty()).collect();
            let name = head[0].split_whitespace().nth(1).unwrap().strip_prefix("/files/").unwrap().to_owned();
            let from = head.iter().find_map(|l| l.to_ascii_lowercase().strip_prefix("range: bytes=").map(|r| r.trim_end_matches('-').parse::<usize>().unwrap()));
            log.lock().unwrap().push(from);
            let answer = answers.next().unwrap_or(Answer::Good);
            let mut body = std::fs::read(folder.join(name)).unwrap();
            if answer == Answer::Missing {
                stream.write_all(b"HTTP/1.1 404 Not Found\r\nContent-Length: 0\r\nConnection: close\r\n\r\n").unwrap();
                continue;
            }
            if answer == Answer::Damaged {
                let middle = body.len() / 2;
                body[middle] ^= 1;
            }
            let size = body.len();
            let start = from.filter(|_| answer != Answer::Whole).unwrap_or(0);
            let status = if start > 0 { format!("206 Partial Content\r\nContent-Range: bytes {start}-{}/{size}", size - 1) } else { "200 OK".into() };
            let _ = write!(stream, "HTTP/1.1 {status}\r\nContent-Length: {}\r\nConnection: close\r\n\r\n", size - start);
            let end = if let Answer::Cut(n) = answer { (start + n).min(size) } else { size };
            let _ = stream.write_all(&body[start..end]);
        }
    });
    Server { url, seen }
}

struct Folder(PathBuf);

impl Folder {
    fn new(name: &str) -> Self {
        let path = std::env::temp_dir().join(format!("twoloop-data-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&path);
        std::fs::create_dir_all(&path).unwrap();
        Self(path)
    }

    fn join(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}

impl Drop for Folder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn put(path: &Path, bytes: &[u8]) {
    std::fs::create_dir_all(path.parent().unwrap()).unwrap();
    std::fs::write(path, bytes).unwrap();
}

/// Bytes that do not compress.
fn noise(seed: u64, size: usize) -> Vec<u8> {
    let mut x = seed | 1;
    let step = |_| {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x as u8
    };
    (0..size).map(step).collect()
}

/// A part with two files, made from `seed`.
fn part(work: &Folder, name: &str, seed: u64) -> Part {
    let source = work.join(&format!("source-{name}-{seed}"));
    let systems = zstd::encode_all(&noise(seed, 300_000)[..], 3).unwrap();
    put(&source.join(format!("systems/{name}.system.zst")), &systems);
    put(&source.join(format!("numerators/gg/{name}/{seed}.bin.zst")), &zstd::encode_all(&b"small"[..], 3).unwrap());
    let files = [format!("systems/{name}.system.zst"), format!("numerators/gg/{name}/{seed}.bin.zst")];
    std::fs::create_dir_all(work.join("served")).unwrap();
    let output = work.join("served").join(format!("{name}-{seed}.tar"));
    let mut part = install::pack(&source, name, &files, &output).unwrap();
    part.channels = vec!["gg".into()];
    part
}

fn release(parts: &[&Part]) -> Release {
    Release { format: RELEASE_FORMAT.into(), version: "test".into(), url: String::new(), parts: parts.iter().map(|p| (*p).clone()).collect() }
}

fn quiet(_: String) {}

/// Everything that lies in the folder beside the work folder.
fn files(folder: &Path) -> Vec<String> {
    fn walk(root: &Path, folder: &Path, out: &mut Vec<String>) {
        for item in std::fs::read_dir(folder).into_iter().flatten() {
            let path = item.unwrap().path();
            if path.is_dir() {
                if path != root.join(".work") {
                    walk(root, &path, out);
                }
            } else {
                out.push(path.strip_prefix(root).unwrap().display().to_string());
            }
        }
    }
    let mut out = vec![];
    walk(folder, folder, &mut out);
    out.sort();
    out
}

#[test]
fn a_cut_download_goes_on() {
    let work = Folder::new("cut");
    let p = part(&work, "one", 1);
    let r = release(&[&p]);
    let server = serve(work.join("served"), &[Answer::Cut(100_000), Answer::Cut(50_000)]);
    let data = work.join("data");
    for kept in [100_000, 150_000] {
        let error = install::fetch(&data, &r, &[&p], Some(&server.url), &quiet).unwrap_err();
        assert!(matches!(&error, Error::Io(t) if t.contains(&format!("{kept} bytes are kept"))), "{error}");
        assert_eq!(files(&data), Vec::<String>::new());
    }
    let done = install::fetch(&data, &r, &[&p], Some(&server.url), &quiet).unwrap();
    assert_eq!((done[0].action, done[0].official, done[0].files), ("installed", true, 2));
    assert_eq!(*server.seen.lock().unwrap(), [None, Some(100_000), Some(150_000)]);
    // Two files of the part, its index and the digest of the index.
    assert_eq!(files(&data).len(), 4);
    assert_eq!(install::verify(&data, true).unwrap(), (2, vec![]));
    assert_eq!(zstd::decode_all(&std::fs::read(data.join("systems/one.system.zst")).unwrap()[..]).unwrap(), noise(1, 300_000));
    // Nothing is downloaded twice.
    let again = install::fetch(&data, &r, &[&p], Some(&server.url), &quiet).unwrap();
    assert_eq!(again[0].action, "present");
    assert_eq!(server.seen.lock().unwrap().len(), 3);
}

#[test]
fn a_server_that_cannot_continue() {
    let work = Folder::new("whole");
    let p = part(&work, "one", 2);
    let server = serve(work.join("served"), &[Answer::Cut(70_000), Answer::Whole, Answer::Whole]);
    let data = work.join("data");
    assert!(install::fetch(&data, &release(&[&p]), &[&p], Some(&server.url), &quiet).is_err());
    install::fetch(&data, &release(&[&p]), &[&p], Some(&server.url), &quiet).unwrap();
    assert_eq!(*server.seen.lock().unwrap(), [None, Some(70_000), None]);
    assert_eq!(install::verify(&data, true).unwrap(), (2, vec![]));
}

#[test]
fn another_file_is_refused() {
    let work = Folder::new("damaged");
    let p = part(&work, "one", 3);
    let server = serve(work.join("served"), &[Answer::Damaged, Answer::Missing]);
    let data = work.join("data");
    let error = install::fetch(&data, &release(&[&p]), &[&p], Some(&server.url), &quiet).unwrap_err();
    assert!(matches!(&error, Error::Data(t) if t.contains("nothing was installed")), "{error}");
    assert!(install::fetch(&data, &release(&[&p]), &[&p], Some(&server.url), &quiet).is_err());
    assert_eq!(files(&data), Vec::<String>::new());
    install::fetch(&data, &release(&[&p]), &[&p], Some(&server.url), &quiet).unwrap();
    // A release that is not published, and an address that is none.
    let other = Folder::new("damaged-other");
    assert!(matches!(install::fetch(&other.0, &release(&[&p]), &[&p], None, &quiet), Err(Error::Input(_))));
    assert!(matches!(install::fetch(&other.0, &release(&[&p]), &[&p], Some("ftp://nowhere"), &quiet), Err(Error::Input(_))));
    // A folder of this machine is a copy only if it has the file.
    assert!(install::fetch(&other.0, &release(&[&p]), &[&p], Some("file:///etc"), &quiet).is_err());
}

#[test]
fn a_new_form_of_a_part_replaces_the_old_one() {
    let work = Folder::new("replace");
    let (old, new, second) = (part(&work, "one", 4), part(&work, "one", 5), part(&work, "two", 6));
    let data = work.join("data");
    let served = work.join("served");
    let both = release(&[&new, &second]);
    let done = install::install(&data, &both, &served.join(&old.file), Some(&old.sha256), &quiet).unwrap();
    assert!(!done.official);
    assert_eq!(install::status(&data, &both).unwrap().parts[0].state, "other");
    put(&data.join("nodes/grown/mine.node"), b"not a node");
    let server = serve(served, &[]);
    install::fetch(&data, &both, &both.select(Some("gg")), Some(&server.url), &quiet).unwrap();
    assert!(both.select(Some("qqbar")).is_empty());
    let there = files(&data);
    let wanted = ["index/one.json", "index/one.sha256", "index/two.json", "index/two.sha256", "nodes/grown/mine.node", "numerators/gg/one/5.bin.zst", "numerators/gg/two/6.bin.zst", "systems/one.system.zst", "systems/two.system.zst"];
    assert_eq!(there, wanted);
    let status = install::status(&data, &both).unwrap();
    assert!(status.parts.iter().all(|p| p.state == "official"));
    assert_eq!(status.nodes, ["nodes/grown/mine.node"]);
    // Faults in the folder are found: by size at once, by digest with verify.
    let (_, problems) = install::verify(&data, false).unwrap();
    assert_eq!(problems.len(), 1, "{problems:?}");
    let path = data.join("systems/two.system.zst");
    let mut bytes = std::fs::read(&path).unwrap();
    bytes[1000] ^= 4;
    std::fs::write(&path, &bytes).unwrap();
    assert_eq!(install::verify(&data, false).unwrap().1.len(), 2);
    std::fs::write(&path, &bytes[..1000]).unwrap();
    assert_eq!(install::status(&data, &both).unwrap().parts[1].state, "incomplete");
    // Fetch repairs it.
    let done = install::fetch(&data, &both, &both.select(None), Some(&server.url), &quiet).unwrap();
    assert_eq!(done.iter().map(|d| d.action).collect::<Vec<_>>(), ["present", "installed"]);
    assert_eq!(std::fs::read(data.join("nodes/grown/mine.node")).unwrap(), b"not a node");
}

/// Tar files that were not made by `pack`.
#[test]
fn strange_archives_are_refused() {
    let work = Folder::new("strange");
    let data = work.join("data");
    let entry = |path: &str, body: &[u8]| {
        let mut h = tar::Header::new_gnu();
        // The library would refuse some of these names.
        h.as_mut_bytes()[..path.len()].copy_from_slice(path.as_bytes());
        h.set_size(body.len() as u64);
        h.set_mode(0o644);
        h.set_cksum();
        (h, body.to_vec())
    };
    let index = |path: &str| format!("{{\"format\":\"pp_tth-part-1\",\"part\":\"x\",\"files\":[{{\"path\":{path:?},\"bytes\":1,\"sha256\":\"{}\"}}]}}", "0".repeat(64));
    let cases = [
        vec![entry("../outside", b"x")],
        vec![entry("/outside", b"x")],
        vec![entry("nodes/grown/a.node", b"x")],
        vec![entry(".work/lock", b"x")],
        vec![entry("systems/a", b"x")],
        vec![entry("index/x.json", index("../outside").as_bytes())],
        vec![entry("index/x.json", index("nodes/grown/a.node").as_bytes())],
        vec![entry("index/x.json", index("a").as_bytes()), entry("a", b"x")],
        vec![entry("index/x.json", index("a").as_bytes())],
        vec![entry("index/y.json", index("a").as_bytes()), entry("a", b"x")],
    ];
    for (i, case) in cases.iter().enumerate() {
        let path = work.join(&format!("{i}.tar"));
        let mut tar = tar::Builder::new(std::fs::File::create(&path).unwrap());
        for (header, body) in case {
            tar.append(header, &body[..]).unwrap();
        }
        tar.finish().unwrap();
        let error = install::install(&data, &release(&[]), &path, None, &quiet).unwrap_err();
        assert!(matches!(error, Error::Data(_)), "{i}: {error}");
        assert_eq!(files(&data), Vec::<String>::new(), "{i}");
    }
    assert!(!work.join("outside").exists());
    let p = part(&work, "one", 7);
    let file = work.join("served").join(&p.file);
    assert!(install::install(&data, &release(&[]), &file, Some(&"1".repeat(64)), &quiet).is_err());
    let bytes = std::fs::read(&file).unwrap();
    put(&work.join("short.tar"), &bytes[..bytes.len() / 2]);
    assert!(install::install(&data, &release(&[]), &work.join("short.tar"), None, &quiet).is_err());
    assert_eq!(files(&data), Vec::<String>::new());
}

/// The same files give the same bytes.
#[test]
fn packing_is_repeatable() {
    let (a, b) = (Folder::new("repeat-a"), Folder::new("repeat-b"));
    let (p, q) = (part(&a, "one", 8), part(&b, "one", 8));
    assert_eq!((p.sha256, p.index_sha256), (q.sha256, q.index_sha256));
}

/// The list in the program: each channel has all its parts, and without an address the program
/// says so and downloads nothing.
#[test]
fn the_list_of_the_release() {
    let release = Release::known().unwrap();
    for channel in ["gg", "qqbar"] {
        let names: Vec<&str> = release.select(Some(channel)).iter().map(|p| p.name.as_str()).collect();
        for kind in ["", "-coefficients", "-reductions", "-factors"] {
            assert!(names.contains(&format!("{channel}{kind}").as_str()), "{channel}{kind} is missing: {names:?}");
        }
        assert!(names.contains(&"node-T2"), "{names:?}");
    }
    let mut names: Vec<(&str, &str)> = release.parts.iter().map(|p| (p.name.as_str(), p.file.as_str())).collect();
    names.sort();
    names.dedup_by(|a, b| a.0 == b.0 || a.1 == b.1);
    assert_eq!(names.len(), release.parts.len());
    assert!(!release.version.is_empty());
    if release.url.is_empty() {
        let work = Folder::new("list");
        let error = install::fetch(&work.join("data"), &release, &release.select(Some("gg")), None, &quiet).unwrap_err();
        assert!(error.to_string().contains("is not published yet"), "{error}");
        assert_eq!(files(&work.join("data")), Vec::<String>::new());
    }
}
