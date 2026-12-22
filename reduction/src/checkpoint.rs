//! Checkpoint/resume support for long cluster reductions (UBELIX).
//!
//! * [`atomic_write`]: temporary file in the same directory, `fsync`, `rename`, `fsync` of the directory.
//!   A reader therefore sees either the previous file or the complete new one, also after a node failure.
//! * Signals: [`install_signal_handlers`] turns SIGUSR1 and SIGTERM into a flag. A watcher thread acts on it by
//!   phase: during [`Phase::Sampling`] (every completed unit of work is already on disk) the process exits at
//!   once with [`EXIT_RESUME`]; during [`Phase::Selection`] (RustRed's elimination cannot be interrupted
//!   from outside) the process keeps running, and [`flush_point`] exits with [`EXIT_RESUME`] as soon as the
//!   post-selection snapshot is on disk. A SIGKILL at any moment leaves a consistent directory.
//! * Snapshots: the RustRed session bytes ([`rustred`'s `to_native_bytes`], bound by RustRed to the family,
//!   router and option set and checksummed) plus a JSON sidecar that binds them to the caller's input hash
//!   (manifest bytes and selection-relevant settings). A snapshot whose input hash differs is refused, never
//!   silently replaced.
use serde_json::{Value, json};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicI32, AtomicU8, Ordering};
use std::time::Duration;

/// Exit status of a process that stopped on a signal after flushing its state: resume by rerunning the same
/// command with the same checkpoint directory (sysexits EX_TEMPFAIL).
pub const EXIT_RESUME: i32 = 75;
/// Exit status when a checkpoint exists but belongs to other inputs (sysexits EX_DATAERR).
pub const EXIT_INPUT_MISMATCH: i32 = 65;
/// RustRed revision this crate is pinned to (Cargo.toml); part of every input hash.
pub const RUSTRED_REV: &str = "e2ceeafd82a229bad782b58938d5c75f50198ef8";

static SIGNAL: AtomicI32 = AtomicI32::new(0);
static PHASE: AtomicU8 = AtomicU8::new(0);

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum Phase {
    Setup = 0,
    Selection = 1,
    Sampling = 2,
    Finishing = 3,
}

extern "C" fn on_signal(sig: libc::c_int) {
    SIGNAL.store(sig, Ordering::SeqCst);
}

/// Install SIGUSR1/SIGTERM handlers and start the watcher thread (idempotent enough for one call per process).
pub fn install_signal_handlers() {
    unsafe {
        let mut sa: libc::sigaction = std::mem::zeroed();
        sa.sa_sigaction = on_signal as *const () as usize;
        sa.sa_flags = libc::SA_RESTART;
        libc::sigemptyset(&mut sa.sa_mask);
        libc::sigaction(libc::SIGUSR1, &sa, std::ptr::null_mut());
        libc::sigaction(libc::SIGTERM, &sa, std::ptr::null_mut());
    }
    std::thread::spawn(|| {
        let mut noted = false;
        loop {
            std::thread::sleep(Duration::from_millis(200));
            let sig = SIGNAL.load(Ordering::SeqCst);
            if sig == 0 {
                continue;
            }
            match phase() {
                Phase::Sampling | Phase::Finishing | Phase::Setup => {
                    eprintln!("checkpoint: signal {sig} in phase {:?}; state on disk is complete; exit {EXIT_RESUME}", phase());
                    let _ = std::io::stderr().flush();
                    std::process::exit(EXIT_RESUME);
                }
                Phase::Selection => {
                    if !noted {
                        eprintln!("checkpoint: signal {sig} during selection; exit {EXIT_RESUME} right after the post-selection snapshot");
                        noted = true;
                    }
                }
            }
        }
    });
}

pub fn set_phase(p: Phase) {
    PHASE.store(p as u8, Ordering::SeqCst);
}

pub fn phase() -> Phase {
    match PHASE.load(Ordering::SeqCst) {
        1 => Phase::Selection,
        2 => Phase::Sampling,
        3 => Phase::Finishing,
        _ => Phase::Setup,
    }
}

pub fn pending_signal() -> Option<i32> {
    match SIGNAL.load(Ordering::SeqCst) {
        0 => None,
        s => Some(s),
    }
}

/// Call right after a durable flush (e.g. the post-selection snapshot): exits with [`EXIT_RESUME`] when a
/// signal arrived meanwhile.
pub fn flush_point(what: &str) {
    if let Some(sig) = pending_signal() {
        eprintln!("checkpoint: signal {sig} pending; {what} is on disk; exit {EXIT_RESUME}");
        let _ = std::io::stderr().flush();
        std::process::exit(EXIT_RESUME);
    }
}

/// Test hook: `PP_TTH_SELF_SIGNAL=selection|sampling[:N]` raises SIGUSR1 in that phase (sampling: after the
/// N-th completed sample, default 1), so the interruption paths can be exercised without a scheduler.
pub fn self_signal(at: Phase, count: usize) {
    if let Ok(v) = std::env::var("PP_TTH_SELF_SIGNAL") {
        let (name, n) = match v.split_once(':') {
            Some((a, b)) => (a.to_string(), b.parse::<usize>().unwrap_or(1)),
            None => (v.clone(), 1),
        };
        let hit = match (name.as_str(), at) {
            ("selection", Phase::Selection) => true,
            ("sampling", Phase::Sampling) => count == n,
            _ => false,
        };
        if hit {
            eprintln!("checkpoint: PP_TTH_SELF_SIGNAL={v}: raising SIGUSR1");
            unsafe {
                libc::raise(libc::SIGUSR1);
            }
            // let the watcher act (sampling) or the flag be seen (selection)
            std::thread::sleep(Duration::from_millis(600));
        }
    }
}

fn io(e: std::io::Error, what: &Path) -> String {
    format!("{}: {e}", what.display())
}

/// Durable atomic replacement of `path` by `bytes`.
pub fn atomic_write(path: &Path, bytes: &[u8]) -> Result<(), String> {
    let dir = path.parent().filter(|d| !d.as_os_str().is_empty()).unwrap_or(Path::new("."));
    let name = path.file_name().ok_or("no file name")?.to_string_lossy().to_string();
    let tmp = dir.join(format!(".{name}.{}.tmp", std::process::id()));
    {
        let mut f = std::fs::File::create(&tmp).map_err(|e| io(e, &tmp))?;
        f.write_all(bytes).map_err(|e| io(e, &tmp))?;
        f.sync_all().map_err(|e| io(e, &tmp))?;
    }
    std::fs::rename(&tmp, path).map_err(|e| io(e, path))?;
    if let Ok(d) = std::fs::File::open(dir) {
        let _ = d.sync_all();
    }
    Ok(())
}

pub fn blake3_hex(bytes: &[u8]) -> String {
    blake3::hash(bytes).to_hex().to_string()
}

/// Binding of a run to its inputs: blake3 over the linked Symbolica revision and labelled parts (manifest bytes,
/// settings, solver version).
pub fn input_hash(parts: &[(&str, &[u8])]) -> String {
    bound_hash(crate::SYMBOLICA_REV, parts)
}

fn bound_hash(kernel: &str, parts: &[(&str, &[u8])]) -> String {
    let mut h = blake3::Hasher::new();
    h.update(b"pp-tth-checkpoint-input-v2\0");
    for (k, v) in std::iter::once(&("symbolica", kernel.as_bytes())).chain(parts) {
        h.update(&(k.len() as u64).to_le_bytes());
        h.update(k.as_bytes());
        h.update(&(v.len() as u64).to_le_bytes());
        h.update(v);
    }
    h.finalize().to_hex().to_string()
}

/// A checkpoint directory bound to one input hash.
#[derive(Clone, Debug)]
pub struct Dir {
    pub path: PathBuf,
    pub input: String,
}

impl Dir {
    /// `PP_TTH_CHECKPOINT=DIR` (none: no checkpointing). Creates the directory and its `INPUT` stamp; refuses
    /// (exit [`EXIT_INPUT_MISMATCH`]) a directory stamped with another input hash.
    pub fn from_env(input: String) -> Result<Option<Self>, String> {
        let Some(p) = std::env::var_os("PP_TTH_CHECKPOINT") else { return Ok(None) };
        let d = Self { path: PathBuf::from(p), input };
        std::fs::create_dir_all(&d.path).map_err(|e| io(e, &d.path))?;
        let stamp = d.path.join("INPUT");
        let used = std::fs::read_dir(&d.path).map_err(|e| io(e, &d.path))?.next().is_some();
        if used && !stamp.exists() {
            eprintln!("checkpoint: {} is not empty and carries no INPUT stamp (not a v9 checkpoint); refusing", d.path.display());
            std::process::exit(EXIT_INPUT_MISMATCH);
        }
        match std::fs::read_to_string(&stamp) {
            Ok(s) if s.trim() == d.input => {}
            Ok(s) => {
                eprintln!(
                    "checkpoint: {} belongs to input {} but this run has input {}; refusing to resume",
                    d.path.display(),
                    s.trim(),
                    d.input
                );
                std::process::exit(EXIT_INPUT_MISMATCH);
            }
            Err(_) => atomic_write(&stamp, format!("{}\n", d.input).as_bytes())?,
        }
        Ok(Some(d))
    }

    pub fn join(&self, name: &str) -> PathBuf {
        self.path.join(name)
    }

    /// Write the post-selection snapshot: `NAME.rrsess` (RustRed bytes), then `NAME.json` (sidecar, the commit
    /// marker: written last, carries the byte count and blake3 of the bytes and the input hash).
    pub fn write_snapshot(&self, name: &str, bytes: &[u8], mut meta: Value) -> Result<Value, String> {
        let t = std::time::Instant::now();
        let bin = self.join(&format!("{name}.rrsess"));
        atomic_write(&bin, bytes)?;
        meta["input"] = json!(self.input);
        meta["bytes"] = json!(bytes.len());
        meta["bytes_blake3"] = json!(blake3_hex(bytes));
        meta["schema"] = json!("pp-tth-selection-snapshot-v1");
        let side = self.join(&format!("{name}.json"));
        atomic_write(&side, &serde_json::to_vec_pretty(&meta).map_err(|e| e.to_string())?)?;
        let secs = t.elapsed().as_secs_f64();
        eprintln!("checkpoint: snapshot {name}: {} bytes written in {secs:.2} s", bytes.len());
        Ok(json!({"bytes": bytes.len(), "write_seconds": secs}))
    }

    /// Read a committed snapshot; `None` when absent. A sidecar with another input hash or bytes that do not
    /// match it are refused (exit [`EXIT_INPUT_MISMATCH`] resp. an error), never ignored.
    pub fn read_snapshot(&self, name: &str) -> Result<Option<(Vec<u8>, Value)>, String> {
        let side = self.join(&format!("{name}.json"));
        let Ok(raw) = std::fs::read(&side) else { return Ok(None) };
        let meta: Value = serde_json::from_slice(&raw).map_err(|e| format!("{}: {e}", side.display()))?;
        if meta["input"].as_str() != Some(self.input.as_str()) {
            eprintln!("checkpoint: snapshot {} has input {}, run has {}; refusing", side.display(), meta["input"], self.input);
            std::process::exit(EXIT_INPUT_MISMATCH);
        }
        let bin = self.join(&format!("{name}.rrsess"));
        let bytes = std::fs::read(&bin).map_err(|e| io(e, &bin))?;
        if meta["bytes_blake3"].as_str() != Some(blake3_hex(&bytes).as_str()) {
            return Err(format!("{}: bytes do not match the sidecar checksum", bin.display()));
        }
        Ok(Some((bytes, meta)))
    }

    /// JSON cache: return the stored value or compute, store atomically and return it.
    pub fn cached<T: serde::Serialize + serde::de::DeserializeOwned>(
        &self,
        name: &str,
        make: impl FnOnce() -> Result<T, String>,
    ) -> Result<T, String> {
        let path = self.join(name);
        if let Ok(raw) = std::fs::read(&path) {
            return serde_json::from_slice(&raw).map_err(|e| format!("{}: {e}", path.display()));
        }
        let v = make()?;
        atomic_write(&path, &serde_json::to_vec(&v).map_err(|e| e.to_string())?)?;
        Ok(v)
    }
}

/// Peak and current resident memory of this process (kB), from /proc.
pub fn mem_kib(key: &str) -> u64 {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|s| s.lines().find(|l| l.starts_with(key)).and_then(|l| l.split_whitespace().nth(1)?.parse().ok()))
        .unwrap_or(0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_kernel_move_changes_the_input_hash() {
        let parts: &[(&str, &[u8])] = &[("manifest", b"{}")];
        assert_eq!(input_hash(parts), bound_hash(crate::SYMBOLICA_REV, parts));
        assert_ne!(input_hash(parts), bound_hash("another revision", parts));
    }
}
