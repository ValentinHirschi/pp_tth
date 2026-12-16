pub mod alg;
pub mod event;
pub mod kin;
pub mod phys;
pub mod sjson;

/// Stable public schema prefix of every file this package writes.
pub const SCHEMA_PREFIX: &str = "qqbar-light-s-channel36";

/// Sources compiled into this executable (package-relative path, bytes). Their sha256 values are
/// written into every output as provenance, so outputs never depend on hashing the binary.
pub const SOURCES: [(&str, &[u8]); 9] = [
    ("Cargo.toml", include_bytes!("../Cargo.toml")),
    ("Cargo.lock", include_bytes!("../Cargo.lock")),
    ("src/alg.rs", include_bytes!("alg.rs")),
    ("src/event.rs", include_bytes!("event.rs")),
    ("src/kin.rs", include_bytes!("kin.rs")),
    ("src/lib.rs", include_bytes!("lib.rs")),
    ("src/main.rs", include_bytes!("main.rs")),
    ("src/phys.rs", include_bytes!("phys.rs")),
    ("src/sjson.rs", include_bytes!("sjson.rs")),
];

/// {path: sha256} of the compiled sources and the sha256 of their compact sorted listing.
pub fn source_manifest() -> serde_json::Value {
    let mut m = serde_json::Map::new();
    for (p, b) in SOURCES.iter() {
        m.insert(p.to_string(), serde_json::json!(phys::sha_hex(b)));
    }
    let v = serde_json::Value::Object(m);
    serde_json::json!({"package": SCHEMA_PREFIX, "version": env!("CARGO_PKG_VERSION"), "files_sha256": v, "manifest_sha256": phys::sha_hex(phys::compact(&v).as_bytes())})
}

#[cfg(target_os = "linux")]
mod clk {
    // POSIX clocks through the C library that std already links (no extra dependency). Linux x86_64/aarch64 ABI.
    #[repr(C)]
    pub struct Timespec {
        pub tv_sec: std::os::raw::c_long,
        pub tv_nsec: std::os::raw::c_long,
    }
    extern "C" {
        pub fn clock_gettime(clk: i32, ts: *mut Timespec) -> i32;
        pub fn clock_getres(clk: i32, ts: *mut Timespec) -> i32;
    }
    pub const PROCESS_CPUTIME: i32 = 2;
    pub const THREAD_CPUTIME: i32 = 3;
    pub fn read(clk: i32, res: bool) -> f64 {
        let mut t = Timespec { tv_sec: 0, tv_nsec: 0 };
        let rc = unsafe { if res { clock_getres(clk, &mut t) } else { clock_gettime(clk, &mut t) } };
        if rc == 0 { t.tv_sec as f64 + t.tv_nsec as f64 * 1e-9 } else { f64::NAN }
    }
}
/// CPU seconds of the calling thread (one math thread): clock_gettime(CLOCK_THREAD_CPUTIME_ID), i.e. the scheduler's
/// exact runtime of this thread including the current slice (not tick-sampled). Linux only; NaN elsewhere.
pub fn thread_cpu_s() -> f64 {
    #[cfg(target_os = "linux")]
    {
        clk::read(clk::THREAD_CPUTIME, false)
    }
    #[cfg(not(target_os = "linux"))]
    {
        f64::NAN
    }
}
/// CPU seconds (user+sys) of the whole process, all threads: clock_gettime(CLOCK_PROCESS_CPUTIME_ID). Linux only; NaN elsewhere.
pub fn proc_cpu_s() -> f64 {
    #[cfg(target_os = "linux")]
    {
        clk::read(clk::PROCESS_CPUTIME, false)
    }
    #[cfg(not(target_os = "linux"))]
    {
        f64::NAN
    }
}
/// Definitions and reported resolutions (clock_getres) of the clocks used in every timing field.
pub fn clock_info() -> serde_json::Value {
    #[cfg(target_os = "linux")]
    let (rt, rp) = (clk::read(clk::THREAD_CPUTIME, true), clk::read(clk::PROCESS_CPUTIME, true));
    #[cfg(not(target_os = "linux"))]
    let (rt, rp) = (f64::NAN, f64::NAN);
    serde_json::json!({
        "wall": "std::time::Instant (monotonic clock), elapsed seconds",
        "thread_cpu": "clock_gettime(CLOCK_THREAD_CPUTIME_ID): CPU time of the single math thread (user+sys), seconds",
        "process_cpu": "clock_gettime(CLOCK_PROCESS_CPUTIME_ID): CPU time of all threads of the process (user+sys), seconds",
        "thread_cpu_reported_resolution_s": rt, "process_cpu_reported_resolution_s": rp,
        "note": "CPU <= wall for one thread up to clock-read skew (two clocks are read one after the other, < 1 us apart); values are printed at full binary64 precision, not at the clocks' accuracy"
    })
}
/// Peak resident set (KiB). Linux only; 0 elsewhere.
pub fn peak_rss_kib() -> u64 {
    #[cfg(target_os = "linux")]
    {
        std::fs::read_to_string("/proc/self/status")
            .ok()
            .and_then(|s| s.lines().find(|l| l.starts_with("VmHWM")).and_then(|l| l.split_whitespace().nth(1)?.parse().ok()))
            .unwrap_or(0)
    }
    #[cfg(not(target_os = "linux"))]
    {
        0
    }
}
