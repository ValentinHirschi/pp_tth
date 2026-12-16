//! Process resource measurement for the timing/control binary (not used by the contract path).
//! Linux (x86_64/aarch64, glibc or musl): getrusage (self and waited-for children; CPU in microseconds, peak RSS in KiB)
//! and sched_getaffinity through the libc symbols std already links. No clock-tick assumption.
//! Other platforms: every function returns Err("unsupported").

#[derive(Clone, Copy, Debug, Default)]
pub struct Usage {
    /// user + system CPU seconds
    pub cpu_s: f64,
    pub user_s: f64,
    pub sys_s: f64,
    /// peak resident set size, KiB
    pub maxrss_kib: i64,
}

#[cfg(target_os = "linux")]
mod imp {
    #[repr(C)]
    #[derive(Clone, Copy)]
    struct Timeval {
        sec: i64,
        usec: i64,
    }
    #[repr(C)]
    struct Rusage {
        utime: Timeval,
        stime: Timeval,
        rest: [i64; 14],
    }
    unsafe extern "C" {
        fn getrusage(who: i32, usage: *mut Rusage) -> i32;
        fn sched_getaffinity(pid: i32, size: usize, mask: *mut u8) -> i32;
    }
    pub fn usage(who: i32) -> Result<super::Usage, String> {
        let mut r = Rusage { utime: Timeval { sec: 0, usec: 0 }, stime: Timeval { sec: 0, usec: 0 }, rest: [0; 14] };
        // SAFETY: r is a properly sized, writable struct rusage for 64-bit Linux.
        let rc = unsafe { getrusage(who, &mut r) };
        if rc != 0 {
            return Err("getrusage failed".into());
        }
        let u = r.utime.sec as f64 + r.utime.usec as f64 * 1e-6;
        let s = r.stime.sec as f64 + r.stime.usec as f64 * 1e-6;
        Ok(super::Usage { cpu_s: u + s, user_s: u, sys_s: s, maxrss_kib: r.rest[0] })
    }
    pub fn affinity() -> Result<Vec<usize>, String> {
        let mut m = vec![0u8; 1024];
        // SAFETY: m is a writable buffer of the size passed; pid 0 = calling thread.
        let rc = unsafe { sched_getaffinity(0, m.len(), m.as_mut_ptr()) };
        if rc < 0 {
            return Err("sched_getaffinity failed".into());
        }
        Ok((0..m.len() * 8).filter(|i| m[i / 8] >> (i % 8) & 1 == 1).collect())
    }
}

#[cfg(all(target_os = "linux", target_pointer_width = "64"))]
pub fn self_usage() -> Result<Usage, String> {
    imp::usage(0)
}
#[cfg(all(target_os = "linux", target_pointer_width = "64"))]
pub fn children_usage() -> Result<Usage, String> {
    imp::usage(-1)
}
#[cfg(all(target_os = "linux", target_pointer_width = "64"))]
pub fn affinity() -> Result<Vec<usize>, String> {
    imp::affinity()
}
#[cfg(not(all(target_os = "linux", target_pointer_width = "64")))]
pub fn self_usage() -> Result<Usage, String> {
    Err("unsupported".into())
}
#[cfg(not(all(target_os = "linux", target_pointer_width = "64")))]
pub fn children_usage() -> Result<Usage, String> {
    Err("unsupported".into())
}
#[cfg(not(all(target_os = "linux", target_pointer_width = "64")))]
pub fn affinity() -> Result<Vec<usize>, String> {
    Err("unsupported".into())
}

/// Peak resident set (VmHWM, KiB) of the calling process from /proc/self/status (Linux). Reported next to the
/// getrusage value because ru_maxrss was observed to read 0 for these binaries on the measurement host.
pub fn vmhwm_kib() -> Result<i64, String> {
    let s = std::fs::read_to_string("/proc/self/status").map_err(|_| "unsupported".to_string())?;
    s.lines()
        .find_map(|l| l.strip_prefix("VmHWM:"))
        .and_then(|v| v.trim().trim_end_matches("kB").trim().parse().ok())
        .ok_or_else(|| "unsupported".to_string())
}
