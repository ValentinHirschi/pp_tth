//! Small helpers that several modules use.
use crate::error::{Error, Result};
use rug::{Complex, Float, Rational};
use std::path::Path;

/// Bits of the sums of coefficients and integrals.
pub(crate) const WORKING_BITS: u32 = 400;

/// CPU seconds of this thread so far; 0 where the system does not tell.
pub(crate) fn thread_seconds() -> f64 {
    let text = std::fs::read_to_string("/proc/thread-self/schedstat").unwrap_or_default();
    text.split(' ').next().and_then(|x| x.parse::<f64>().ok()).unwrap_or(0.0) * 1e-9
}

/// A file of a chart folder, unpacked if its name ends in `.gz`, after a look at its digest.
pub(crate) fn read(folder: &Path, name: &str, digest: Option<&String>) -> Result<Vec<u8>> {
    let path = folder.join(name);
    let bytes = std::fs::read(&path).map_err(|e| Error::Data(format!("{}: {e}", path.display())))?;
    let own = blake3::hash(&bytes).to_hex().to_string();
    if digest.is_some_and(|d| *d != own) {
        return Err(Error::Data(format!("{}: changed or damaged", path.display())));
    }
    if !name.ends_with(".gz") {
        return Ok(bytes);
    }
    let mut out = vec![];
    std::io::Read::read_to_end(&mut flate2::read::GzDecoder::new(&bytes[..]), &mut out)
        .map_err(|e| Error::Data(format!("{}: {e}", path.display())))?;
    Ok(out)
}

pub(crate) fn fraction(text: &str) -> Result<Rational> {
    text.parse().map_err(|_| Error::Data(format!("{text:?} is not a fraction")))
}

/// A fault of the program (a panic) in one chart or transport as a refusal, so that it does not end a
/// call of hours with the results of all others. Standard error has the place in the program.
pub(crate) fn caught<T>(job: impl FnOnce() -> Result<T>) -> Result<T> {
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(job)).unwrap_or_else(|why| {
        let text = why.downcast_ref::<String>().map(String::as_str).or_else(|| why.downcast_ref::<&str>().copied());
        Err(Error::Internal(format!("a fault of the program, please report it: {}", text.unwrap_or("no message"))))
    })
}

/// The result of another thread, or its panic here.
pub(crate) fn joined<T>(result: std::thread::Result<T>) -> T {
    result.unwrap_or_else(|why| std::panic::resume_unwind(why))
}

/// `f(0), ..., f(count - 1)` on up to `threads` threads, in order.
pub(crate) fn parallel<T: Send>(threads: usize, count: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let next = std::sync::atomic::AtomicUsize::new(0);
    let work = || {
        let mut mine = vec![];
        loop {
            let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            if i >= count {
                return mine;
            }
            mine.push((i, f(i)));
        }
    };
    let mut all = std::thread::scope(|scope| {
        let workers = (1..threads.clamp(1, count.max(1))).map(|_| scope.spawn(work));
        let workers = workers.collect::<Vec<_>>();
        let mut all = work();
        for worker in workers {
            all.extend(joined(worker.join()));
        }
        all
    });
    all.sort_by_key(|x| x.0);
    all.into_iter().map(|x| x.1).collect()
}

pub(crate) fn modulus(z: &Complex) -> f64 {
    Complex::with_val(64, z.abs_ref()).real().to_f64()
}

pub(crate) fn distance(a: &Complex, b: &Complex) -> f64 {
    modulus(&Complex::with_val(WORKING_BITS, a - b))
}

/// A number in hexadecimal notation, as the stored integrals are written.
pub(crate) fn hexadecimal(text: &str) -> Result<Float> {
    let parsed = Float::parse_radix(text, 16);
    let parsed = parsed.map_err(|_| Error::Data(format!("{text:?} is no number")))?;
    Ok(Float::with_val(WORKING_BITS, parsed))
}
