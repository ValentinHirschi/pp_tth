//! Stopping a calculation from outside, for a caller that waits for Ctrl-C.
//!
//! [`run`] gives the calculation of this thread a flag; the long loops of this crate and of `quark_nl1` call [`check`], which
//! leaves the calculation once the flag is set. Without a flag `check` costs one look at a thread-local value and does nothing.
//! The calculation is left by unwinding, without a panic message. Nothing partial comes out, and the next call is not affected:
//! `check` is never called while a shared table is being filled.
use std::any::Any;
use std::cell::RefCell;
use std::panic::{catch_unwind, resume_unwind, AssertUnwindSafe};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Arc;

thread_local! { static FLAG: RefCell<Option<Arc<AtomicBool>>> = const { RefCell::new(None) }; }

/// The calculation was left because its flag was set.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Stopped;

/// Runs `f` on this thread; `Err(Stopped)` if `flag` was set and seen before `f` was done. Other panics go on as before.
pub fn run<T>(flag: &Arc<AtomicBool>, f: impl FnOnce() -> T) -> Result<T, Stopped> {
    struct Reset(Option<Arc<AtomicBool>>);
    impl Drop for Reset { fn drop(&mut self) { FLAG.with(|x| *x.borrow_mut() = self.0.take()); } }
    let _reset = Reset(FLAG.with(|x| x.borrow_mut().replace(flag.clone())));
    catch_unwind(AssertUnwindSafe(|| { check(); f() })).map_err(|e| if is_stop(&*e) { Stopped } else { resume_unwind(e) })
}

/// Leaves the calculation if the flag of this thread is set.
#[inline]
pub fn check() {
    if FLAG.with(|x| x.borrow().as_ref().is_some_and(|f| f.load(Ordering::Relaxed))) { resume_unwind(Box::new(Stopped)); }
}

/// Whether what `catch_unwind` caught is a stop. Whoever catches panics on the way must hand it on with `resume_unwind`.
pub fn is_stop(caught: &(dyn Any + Send)) -> bool { caught.is::<Stopped>() }

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn a_set_flag_leaves_and_an_unset_one_does_not() {
        let flag = Arc::new(AtomicBool::new(false));
        assert_eq!(run(&flag, || { check(); 7 }), Ok(7));
        assert_eq!(run(&flag, || { flag.store(true, Ordering::Relaxed); check(); 7 }), Err(Stopped));
        assert_eq!(run(&flag, || 7), Err(Stopped));
        // Outside of `run` the flag is gone.
        check();
    }
}
