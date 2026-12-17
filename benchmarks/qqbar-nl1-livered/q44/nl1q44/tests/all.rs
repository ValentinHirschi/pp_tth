//! Single integration-test harness (one test executable keeps the build small): contract, fast44 and end-to-end
//! tests as modules. Run: cargo test --release --offline --locked --test nl1q44-tests [-- --include-ignored]
#[path = "contract.rs"]
mod contract;
#[path = "end_to_end.rs"]
mod end_to_end;
#[path = "fast44.rs"]
mod fast44;
