//! `twoloop-data`: the same commands as `pp_tth data`, without the rest of the library.
fn main() -> std::process::ExitCode {
    match twoloop_data::cli::run(std::env::args().skip(1)) {
        Ok(good) => std::process::ExitCode::from(!good as u8),
        Err(error) => {
            eprintln!("{error}");
            std::process::ExitCode::from(2)
        }
    }
}
