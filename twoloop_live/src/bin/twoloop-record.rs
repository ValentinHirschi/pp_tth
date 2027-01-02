//! `twoloop-record SETTINGS.json FOLDER`: makes the folder of a chart, once.
fn main() {
    let arguments = std::env::args().collect::<Vec<_>>();
    let [_, settings, folder] = &arguments[..] else {
        eprintln!("usage: twoloop-record SETTINGS.json FOLDER");
        std::process::exit(2);
    };
    let run = || -> Result<(), Box<dyn std::error::Error>> {
        let settings = serde_json::from_slice(&std::fs::read(settings)?)?;
        twoloop_live::record::make(&settings, folder.as_ref(), &|line| println!("{line}"))?;
        Ok(())
    };
    if let Err(error) = run() {
        eprintln!("twoloop-record: {error}");
        std::process::exit(1);
    }
}
