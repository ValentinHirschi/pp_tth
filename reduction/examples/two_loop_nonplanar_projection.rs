//! Usage: two_loop_nonplanar_projection source.json output.json family-classification.json [ordinary-uncut.json ...] [native-seven-line-contacts.json] [full-native-numerator.json.gz].
use pp_tth_reduction::two_loop_nf::nonplanar;
use serde_json::Value;
use std::{
    fs,
    io::{BufReader, Read},
    path::Path,
};
fn read(path: &str) -> Result<Value, String> {
    let file = fs::File::open(path).map_err(|e| format!("{path}: {e}"))?;
    let stream: Box<dyn Read> = if Path::new(path).extension().is_some_and(|v| v == "gz") {
        Box::new(flate2::read::GzDecoder::new(file))
    } else {
        Box::new(file)
    };
    serde_json::from_reader(BufReader::new(stream)).map_err(|e| format!("{path}: {e}"))
}
fn main() -> Result<(), String> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.len() < 3 {
        return Err(
            "usage: source.json output.json family-classification.json [ordinary-uncut.json ...] [native-seven-line-contacts.json] [full-native-numerator.json.gz]"
                .into(),
        );
    }
    let source = read(&args[0])?;
    let classification = read(&args[2])?;
    let ordinary = args[3..]
        .iter()
        .map(|path| read(path))
        .collect::<Result<Vec<_>, _>>()?;
    let result = nonplanar::project(&source, &classification, &ordinary)?;
    fs::write(
        &args[1],
        serde_json::to_vec_pretty(&result).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())
}
