//! Independent Cartesian tensor-integration input for the abelian gg colour coefficient.
use pp_tth::kinematics::{Orientation, PhaseSpacePoint};
use serde::Deserialize;
use std::{error::Error, fs::File, io::BufReader};

#[path = "abelian_gluon_hard/cartesian.rs"]
mod cartesian;

#[derive(Deserialize)]
struct Event {
    event: String,
    channel: String,
    point: Chart,
}

#[derive(Deserialize)]
struct Chart {
    h: String,
    coordinates: [String; 5],
}

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let [file, orientation] = args.as_slice() else {
        return Err("expected a gluon kinematic manifest and positive|negative orientation".into());
    };
    let sign = match orientation.as_str() {
        "positive" => Orientation::Positive,
        "negative" => Orientation::Negative,
        _ => return Err("expected positive|negative orientation".into()),
    };
    let input: Event = serde_json::from_reader(BufReader::new(File::open(file)?))?;
    if input.channel != "gg" {
        return Err("the abelian tensor projection requires gluon fusion".into());
    }
    let to_f64 = |s: &str| {
        s.parse::<rug::Rational>()
            .map(|v| symbolica::prelude::Rational::from(v).to_f64())
    };
    let [s, t13, t14, t23, t24] = &input.point.coordinates;
    let point = PhaseSpacePoint::from_invariants(
        [
            to_f64(s)?,
            to_f64(t13)?,
            to_f64(t14)?,
            to_f64(t23)?,
            to_f64(t24)?,
        ],
        1.,
        to_f64(&input.point.h)?.sqrt(),
        sign,
    )?;
    cartesian::write(
        &point,
        &input.event,
        &input.point.coordinates,
        &input.point.h,
    )
}
