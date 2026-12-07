//! Ordinary uncut finite-field probe for the common D0937/D0939 nonplanar family.
use pp_tth_reduction::two_loop_nf::nonplanar;
use serde_json::Value;
use std::{fs, path::Path};
use symbolica::prelude::Rational;
fn read(path: &str) -> Result<Value, String> {
    serde_json::from_slice(&fs::read(path).map_err(|e| e.to_string())?).map_err(|e| e.to_string())
}
fn rationals(values: &[Value]) -> Result<[rug::Rational; 6], String> {
    values
        .iter()
        .map(|v| {
            v.as_str()
                .ok_or("expected exact rational")?
                .parse::<rug::Rational>()
                .map_err(|_| "invalid rational")
        })
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| "expected [h,s,t13,t14,t23,t24]".into())
}
fn main() -> Result<(), String> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    let exact = a.len() == 5 && a[4] == "exact";
    if !exact && !(7..=8).contains(&a.len()) {
        return Err("usage: two_loop_nonplanar family-classification.json archived-D0409-source.json published-points.json output.json (exact | undotted-rank dotted-rank pilot|verify|certificate|mixed-certificate [signed-targets.json])".into());
    }
    let classification = read(&a[0])?;
    let doc = read(&a[1])?;
    let paper = read(&a[2])?;
    let archived = &doc["physical_point"];
    let mut p = vec![paper["points"]["paper1"]["higgs_mass_squared_over_mt_squared"].clone()];
    p.extend(
        paper["points"]["paper1"]["native_chart"]
            .as_array()
            .ok_or("missing paper1 chart")?
            .iter()
            .cloned(),
    );
    let events = [
        (
            archived["id"]
                .as_str()
                .ok_or("missing archived id")?
                .to_string(),
            rationals(
                archived["coordinates"]
                    .as_array()
                    .ok_or("missing archived coordinates")?,
            )?,
        ),
        ("Agarwal-paper1".into(), rationals(&p)?),
    ];
    let out = if exact {
        nonplanar::exact(&classification, &events)?
    } else {
        let events = events.map(|(id, coordinates)| (id, coordinates.map(Rational::from)));
        let rank = a[4].parse().map_err(|_| "invalid maximum undotted rank")?;
        let dot = a[5].parse().map_err(|_| "invalid maximum dotted rank")?;
        let mode = match a[6].as_str() {
            "pilot" => nonplanar::Mode::Pilot,
            "verify" => nonplanar::Mode::Verify,
            "certificate" => nonplanar::Mode::Certificate,
            "mixed-certificate" => nonplanar::Mode::MixedCertificate,
            _ => return Err("expected pilot, verify, certificate or mixed-certificate".into()),
        };
        let input = a.get(7).map(|path| read(path)).transpose()?;
        let targets: Option<Vec<[i16; 11]>> = input
            .as_ref()
            .map(|v| {
                serde_json::from_value(v.get("targets").unwrap_or(v).clone())
                    .map_err(|e| e.to_string())
            })
            .transpose()?;
        nonplanar::measure(
            &classification,
            &events,
            rank,
            dot,
            mode,
            targets.as_deref(),
        )?
    };
    let path = Path::new(&a[3]);
    let tmp = path.with_extension(format!("tmp-{}", std::process::id()));
    fs::write(
        &tmp,
        serde_json::to_vec_pretty(&out).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    fs::rename(tmp, path).map_err(|e| e.to_string())
}
