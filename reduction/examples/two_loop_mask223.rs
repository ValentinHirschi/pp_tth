//! Physical IBP reduction of native mask223 in D0937/D0496. No coefficient oracle is used in the RustRed check.
use mask223::parametric::daughters;
use pp_tth_reduction::two_loop_nf::nonplanar::mask223;
use serde_json::Value;
use std::{
    fs,
    io::{BufReader, Read},
    path::Path,
};
fn read(path: &str) -> Result<Value, String> {
    let file = fs::File::open(path).map_err(|e| e.to_string())?;
    let reader: Box<dyn Read> = if Path::new(path).extension().is_some_and(|e| e == "gz") {
        Box::new(flate2::read::GzDecoder::new(file))
    } else {
        Box::new(file)
    };
    serde_json::from_reader(BufReader::new(reader)).map_err(|e| e.to_string())
}
fn published(points: &Value, name: &str) -> Result<[rug::Rational; 6], String> {
    let r = &points["points"][name];
    let mut chart = vec![r["higgs_mass_squared_over_mt_squared"].clone()];
    chart.extend(
        r["native_chart"]
            .as_array()
            .ok_or("invalid published chart")?
            .iter()
            .cloned(),
    );
    let q = chart
        .iter()
        .map(|v| {
            v.as_str()
                .ok_or("invalid rational")?
                .parse()
                .map_err(|_| "invalid rational")
        })
        .collect::<Result<Vec<_>, _>>()?;
    q.try_into().map_err(|_| "expected six coordinates".into())
}
fn main() -> Result<(), String> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() == 4 && a[0] == "five-to-four" {
        let out = daughters::five_to_four(&read(&a[1])?, &read(&a[2])?)?;
        return fs::write(&a[3], serde_json::to_vec(&out).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string());
    }
    if a.len() == 5 && a[0] == "six-line" {
        let out =
            mask223::parametric::daughters::transfer(&read(&a[1])?, &read(&a[2])?, &read(&a[3])?)?;
        return fs::write(&a[4], serde_json::to_vec(&out).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string());
    }
    if a.len() == 5 && (a[0] == "verify-six-line" || a[0] == "verify-descendants") {
        let points = read(&a[3])?;
        let class = read(&a[1])?;
        let table = read(&a[2])?;
        let mut first = published(&points, "paper1")?;
        let out = if table["schema"] == daughters::FOUR_LINE_SCHEMA {
            let mut second = published(&points, "paper2")?;
            first[0] = rug::Rational::from((1_562_500, 3_003_289));
            second[0] = first[0].clone();
            daughters::verify_at_points(
                &class,
                &table,
                [
                    ("fixed-mass-paper1", &first),
                    ("fixed-mass-paper2", &second),
                ],
            )?
        } else if table["schema"] == daughters::PACKED_SCHEMA {
            let second = published(&points, "paper2")?;
            daughters::verify_at_points(
                &class,
                &table,
                [("Agarwal-paper1", &first), ("Agarwal-paper2", &second)],
            )?
        } else {
            daughters::verify(&class, &table, first)?
        };
        return fs::write(&a[4], serde_json::to_vec(&out).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string());
    }
    if a.len() == 5 && a[0] == "exact-shifted" {
        let proof = mask223::parametric::exact(&read(&a[1])?, &read(&a[2])?, &read(&a[3])?)?;
        return fs::write(
            &a[4],
            serde_json::to_vec(&proof).map_err(|e| e.to_string())?,
        )
        .map_err(|e| e.to_string());
    }
    if a.len() == 4 && a[0] == "verify-polynomial" {
        let class = read(&a[1])?;
        let table = read(&a[2])?;
        let proof = if table["schema"] == daughters::PACKED_SCHEMA
            || table["schema"] == daughters::FOUR_LINE_SCHEMA
        {
            daughters::certify_packed(&class, &table)?
        } else {
            mask223::parametric::certify(&class, &table)?
        };
        return fs::write(
            &a[3],
            serde_json::to_vec(&proof).map_err(|e| e.to_string())?,
        )
        .map_err(|e| e.to_string());
    }
    if !(4..=6).contains(&a.len()) || a.get(5).is_some_and(|mode| mode != "parametric") {
        return Err("usage: classification.json complete-upper.json.gz full-native-source.json.gz output.json [published-points.json [parametric]]".into());
    }
    let classification = read(&a[0])?;
    let upper = read(&a[1])?;
    let native = read(&a[2])?;
    let data = if let Some(p) = a.get(4) {
        let points = read(p)?;
        let action = if a.len() == 6 {
            mask223::parametric::reconstruct
        } else {
            mask223::verify
        };
        action(
            &classification,
            &upper,
            &native,
            published(&points, "paper1")?,
        )?
    } else {
        mask223::transfer(&classification, &upper, &native)?
    };
    fs::write(&a[3], serde_json::to_vec(&data).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())
}
