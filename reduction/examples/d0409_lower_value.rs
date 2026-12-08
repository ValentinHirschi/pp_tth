//! Match the five ordinary D0409 daughter master pairs to the crossed T1 physical canonical transport.
use rug::{Float, Rational as Q};
use serde_json::json;
use std::{collections::BTreeMap, path::Path};
#[allow(dead_code)]
#[path = "d0409_e12/series.rs"]
mod series;
use series::*;
#[path = "d0409_outer_weights/poly.rs"]
#[allow(dead_code)]
mod poly;
fn paper_basis(raw: &str) -> Vec<&str> {
    raw.lines()
        .map(str::trim)
        .filter(|l| l.starts_with("Topology[{"))
        .collect()
}
fn main() -> Result<(), String> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    if args.len() != 9 {
        return Err("usage: d0409_lower_value matched-masters.json independent-sources.json T1/basis.m output.json fit87 fit151 fit211 fit213 fit214".into());
    }
    let mut table = read(&args[0])?;
    attach_alternate(&mut table, &read(&args[1])?)?;
    let basis_bytes = std::fs::read(&args[2]).map_err(|e| e.to_string())?;
    let basis = paper_basis(std::str::from_utf8(&basis_bytes).map_err(|e| e.to_string())?);
    let chart = table["top_crossed_paper_chart"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| q(x.as_str().unwrap()))
        .collect::<Result<Vec<_>, _>>()?;
    let (v12, v23, v34, v45, v15, m, h) = (
        &chart[0], &chart[1], &chart[2], &chart[3], &chart[4], &chart[5], &chart[6],
    );
    let rad = v12.clone() * v12 - 4i32 * m.clone() * h;
    let root_g = Float::with_val(320, &rad)
        .sqrt()
        .to_rational()
        .ok_or("positive crossed sqrtG1 unavailable")?;
    let t = table["six_line_targets"]
        .as_array()
        .unwrap()
        .iter()
        .find(|t| t["master"] == 78)
        .ok_or("sqrtC2 missing")?;
    let root_c = decimal(t["root_re"].as_str().unwrap())?;
    if decimal(t["root_im"].as_str().unwrap())? != 0 {
        return Err("sqrtC2 not on expected real sheet".into());
    }
    let mut sums = BTreeMap::<i32, (C, C, Q)>::new();
    let mut records = vec![];
    let mut covered = 0;
    for file in &args[4..] {
        let fit = read(file)?;
        if fit["event"] != table["native_event"]["coordinates"] || fit["complete"] != true {
            return Err("bad fitted source event".into());
        }
        let sec = fit["paper_sector"].as_u64().unwrap();
        for (idx, rv) in fit["published_rows"].as_array().unwrap().iter().enumerate() {
            let row = rv.as_u64().unwrap();
            let (power, geom, factor, form): (_, _, Q, &str) = match row {
                39 | 53 => (3, true, root_g.clone(), "(1-2 epsilon) epsilon^3 sqrtG1"),
                40 => (3, false, (h.clone() + v12) * v15, "epsilon^3 (h+v12) v15"),
                54 => (3, false, root_c.clone(), "epsilon^3 sqrtC2"),
                68 => (
                    4,
                    false,
                    -h.clone() + v15 - v23 + v45,
                    "epsilon^4 (-h+v15-v23+v45)",
                ),
                69 => (3, false, v15.clone() * v45, "epsilon^3 v15 v45"),
                70 => (4, false, v34.clone() + v45, "epsilon^4 (v34+v45)"),
                71 => (3, false, v34.clone() * v45, "epsilon^3 v34 v45"),
                72 => (
                    4,
                    false,
                    h.clone() - v15 + v23 + v34,
                    "epsilon^4 (h-v15+v23+v34)",
                ),
                73 => (3, false, (h.clone() + v23) * v34, "epsilon^3 (h+v23) v34"),
                _ => return Err("unexpected canonical master number".into()),
            };
            let definition = basis
                .get(row as usize - 1)
                .ok_or("published definition missing")?;
            let mask = definition
                .split("Topology[{")
                .nth(1)
                .and_then(|s| s.split('}').next())
                .ok_or("invalid published row")?
                .split(',')
                .enumerate()
                .filter(|(_, v)| v.trim() == "1")
                .fold(0u64, |m, (j, _)| m | 1 << j);
            if mask != sec || ((idx == 1) != definition.contains("/z5")) {
                return Err(format!(
                    "public basis disagrees with signed raw master for {sec}/{row}"
                ));
            }
            let source = table["canonical"]
                .as_array()
                .unwrap()
                .iter()
                .find(|r| r["published_row"] == row)
                .ok_or("unavailable crossed canonical integral")?;
            let mut weights = BTreeMap::<i32, C>::new();
            for j in 0..2 {
                let r = &fit["terms"][2 * idx + j];
                let n = strings(&r["numerator"])?;
                let mut d = strings(&r["denominator"])?;
                if geom {
                    d = poly::mul(&d, &vec![Q::from(1), Q::from(-2)]);
                }
                for (k, c) in laurent(&n, &d, power)? {
                    weights.entry(k).or_insert_with(zero)[j] = c / &factor;
                }
            }
            let depth = -*weights.keys().next().ok_or("missing raw physical weight")?;
            let mut pred = vec![];
            for k in -depth..=0 {
                let (mut a, mut b, mut err) = (zero(), zero(), Q::new());
                for (&j, w) in &weights {
                    let n = k - j;
                    if n < 0 {
                        continue;
                    }
                    let z = source["coefficients"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .find(|v| v["weight"] == n)
                        .ok_or_else(|| {
                            format!("missing published master {row} through weight {n}")
                        })?;
                    add(&mut a, &mul(w, &two(z, "re", "im")?));
                    add(&mut b, &mul(w, &two(z, "alternate_re", "alternate_im")?));
                    err += (w[0].clone().abs() + w[1].clone().abs())
                        * decimal(z["absolute_error"].as_str().unwrap())?;
                }
                let total = sums.entry(k).or_insert_with(|| (zero(), zero(), Q::new()));
                add(&mut total.0, &a);
                add(&mut total.1, &b);
                total.2 += &err;
                let diff = [a[0].clone() - &b[0], a[1].clone() - &b[1]];
                pred.push(json!({"epsilon":k,"value":f64c(&a),"alternate":f64c(&b),"signed_difference":f64c(&diff),"transport_error_bound":err.to_f64()}));
            }
            covered += 1;
            records.push(json!({"paper_sector":sec,"T1_master":row,"raw_source":if idx==0{"unit corner"}else{"unit corner with additional native D7=e11=rho5 denominator"},"canonical_factor":form,"published_basis_definition":definition,"highest_required_weight":depth,"values":pred}));
        }
    }
    let totals=sums.into_iter().map(|(k,(a,b,e))|json!({"epsilon":k,"value":f64c(&a),"decimal":display_precision(&a),"alternate_decimal":display_precision(&b),"signed_s4_minus_s0":f64c(&[a[0].clone()-b[0].clone(),a[1].clone()-b[1].clone()]),"transport_error_bound":e.to_f64()})).collect::<Vec<_>>();
    let result = json!({"schema":"pp-tth.d0409.below215.canonical-projection.v1","event":table["native_event"],"crossed_paper_chart":table["top_crossed_paper_chart"],"crossing_witness":table["native_routing_witness"],"T1_basis_blake3":blake3::hash(&basis_bytes).to_hex().to_string(),"raw_mu11_definition":"Not used for these ten lower rows; they use the scalar corner and one extra rho5.","sqrtG1_radicand":rad.to_string(),"sqrtG1_positive_physical":Float::with_val(256,&root_g).to_string_radix(10,Some(60)),"sqrtC2_positive_physical":t["root_re"],"matched_directions":covered,"scope":"Contribution from the five new daughter master pairs to the already-published T1-sector-215 proper part. Further proper daughters are unresolved.","rows":records,"sum":totals});
    let mut bytes = serde_json::to_vec_pretty(&result).map_err(|e| e.to_string())?;
    bytes.push(b'\n');
    std::fs::write(Path::new(&args[3]), bytes).map_err(|e| e.to_string())?;
    println!("{}", result["sum"].as_array().unwrap().last().unwrap());
    Ok(())
}
