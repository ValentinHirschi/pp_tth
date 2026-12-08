//! Compute the complete S215 quartic pole as a GMP rational identity with the published T1 weight-zero constants.
use rug::Rational as Q;
use serde_json::{Value, json};
use std::collections::BTreeMap;
#[allow(dead_code)]
#[path = "d0409_outer_weights/poly.rs"]
mod poly;
#[allow(dead_code)]
#[path = "d0409_e12/series.rs"]
mod series;
use series::*;
fn coefficient(n: &[Q], d: &[Q]) -> Result<Q, String> {
    let b = d.iter().position(|v| v != &0).ok_or("empty denominator")? as i32;
    let Some(a) = n.iter().position(|v| v != &0) else {
        return Ok(Q::new());
    };
    let v = a as i32 - b;
    if v < -4 {
        return Err("requires a higher master Taylor weight in the quartic pole".into());
    }
    Ok(if v == -4 {
        n[a].clone() / &d[b as usize]
    } else {
        Q::new()
    })
}
fn published(source: &str) -> Result<BTreeMap<usize, Q>, String> {
    let mut values = BTreeMap::new();
    for part in source.split("master[T1,").skip(1) {
        let (id, rest) = part
            .split_once(",0]->")
            .ok_or("invalid literal weight-zero row")?;
        let n = rest
            .split(|c: char| !c.is_ascii_digit() && c != '-' && c != '/')
            .next()
            .unwrap();
        values.insert(id.parse::<usize>().map_err(|e| e.to_string())?, q(n)?);
    }
    if values.len() != 111 {
        return Err("published T1 vector must have 111 constants".into());
    }
    Ok(values)
}
fn encode(c: &C) -> Value {
    json!({"exact":c.each_ref().map(ToString::to_string),"value":f64c(c),"is_exactly_zero":c==&zero()})
}
fn add_direction(
    weights: &mut C,
    c: &Value,
    links: &Value,
    base: &BTreeMap<usize, Q>,
) -> Result<(), String> {
    let label = c["raw_master"].as_str().ok_or("raw master label missing")?;
    let j = match c["component"].as_str() {
        Some("real") => 0,
        Some("imaginary") => 1,
        _ => return Err("bad complex lane".into()),
    };
    let n = strings(&c["numerator"])?;
    let d = strings(&c["denominator"])?;
    let mut found = false;
    for l in links
        .as_array()
        .ok_or("missing rotation")?
        .iter()
        .filter(|l| l["raw"] == label)
    {
        found = true;
        let row = l["canonical"].as_u64().unwrap() as usize;
        let nn = poly::mul(&n, &strings(&l["numerator"])?);
        let dd = poly::mul(&d, &strings(&l["denominator"])?);
        let lead = coefficient(&nn, &dd)? * &base[&row];
        if lead != 0 && l["also_divide_by_root"] != "one" {
            return Err(format!(
                "surviving algebraic root in leading coefficient {row}"
            ));
        }
        weights[j] += lead;
    }
    if !found {
        return Err(format!("missing canonical transfer for {label}"));
    }
    Ok(())
}
fn main() -> Result<(), String> {
    let a = std::env::args().skip(1).collect::<Vec<_>>();
    if a.len() != 7 {
        return Err("usage: d0409_deep_pole deep-fit.json deep-physical.json ten-raw-fits.json 209-sunset.json original19.json pentagonbasis_weight0.m output.json".into());
    }
    let fit = read(&a[0])?;
    let physical = read(&a[1])?;
    let ten = read(&a[2])?;
    let sunset = read(&a[3])?;
    let original = read(&a[4])?;
    let bytes = std::fs::read_to_string(&a[5]).map_err(|e| e.to_string())?;
    let vector = published(&bytes)?;
    if vector[&1] != 1 || vector[&4] != Q::from((-1, 2)) || vector[&85] != 0 || vector[&86] != 0 {
        return Err("upper-master or exact-gamma constants differ".into());
    }
    if physical["highest_canonical_order_needed"]
        .as_u64()
        .is_none_or(|v| v > 4)
        || fit["event"] != physical["event"]["coordinates"]
    {
        return Err("wrong event or regulator valuation".into());
    }
    let links = &physical["linear_map_from_raw_directions_to_published_T1"];
    let mut lower = zero();
    for c in fit["terms"].as_array().unwrap() {
        add_direction(&mut lower, c, links, &vector)?;
    }
    let mut parts = BTreeMap::new();
    let mut sum = lower.clone();
    parts.insert("exact_full_lower_fit", encode(&lower));
    let all = fit["all_original_S215_proper"].as_bool().unwrap_or(false);
    let s95 = fit["complete_S95_proper"].as_bool().unwrap_or(false);
    if !all && !s95 {
        let q4 = |r: &Value, fac: i32| -> Result<C, String> {
            let mut out = zero();
            for (j, c) in r
                .as_array()
                .ok_or("missing signed T1[4] weight")?
                .iter()
                .enumerate()
            {
                out[j] = coefficient(&strings(&c["numerator"])?, &strings(&c["denominator"])?)?
                    * &vector[&4]
                    * fac;
            }
            Ok(out)
        };
        let s = q4(&sunset["canonical_source_coefficients"], 1)?;
        let direct = original["branches"]
            .as_array()
            .unwrap()
            .iter()
            .find(|r| r["branch"] == "D8-e12-215")
            .ok_or("missing original S215 analytic branch")?;
        let d = q4(&direct["rational_weights"], -2)?;
        add(&mut sum, &s);
        add(&mut sum, &d);
        parts.insert("additional_317_word_sunset", encode(&s));
        parts.insert("original_one_scale_word", encode(&d));
        parts.insert("sum_of_original_one_scale_plus_317_plus_3015", encode(&sum));
        let mut ten_total = zero();
        for f in ten["fits"].as_array().unwrap() {
            let sec = f["paper_sector"].as_u64().unwrap();
            for (i, c) in f["terms"].as_array().unwrap().iter().enumerate() {
                let mut x = c.clone();
                x["raw_master"] = json!(format!("S{}_{}", sec, if i < 2 { "unit" } else { "5" }));
                add_direction(&mut ten_total, &x, links, &vector)?;
            }
        }
        parts.insert("ten_canonical_predirections", encode(&ten_total));
        add(&mut sum, &ten_total);
    }
    if s95 && (vector[&78] != 0 || vector[&79] != 0) {
        return Err("unexpected S95 upper weight-zero constants".into());
    }
    parts.insert(
        if s95 {
            "two_upper_directions_T1_78_79"
        } else {
            "two_upper_directions_T1_85_86"
        },
        encode(&zero()),
    );
    let mut result = json!({"schema":"pp-tth.d0409.s215.published-weight-zero.v1","event":fit["event"],"regulator":"epsilon","power":-4,"publication_input":"Appendix A of 2312.08131 publishes explicit rational boundary constants. The authors obtained these constants from high-precision numerical AMFlow. The exact arithmetic identity here uses those published rational constants. Independent analytic gamma functions prove T1[1](0)=1 and T1[4](0)=-1/2.","literal_published_weight0_blake3":blake3::hash(bytes.as_bytes()).to_hex().to_string(),"used_weight_zero":vector.iter().filter(|&(r,_)|[1,4,5,6,7,8,9,10,17,18,19,22,23,24,25,26,39,40,53,54,68,69,70,71,72,73,85,86 ].contains(r)).map(|(&r,v)|(r,v.to_string())).collect::<BTreeMap<_,_>>(),"components":parts,"complete_signed_sector215_pole":encode(&sum),"all_proper_in_one_fit":all,"source_precision":"Exact rational representations of the incoming native numerator data; no magnitude threshold."});
    if s95 {
        let o = result.as_object_mut().unwrap();
        o.remove("all_proper_in_one_fit");
        o.remove("complete_signed_sector215_pole");
        result["complete_signed_sector95_pole"] = encode(&sum);
        result["schema"] = json!("pp-tth.d0409.s95.published-weight-zero.v1");
        result["used_weight_zero"] = json!(
            vector
                .iter()
                .filter(|&(r, _)| [
                    5, 6, 7, 8, 17, 18, 19, 20, 21, 39, 40, 41, 42, 43, 44, 45, 46, 78, 79
                ]
                .contains(r))
                .map(|(&r, v)| (r, v.to_string()))
                .collect::<BTreeMap<_, _>>()
        );
    }
    let mut v = serde_json::to_vec_pretty(&result).map_err(|e| e.to_string())?;
    v.push(b'\n');
    std::fs::write(&a[6], v).map_err(|e| e.to_string())?;
    println!(
        "{}",
        if s95 {
            &result["complete_signed_sector95_pole"]
        } else {
            &result["complete_signed_sector215_pole"]
        }
    );
    Ok(())
}
