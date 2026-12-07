//! Exact rational complex Laurent convolution and decimal master inputs.
use rug::{Float, Integer, Rational as Q, ops::Pow};
use serde_json::Value;
use std::{collections::BTreeMap, path::Path};
pub(super) type C = [Q; 2];
pub(super) fn q(s: &str) -> Result<Q, String> {
    Q::parse(s).map(Q::from).map_err(|e| e.to_string())
}
pub(super) fn decimal(s: &str) -> Result<Q, String> {
    if s.contains('/') {
        return q(s);
    }
    let (m, e) = s
        .split_once(['e', 'E'])
        .map_or(Ok((s, 0i32)), |(m, e)| e.parse::<i32>().map(|i| (m, i)))
        .map_err(|e| e.to_string())?;
    let digits = m.replace('.', "");
    let n = Integer::from_str_radix(&digits, 10).map_err(|e| e.to_string())?;
    let places = m.split_once('.').map_or(0, |(_, f)| f.len() as i32) - e;
    let scale = Integer::from(10).pow(places.unsigned_abs());
    Ok(if places >= 0 {
        Q::from((n, scale))
    } else {
        Q::from(n * scale)
    })
}
pub(super) fn strv(v: &Value) -> Result<&str, String> {
    v.as_str()
        .ok_or_else(|| "expected string-valued coefficient".into())
}
pub(super) fn two(v: &Value, re: &str, im: &str) -> Result<C, String> {
    Ok([decimal(strv(&v[re])?)?, decimal(strv(&v[im])?)?])
}
pub(super) fn add(c: &mut C, a: &C) {
    c[0] += &a[0];
    c[1] += &a[1];
}
pub(super) fn mul(a: &C, b: &C) -> C {
    [
        a[0].clone() * &b[0] - a[1].clone() * &b[1],
        a[0].clone() * &b[1] + a[1].clone() * &b[0],
    ]
}
pub(super) fn inv(a: &C) -> C {
    let d = a[0].clone() * &a[0] + a[1].clone() * &a[1];
    [a[0].clone() / &d, -a[1].clone() / d]
}
pub(super) fn zero() -> C {
    [Q::new(), Q::new()]
}
pub(super) fn f64c(a: &C) -> [f64; 2] {
    [a[0].to_f64(), a[1].to_f64()]
}
pub(super) fn strings(v: &Value) -> Result<Vec<Q>, String> {
    v.as_array()
        .ok_or("expected polynomial array")?
        .iter()
        .map(|x| q(strv(x)?))
        .collect()
}
pub(super) fn laurent(n: &[Q], d: &[Q], extra_poles: usize) -> Result<BTreeMap<i32, Q>, String> {
    let first = d.iter().position(|x| x != &0).ok_or("zero denominator")?;
    let poles = first + extra_poles;
    let mut terms = vec![];
    for j in 0..=poles {
        let mut c = n.get(j).cloned().unwrap_or_default();
        for k in 1..=j {
            if let Some(v) = d.get(first + k) {
                c -= v.clone() * &terms[j - k];
            }
        }
        terms.push(c / &d[first]);
    }
    Ok(terms
        .into_iter()
        .enumerate()
        .filter(|(_, c)| c != &0)
        .map(|(i, c)| (i as i32 - poles as i32, c))
        .collect())
}
pub(super) fn read(p: &str) -> Result<Value, String> {
    serde_json::from_slice(&std::fs::read(Path::new(p)).map_err(|e| e.to_string())?)
        .map_err(|e| e.to_string())
}
pub(super) fn display_precision(a: &C) -> [String; 2] {
    a.each_ref()
        .map(|x| Float::with_val(192, x).to_string_radix(10, Some(40)))
}
pub(super) fn attach_alternate(primary: &mut Value, other: &Value) -> Result<(), String> {
    if primary["graph_stable_id"] != other["graph_stable_id"]
        || primary["native_event"] != other["native_event"]
    {
        return Err("alternate source does not refer to the same native graph/event".into());
    }
    let rows = other["canonical"]
        .as_array()
        .ok_or("alternate source rows missing")?;
    for row in primary["canonical"]
        .as_array_mut()
        .ok_or("primary source rows missing")?
    {
        let alt = rows
            .iter()
            .find(|v| v["published_row"] == row["published_row"])
            .ok_or("missing alternate master")?;
        let cells = alt["coefficients"]
            .as_array()
            .ok_or("missing alternate Laurent coefficients")?;
        for z in row["coefficients"].as_array_mut().unwrap() {
            let v = cells
                .iter()
                .find(|t| t["weight"] == z["weight"])
                .ok_or("missing alternate weight")?;
            for key in ["alternate_re", "alternate_im"] {
                if !v[key].is_string() {
                    return Err("missing alternate complex value".into());
                }
                z[key] = v[key].clone();
            }
        }
    }
    Ok(())
}
